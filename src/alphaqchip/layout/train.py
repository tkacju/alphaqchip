"""Training of the layout agent: PPO on the placement MDP, supervised pre-training.

PPO (clipped surrogate, GAE, value and entropy terms) as in the paper. Each
iteration takes one training netlist (round robin; with probability
``ppo.randomize_physics`` a randomised variant of it), runs ``ppo.envs``
placements in parallel, and rewards each with ``cost(regular layout) - cost``
at the end (positive: better than the standard lattice). Updates replay the
deterministic episodes (observations are rebuilt instead of stored) and run the
policy on chunks of up to ``ppo.max_forward_batch`` (episode, step) samples.

Checkpoints hold the policy, the optimiser, the iteration, the best layouts and
the random states; ``ppo.iterations`` is the *total*, so a resumed run (e.g.
after a SLURM time limit) continues where it stopped. SIGTERM / SIGUSR1 /
SIGINT stop training after the current iteration with a checkpoint.

Pre-training (paper: reward prediction on 10,000 placements of 5 netlists):
labelled placements of each design and randomised variants (random sequential
placements, jittered affine lattices, annealed layouts); a reward model with the
policy's encoder learns the proxy cost terms; its encoder initialises the policy.
"""

from __future__ import annotations

import contextlib
import json
import logging
import math
import os
import signal
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from types import FrameType
from typing import Any

import numpy as np
import torch

from alphaqchip.layout.baselines import affine_lattices, anneal
from alphaqchip.layout.config import LayoutConfig
from alphaqchip.layout.env import PlacementEnv, cat_observations
from alphaqchip.layout.model import Dims, PlacementPolicy, RewardModel, load_encoder
from alphaqchip.layout.netlist import LayoutNetlist, randomized

log = logging.getLogger(__name__)
Tensor = torch.Tensor
CHECKPOINT_VERSION = 1
PRETRAIN_TARGETS = ("cost", "margin", "log10_p_crosstalk", "log10_t_round", "area")


@dataclass
class Rollout:
    actions: Tensor  # (B, T)
    logp: Tensor  # (B, T)
    values: Tensor  # (B, T)
    cost: Tensor  # (B,)
    positions: Tensor  # (B, N, 2) pitch units
    metrics: dict[str, Tensor] = field(default_factory=dict)


class GracefulStop:
    """Sets a flag on SIGTERM / SIGUSR1 / SIGINT (SLURM time limit, pre-emption, Ctrl-C)."""

    def __init__(self) -> None:
        self.requested = False
        self._previous: dict[int, Any] = {}

    def _handler(self, signum: int, frame: FrameType | None) -> None:
        log.warning("signal %s: stopping after this iteration (checkpoint follows)", signum)
        self.requested = True

    def __enter__(self) -> GracefulStop:
        for sig in (signal.SIGTERM, signal.SIGINT, getattr(signal, "SIGUSR1", None)):
            if sig is None:
                continue
            with contextlib.suppress(ValueError):  # not in the main thread
                self._previous[sig] = signal.signal(sig, self._handler)
        return self

    def __exit__(self, *exc: object) -> None:
        for sig, handler in self._previous.items():
            signal.signal(sig, handler)


def _atomic_save(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    torch.save(obj, tmp)
    os.replace(tmp, path)


def resolve_checkpoint(spec: str | None, scratch_dir: Path) -> Path | None:
    """``auto``: the latest checkpoint in ``scratch_dir`` if any; a file; or a run/scratch
    directory containing ``latest.pt`` (or ``checkpoints/latest.pt``)."""
    if not spec:
        return None
    if spec == "auto":
        path = scratch_dir / "latest.pt"
        return path if path.is_file() else None
    path = Path(spec).expanduser()
    for cand in (path, path / "latest.pt", path / "checkpoints" / "latest.pt"):
        if cand.is_file():
            return cand
    raise FileNotFoundError(f"no checkpoint at {spec}")


class PPOTrainer:
    """Shared policy trained on several netlists."""

    def __init__(
        self,
        cfg: LayoutConfig,
        netlists: Sequence[LayoutNetlist],
        names: Sequence[str],
        device: torch.device,
        seed: int,
        *,
        metrics_path: Path | None = None,
        checkpoint_dir: Path | None = None,
    ) -> None:
        if len(netlists) != len(names) or not netlists:
            raise ValueError("need one name per netlist and at least one netlist")
        self.cfg = cfg
        self.netlists = list(netlists)
        self.names = list(names)
        self.device = device
        self.policy = PlacementPolicy(cfg.model, Dims()).to(device)
        self.optimizer = torch.optim.Adam(self.policy.parameters(), lr=cfg.ppo.lr)
        self.iteration = 0
        self.rng = np.random.default_rng(seed)
        torch.manual_seed(seed)
        self.metrics_path = metrics_path
        self.checkpoint_dir = checkpoint_dir
        self.best: dict[str, dict[str, Any]] = {}
        self._envs: dict[str, PlacementEnv] = {}
        self._reference: dict[str, float] = {}

    # ------------------------------------------------------------- helpers
    def env(self, name: str, netlist: LayoutNetlist, cache: bool = True) -> PlacementEnv:
        if cache and name in self._envs:
            return self._envs[name]
        env = PlacementEnv(netlist, self.cfg.canvas, self.device, self.cfg.area_weight)
        if cache:
            self._envs[name] = env
        return env

    def reference_cost(self, env: PlacementEnv, name: str | None = None) -> float:
        if name is not None and name in self._reference:
            return self._reference[name]
        regular = torch.as_tensor(
            env.netlist.regular_positions(1.0)[None], dtype=torch.float32, device=self.device
        )
        with torch.no_grad():
            value = float(env.proxy.evaluate_units(regular)["cost"][0])
        if name is not None:
            self._reference[name] = value
        return value

    def entropy_coef(self) -> float:
        ppo = self.cfg.ppo
        frac = min(self.iteration / max(ppo.iterations, 1), 1.0)
        return ppo.entropy + frac * (ppo.entropy_final - ppo.entropy)

    # ------------------------------------------------------------- rollouts
    @torch.no_grad()
    def rollout(self, env: PlacementEnv, batch: int, greedy: bool = False) -> Rollout:
        self.policy.eval()
        env.reset(batch)
        actions, logps, values = [], [], []
        while not env.done:
            logits, value = self.policy(env.observation())
            dist = torch.distributions.Categorical(logits=logits)
            action = logits.argmax(dim=1) if greedy else dist.sample()
            actions.append(action)
            logps.append(dist.log_prob(action))
            values.append(value)
            env.step(action)
        metrics = env.evaluate()
        return Rollout(
            actions=torch.stack(actions, dim=1),
            logp=torch.stack(logps, dim=1),
            values=torch.stack(values, dim=1),
            cost=metrics["cost"],
            positions=env.positions(),
            metrics=metrics,
        )

    def update(self, env: PlacementEnv, roll: Rollout, reward: Tensor) -> dict[str, float]:
        ppo = self.cfg.ppo
        self.policy.train()
        B, T = roll.actions.shape
        values = roll.values
        adv = torch.zeros_like(values)
        last = torch.zeros(B, device=values.device)
        for t in reversed(range(T)):
            next_value = values[:, t + 1] if t + 1 < T else torch.zeros_like(last)
            r = reward if t == T - 1 else torch.zeros_like(last)
            delta = r + next_value - values[:, t]
            last = delta + ppo.gae_lambda * last
            adv[:, t] = last
        returns = adv + values
        adv_n = (adv - adv.mean()) / (adv.std() + 1e-8)
        size = math.ceil(B / ppo.minibatches)
        coef = self.entropy_coef()
        sums = {"policy_loss": 0.0, "value_loss": 0.0, "entropy": 0.0, "approx_kl": 0.0}
        clipped, count, epochs_run, stop_early = 0.0, 0, 0, False
        for _ in range(ppo.epochs):
            if stop_early:
                break
            epochs_run += 1
            perm = torch.randperm(B, device=values.device)
            for start in range(0, B, size):
                idx = perm[start : start + size]
                steps = []
                with torch.no_grad():
                    env.reset(len(idx))
                    for t in range(T):
                        steps.append(env.observation())
                        env.step(roll.actions[idx, t])
                self.optimizer.zero_grad(set_to_none=True)
                norm = float(len(idx) * T)
                kl_sum, mb_count = 0.0, 0
                chunk = max(1, ppo.max_forward_batch // len(idx))
                for t0 in range(0, T, chunk):
                    t1 = min(t0 + chunk, T)
                    logits, value = self.policy(cat_observations(steps[t0:t1]))
                    dist = torch.distributions.Categorical(logits=logits)
                    # samples are step-major: (t0, all envs), (t0 + 1, all envs), ...
                    action = roll.actions[idx, t0:t1].T.reshape(-1)
                    old = roll.logp[idx, t0:t1].T.reshape(-1)
                    a = adv_n[idx, t0:t1].T.reshape(-1)
                    ret = returns[idx, t0:t1].T.reshape(-1)
                    logp = dist.log_prob(action)
                    ratio = torch.exp(logp - old)
                    pg = -torch.min(ratio * a, ratio.clamp(1 - ppo.clip, 1 + ppo.clip) * a)
                    vl = (value - ret) ** 2
                    ent = dist.entropy()
                    loss = (pg + ppo.value_coef * vl - coef * ent).sum() / norm
                    loss.backward()
                    with torch.no_grad():
                        sums["policy_loss"] += float(pg.sum())
                        sums["value_loss"] += float(vl.sum())
                        sums["entropy"] += float(ent.sum())
                        kl_sum += float((old - logp).sum())
                        clipped += float(((ratio - 1.0).abs() > ppo.clip).float().sum())
                        count += len(action)
                        mb_count += len(action)
                sums["approx_kl"] += kl_sum
                # KL of the policy *before* this step on this minibatch: stop the
                # remaining epochs when the update has moved too far (as in SB3)
                if ppo.target_kl is not None and kl_sum / mb_count > 1.5 * ppo.target_kl:
                    stop_early = True
                    break
                torch.nn.utils.clip_grad_norm_(self.policy.parameters(), ppo.max_grad_norm)
                self.optimizer.step()
        stats = {k: v / max(count, 1) for k, v in sums.items()}
        stats["clip_fraction"] = clipped / max(count, 1)
        var = float(returns.var())
        stats["explained_variance"] = (
            float(1.0 - (returns - values).var() / var) if var > 0 else float("nan")
        )
        stats["entropy_coef"] = coef
        stats["epochs_run"] = epochs_run
        stats["stopped_early"] = float(stop_early)
        return stats

    # ------------------------------------------------------------- training
    def train(
        self,
        iterations: int | None = None,
        stop: GracefulStop | None = None,
        callback: Callable[[dict[str, Any]], None] | None = None,
    ) -> list[dict[str, Any]]:
        """Train until ``iterations`` (default ``ppo.iterations``) in total."""
        target = self.cfg.ppo.iterations if iterations is None else iterations
        history = []
        while self.iteration < target:
            if stop is not None and stop.requested:
                break
            start = time.perf_counter()
            k = self.iteration % len(self.netlists)
            name, netlist = self.names[k], self.netlists[k]
            variant = self.rng.random() < self.cfg.ppo.randomize_physics
            if variant:
                env = self.env(name, randomized(netlist, self.rng), cache=False)
                reference = self.reference_cost(env)
            else:
                env = self.env(name, netlist)
                reference = self.reference_cost(env, name)
            roll = self.rollout(env, self.cfg.ppo.envs)
            reward = reference - roll.cost
            stats = self.update(env, roll, reward)
            if not variant:
                self._track_best(name, roll)
            row = {
                "iteration": self.iteration,
                "netlist": name,
                "randomized": bool(variant),
                "reference_cost": reference,
                "cost_mean": float(roll.cost.mean()),
                "cost_min": float(roll.cost.min()),
                "reward_mean": float(reward.mean()),
                "best_cost": self.best.get(name, {}).get("cost"),
                "seconds": time.perf_counter() - start,
                "episodes_per_s": self.cfg.ppo.envs / (time.perf_counter() - start),
                **stats,
            }
            history.append(row)
            self._log(row)
            if callback is not None:
                callback(row)
            self.iteration += 1
            if self.checkpoint_dir is not None and self.iteration % self.cfg.checkpoint_every == 0:
                self.save(self.checkpoint_dir / "latest.pt")
        if self.checkpoint_dir is not None:
            self.save(self.checkpoint_dir / "latest.pt")
        return history

    def _track_best(self, name: str, roll: Rollout) -> None:
        i = int(torch.argmin(roll.cost))
        cost = float(roll.cost[i])
        if cost < self.best.get(name, {}).get("cost", math.inf):
            self.best[name] = {
                "cost": cost,
                "iteration": self.iteration,
                "positions": roll.positions[i].cpu().numpy().astype(np.float64).tolist(),
            }

    def _log(self, row: dict[str, Any]) -> None:
        log.info(
            "it %d %s cost mean %.4f min %.4f (ref %.4f) best %s kl %.4f ent %.3f",
            row["iteration"],
            row["netlist"],
            row["cost_mean"],
            row["cost_min"],
            row["reference_cost"],
            f"{row['best_cost']:.4f}" if row["best_cost"] is not None else "-",
            row["approx_kl"],
            row["entropy"],
        )
        if self.metrics_path is not None:
            self.metrics_path.parent.mkdir(parents=True, exist_ok=True)
            with self.metrics_path.open("a") as fh:
                fh.write(json.dumps(row, default=float) + "\n")

    # ------------------------------------------------------------- inference
    @torch.no_grad()
    def best_layout(
        self, env: PlacementEnv, samples: int
    ) -> tuple[np.ndarray, dict[str, float], np.ndarray, dict[str, float]]:
        """Greedy layout and the best of ``samples`` sampled layouts (pitch units)."""
        greedy = self.rollout(env, 1, greedy=True)
        sampled = self.rollout(env, samples)
        i = int(torch.argmin(sampled.cost))

        def pick(roll: Rollout, k: int) -> tuple[np.ndarray, dict[str, float]]:
            return roll.positions[k].cpu().numpy().astype(np.float64), {
                key: float(v[k]) for key, v in roll.metrics.items()
            }

        g_pos, g_m = pick(greedy, 0)
        s_pos, s_m = pick(sampled, i)
        return g_pos, g_m, s_pos, s_m

    # ------------------------------------------------------------- checkpoints
    def state(self) -> dict[str, Any]:
        return {
            "version": CHECKPOINT_VERSION,
            "iteration": self.iteration,
            "policy": self.policy.state_dict(),
            "optimizer": self.optimizer.state_dict(),
            "model": self.cfg.model.model_dump(),
            "dims": Dims().to_dict(),
            "best": self.best,
            "names": self.names,
            "rng": self.rng.bit_generator.state,
            "torch_rng": torch.get_rng_state(),
            "config": self.cfg.model_dump(mode="json"),
        }

    def save(self, path: Path) -> Path:
        _atomic_save(self.state(), path)
        return path

    def load(self, path: Path, *, weights_only: bool = False) -> None:
        state = torch.load(path, map_location=self.device, weights_only=False)
        if state.get("version") != CHECKPOINT_VERSION:
            raise ValueError(f"{path}: unsupported checkpoint version {state.get('version')}")
        if state["dims"] != Dims().to_dict() or state["model"] != self.cfg.model.model_dump():
            raise ValueError(f"{path}: model architecture differs from the configuration")
        self.policy.load_state_dict(state["policy"])
        if weights_only:
            return
        self.optimizer.load_state_dict(state["optimizer"])
        self.iteration = int(state["iteration"])
        self.best = dict(state.get("best", {}))
        self.rng.bit_generator.state = state["rng"]
        torch.set_rng_state(state["torch_rng"].cpu())

    def load_encoder(self, path: Path) -> None:
        state = torch.load(path, map_location=self.device, weights_only=False)
        if state["model"] != self.cfg.model.model_dump():
            raise ValueError(f"{path}: encoder was trained with a different model configuration")
        load_encoder(self.policy, state["encoder"])


# ------------------------------------------------------------------ pre-training
@dataclass
class _Group:
    nodes: Tensor
    edges: Tensor
    meta: Tensor
    labels: Tensor
    src: Tensor
    dst: Tensor
    agg: Tensor


def _labels(out: dict[str, Tensor], j_norm: float) -> Tensor:
    return torch.stack(
        [
            out["cost"],
            out["margin"],
            torch.log10(out["p_crosstalk"].clamp_min(1e-12)),
            torch.log10((out["t_round"] * j_norm).clamp_min(1e-12)),
            out["area"],
        ],
        dim=1,
    )


@torch.no_grad()
def placement_dataset(
    cfg: LayoutConfig,
    netlists: Sequence[LayoutNetlist],
    device: torch.device,
    rng: np.random.Generator,
    progress: Callable[[str], None] | None = None,
) -> list[_Group]:
    """Labelled complete placements for each netlist and its randomised variants."""
    pre = cfg.pretrain
    groups = []
    for netlist in netlists:
        for v in range(pre.netlists):
            variant = netlist if v == 0 else randomized(netlist, rng)
            env = PlacementEnv(variant, cfg.canvas, device, cfg.area_weight)
            m = pre.placements
            n_random, n_lattice = m // 2, m // 4
            n_anneal = m - n_random - n_lattice
            parts = [env.random_rollout(n_random)]
            r_min = env.r_min
            u = rng.uniform(
                [np.log(r_min), 0.0, np.log(0.6), -0.4],
                [np.log(2.5), np.pi, np.log(1.6), 0.4],
                size=(n_lattice, 4),
            )
            params = torch.as_tensor(
                np.stack([np.exp(u[:, 0]), u[:, 1], np.exp(u[:, 2]), u[:, 3]], axis=1),
                dtype=torch.float32,
            )
            lattice = affine_lattices(variant, params, r_min, device)
            jitter = torch.as_tensor(
                rng.normal(0.0, 1.0, size=lattice.shape)
                * rng.uniform(0.0, 0.15, (n_lattice, 1, 1)),
                dtype=torch.float32,
                device=device,
            )
            parts.append(lattice + jitter)
            start = env.random_rollout(n_anneal).cpu().numpy()
            steps = int(rng.integers(50, 400))
            annealed, _ = anneal(env.proxy, start, steps=steps, rng=rng)
            parts.append(torch.as_tensor(annealed, dtype=torch.float32, device=device))
            pos = torch.cat(parts)
            out = env.proxy.evaluate_units(pos)
            placed = torch.ones(pos.shape[0], variant.n_nodes, dtype=torch.bool, device=device)
            nodes, edges = env.graph.features(pos, placed, None, env.half_size)
            groups.append(
                _Group(
                    nodes=nodes,
                    edges=edges,
                    meta=env.meta,
                    labels=_labels(out, env.j_norm),
                    src=env.graph.src,
                    dst=env.graph.dst,
                    agg=env.graph.agg,
                )
            )
            if progress is not None:
                progress(f"dataset: {variant.name} d={variant.distance} variant {v}: {len(pos)}")
    return groups


def pretrain_encoder(
    cfg: LayoutConfig,
    netlists: Sequence[LayoutNetlist],
    device: torch.device,
    seed: int,
    progress: Callable[[str], None] | None = None,
) -> tuple[dict[str, Any], list[dict[str, float]]]:
    """Supervised reward-prediction pre-training; returns (checkpoint dict, history)."""
    pre = cfg.pretrain
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    groups = placement_dataset(cfg, netlists, device, rng, progress)
    labels = torch.cat([g.labels for g in groups])
    finite = torch.isfinite(labels).all(dim=1)
    mean = labels[finite].mean(dim=0)
    std = labels[finite].std(dim=0).clamp_min(1e-6)
    splits = []
    for g in groups:
        n = g.labels.shape[0]
        perm = torch.as_tensor(rng.permutation(n), device=device)
        n_val = max(1, round(pre.validation_fraction * n))
        splits.append((perm[n_val:], perm[:n_val]))
    model = RewardModel(len(PRETRAIN_TARGETS), cfg.model, Dims()).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=pre.lr)
    history = []

    def loss_on(g: _Group, idx: Tensor) -> Tensor:
        target = (g.labels[idx] - mean) / std
        ok = torch.isfinite(target).all(dim=1)
        pred = model(g.nodes[idx], g.edges[idx], g.meta, g.src, g.dst, g.agg)
        return ((pred[ok] - target[ok]) ** 2).mean()

    for epoch in range(pre.epochs):
        model.train()
        total, batches = 0.0, 0
        order = rng.permutation(len(groups))
        for gi in order:
            g, (train_idx, _) = groups[gi], splits[gi]
            perm = train_idx[torch.as_tensor(rng.permutation(len(train_idx)), device=device)]
            for start in range(0, len(perm), pre.batch_size):
                loss = loss_on(g, perm[start : start + pre.batch_size])
                optimizer.zero_grad(set_to_none=True)
                loss.backward()
                optimizer.step()
                total += float(loss.detach())
                batches += 1
        model.eval()
        with torch.no_grad():
            val = [
                float(loss_on(g, val_idx)) for g, (_, val_idx) in zip(groups, splits, strict=True)
            ]
        row = {"epoch": epoch, "train_mse": total / max(batches, 1), "val_mse": float(np.mean(val))}
        history.append(row)
        if progress is not None:
            progress(
                f"pretrain epoch {epoch}: train {row['train_mse']:.4f} val {row['val_mse']:.4f}"
            )
    checkpoint = {
        "version": CHECKPOINT_VERSION,
        "encoder": model.encoder_state(),
        "reward_model": model.state_dict(),
        "model": cfg.model.model_dump(),
        "dims": Dims().to_dict(),
        "targets": list(PRETRAIN_TARGETS),
        "label_mean": mean.cpu(),
        "label_std": std.cpu(),
        "history": history,
        "placements": int(labels.shape[0]),
    }
    return checkpoint, history
