"""Cyber / intelligence pack: threat detection on security telemetry (TSGP security services).

Strategy section 7: events, logs, graphs and threat feeds in; ingest, entity resolution,
embeddings, graph analytics and correlation as the classical work; graph subproblems and
optimisation as quantum candidates, after benchmarking.

The telemetry is synthetic (TOY), generated from a seed, with ground truth:
* users with workstations, shared servers, external services and a small threat feed;
* identifier aliases (``CORP\\anna.novak``, ``ANNA.NOVAK``, ``anna.novak@corp.example``,
  ``ws-0001.corp.local``) that entity resolution must merge;
* campaign A: password spraying from a rogue workstation, then lateral movement by the
  compromised account (admin tools on hosts it never used);
* campaign B: beaconing every 60 s from an infected workstation to a command-and-control
  address that the threat feed knows, then exfiltration to an address it does not;
* a few malformed log lines.
External addresses come from the documentation ranges of RFC 5737.

Kernels: ingest -> entity resolution -> behavioural features -> anomaly scoring
(autoencoder, CPU or GPU) -> graph correlation (propagation, CPU or GPU) -> campaign
partition (a QUBO: exhaustive classical baseline; QAOA through the provider interface in
hybrid runs). The workload layer then writes the incident report, checks the acceptance
criteria and derives hardware requirements from the quantum-candidate kernel.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, ClassVar

import numpy as np

from alphaqchip.campaign.planner import Representation
from alphaqchip.engine.core import Environment, Param, measured
from alphaqchip.engine.fabric import Criterion, Kernel, Workload, digest
from alphaqchip.engine.providers import Qubo, resource_estimate
from alphaqchip.engine.usecases.anomaly import BATCH
from alphaqchip.engine.usecases.anomaly import scores as ae_scores
from alphaqchip.engine.usecases.anomaly import train as ae_train

FIRST = (
    "anna",
    "boris",
    "clara",
    "david",
    "eva",
    "filip",
    "greta",
    "hugo",
    "ivana",
    "jan",
    "klara",
    "lukas",
    "marta",
    "nina",
    "otto",
    "petra",
    "radek",
    "sara",
    "tomas",
    "vera",
)
LAST = (
    "novak",
    "svoboda",
    "dvorak",
    "cerny",
    "prochazka",
    "kucera",
    "vesely",
    "horak",
    "nemec",
    "pokorny",
    "marek",
    "pospisil",
    "hajek",
    "jelinek",
    "kral",
    "ruzicka",
    "benes",
    "fiala",
    "sedlacek",
    "dolezal",
)
SERVERS = (
    "DC-01",
    "DC-02",
    "FS-01",
    "FS-02",
    "MAIL-01",
    "DB-01",
    "DB-02",
    "WEB-01",
    "APP-01",
    "APP-02",
    "BACKUP-01",
    "JUMP-01",
)
COMMON_IMAGES = ("chrome.exe", "outlook.exe", "excel.exe", "winword.exe", "teams.exe")
ADMIN_TOOLS = ("powershell.exe", "psexec.exe", "cmd.exe")
SAAS = tuple(f"198.51.100.{i}" for i in range(10, 40))
C2 = "203.0.113.66"
EXFIL = "203.0.113.99"
FEED = tuple(f"203.0.113.{i}" for i in (5, 17, 23, 41, 52, 66, 71, 88, 120, 140))
ROGUE = "WS-ROGUE"
KIND = {"AUTH": 0, "PROC": 1, "NET": 2}
FEATURES = (
    "auth successes (as user)",
    "auth failures (as user)",
    "distinct target hosts (as user)",
    "auth failures (as source host)",
    "distinct users (from source host)",
    "admin tools",
    "connections",
    "bytes transferred",
    "distinct peers",
    "regular timing",
    "threat-feed contacts",
    "remote logons (as target host)",
)
TYPES = ("user", "host", "ip")
ROLES = ("user", "workstation", "server", "ip")  # peer groups (asset inventory roles)
# briefing language: one sentence per feature (value v) and a short form for groups
PLAIN = (  # (one, many)
    ("{v} successful logon by this account", "{v} successful logons by this account"),
    ("{v} failed logon for this account", "{v} failed logons for this account"),
    ("logged on to {v} host", "logged on to {v} different hosts"),
    ("{v} failed logon sent from this host", "{v} failed logons sent from this host"),
    ("{v} account tried from this host", "{v} different accounts tried from this host"),
    (
        "{v} admin-tool launch (PowerShell, PsExec, cmd)",
        "{v} admin-tool launches (PowerShell, PsExec, cmd)",
    ),
    ("{v} network connection", "{v} network connections"),
    ("{v} transferred", "{v} transferred"),
    ("{v} network peer", "{v} different network peers"),
    (
        "connections at fixed intervals, like a beacon (regularity {v} of 1)",
        "connections at fixed intervals, like a beacon (regularity {v} of 1)",
    ),
    (
        "{v} contact with an address on the threat feed",
        "{v} contacts with addresses on the threat feed",
    ),
    ("{v} remote logon arriving from another host", "{v} remote logons arriving from other hosts"),
)
SHORT = (
    "successful logons",
    "failed logons",
    "logons to many hosts",
    "failed logons sent",
    "many accounts tried",
    "admin-tool launches",
    "network connections",
    "data transferred",
    "many network peers",
    "beacon-like timing",
    "threat-feed contacts",
    "remote logons received",
)
ROLE_LABEL = {
    "user": "account",
    "workstation": "workstation",
    "server": "server",
    "ip": "external address",
}
# MITRE ATT&CK: the tactic of each injected technique, and the technique where the mapping
# is exact (password spraying); the others are named at tactic level only
TECHNIQUES = {
    "password spraying": {
        "tactic": "Credential Access (TA0006)",
        "technique": "T1110.003",
        "rule": "10 or more failed logons sent from one host across 5 or more accounts in an hour",
    },
    "lateral movement": {
        "tactic": "Lateral Movement (TA0008)",
        "technique": "",
        "rule": "an account logging on to 5 or more hosts with 5 or more admin-tool launches in "
        "an hour, or a host receiving a remote logon followed by admin-tool launches",
    },
    "beaconing": {
        "tactic": "Command and Control (TA0011)",
        "technique": "",
        "rule": "connections at machine-regular intervals (regularity 0.9 or more), unless the "
        "hour moved 100 MB or more",
    },
    "exfiltration": {
        "tactic": "Exfiltration (TA0010)",
        "technique": "",
        "rule": "100 MB or more transferred in an hour",
    },
}
# Technique recognition: transparent rules over a flagged entity's own findings (features
# rare for its peer group in its worst hour), each with a minimum value, in the style of
# detection rules. (name, all of these at least, unless any of these at least.) The
# injected ground truth is never used here: it only scores the result.
RULES: tuple[tuple[str, dict[str, float], dict[str, float]], ...] = (
    ("password spraying", {FEATURES[3]: 10, FEATURES[4]: 5}, {}),
    ("lateral movement", {FEATURES[2]: 5, FEATURES[5]: 5}, {}),
    ("lateral movement", {FEATURES[11]: 1, FEATURES[5]: 1}, {}),
    ("beaconing", {FEATURES[9]: 0.9}, {FEATURES[7]: 1e8}),
    ("exfiltration", {FEATURES[7]: 1e8}, {}),
)


def recognise(found: dict[str, float]) -> list[str]:
    """The techniques whose rules hold for an entity's findings {feature: value}."""
    names: list[str] = []
    for name, need, unless in RULES:
        holds = all(found.get(f, -math.inf) >= v for f, v in need.items())
        vetoed = any(found.get(f, -math.inf) >= v for f, v in unless.items())
        if holds and not vetoed and name not in names:
            names.append(name)
    return sorted(names, key=list(TECHNIQUES).index)


def role(name: str) -> str:
    kind, ident = name.split(":", 1)
    if kind == "host":
        return "server" if ident in SERVERS else "workstation"
    return kind


# ------------------------------------------------------------------ synthetic telemetry
@dataclass
class Telemetry:
    lines: list[str]
    alias: dict[str, str]  # raw identifier -> canonical entity key
    campaigns: dict[str, list[str]]
    techniques: dict[str, str]  # technique -> its key entity
    feed: tuple[str, ...]


def _stamp(seconds: int) -> str:
    hours, rest = divmod(int(seconds), 3600)
    minutes, secs = divmod(rest, 60)
    return f"2026-10-{5 + hours // 24:02d}T{hours % 24:02d}:{minutes:02d}:{secs:02d}Z"


def _seconds(stamp: str) -> int:
    return (
        ((int(stamp[8:10]) - 5) * 24 + int(stamp[11:13])) * 3600
        + int(stamp[14:16]) * 60
        + int(stamp[17:19])
    )


def generate(users: int, hours: int, seed: int) -> Telemetry:
    rng = np.random.default_rng(seed)
    names: list[str] = []
    seen: dict[str, int] = {}
    for i in range(users):
        base = f"{FIRST[i % len(FIRST)]}.{LAST[(i // len(FIRST)) % len(LAST)]}"
        seen[base] = seen.get(base, 0) + 1
        names.append(base if seen[base] == 1 else f"{base}{seen[base]}")
    workstation = [f"WS-{i + 1:04d}" for i in range(users)]
    alias: dict[str, str] = {}

    def user(u: str) -> str:
        raw = (u, u.upper(), "CORP\\" + u, u + "@corp.example")[int(rng.integers(4))]
        alias[raw] = "user:" + u
        return raw

    def host(h: str) -> str:
        raw = (h, h.lower(), h.lower() + ".corp.local")[int(rng.integers(3))]
        alias[raw] = "host:" + h
        return raw

    def ip(addr: str) -> str:
        alias[addr] = "ip:" + addr
        return addr

    events: list[tuple[int, str]] = []

    def auth(t: int, u: str, src: str, dst: str, ok: bool) -> None:
        events.append(
            (
                t,
                f"{_stamp(t)} AUTH user={user(u)} src={host(src)} dst={host(dst)} "
                f"result={'OK' if ok else 'FAIL'}",
            )
        )

    def proc(t: int, h: str, u: str, image: str) -> None:
        events.append((t, f"{_stamp(t)} PROC host={host(h)} user={user(u)} image={image}"))

    def net(t: int, h: str, addr: str, nbytes: int) -> None:
        events.append((t, f"{_stamp(t)} NET host={host(h)} dst={ip(addr)} port=443 bytes={nbytes}"))

    servers = rng.integers(0, len(SERVERS), size=(users, 2))
    admin = rng.random(users) < 0.05
    for u in range(users):
        name, ws = names[u], workstation[u]
        for hour in range(hours):
            t0 = hour * 3600
            if 8 <= hour % 24 < 18:
                auth(t0 + int(rng.integers(3600)), name, ws, ws, True)
                if rng.random() < 0.03:
                    auth(t0 + int(rng.integers(3600)), name, ws, ws, False)
                if rng.random() < 0.25:
                    target = SERVERS[int(servers[u, int(rng.integers(2))])]
                    auth(t0 + int(rng.integers(3600)), name, ws, target, rng.random() > 0.02)
                for _ in range(int(rng.poisson(2))):
                    proc(t0 + int(rng.integers(3600)), ws, name, str(rng.choice(COMMON_IMAGES)))
                if admin[u] and rng.random() < 0.3:
                    proc(t0 + int(rng.integers(3600)), ws, name, "powershell.exe")
                connections = int(rng.poisson(4))
            else:
                connections = int(rng.poisson(0.3))
            for _ in range(connections):
                net(
                    t0 + int(rng.integers(3600)),
                    ws,
                    str(rng.choice(SAAS)),
                    int(rng.lognormal(10.5, 1.0)),
                )

    # campaign A: password spraying from a rogue workstation, then lateral movement
    victim = int(rng.integers(users))
    sprayed = rng.choice(
        np.setdiff1d(np.arange(users), [victim]), size=min(40, users - 1), replace=False
    )
    t_a = min(10, hours - 1) * 3600 + 600
    for k, u in enumerate(sprayed):
        auth(t_a + 7 * k, names[int(u)], ROGUE, "DC-01", False)
    t_a += 7 * len(sprayed) + 30
    auth(t_a, names[victim], ROGUE, "DC-01", True)
    usual = {workstation[victim], *(SERVERS[int(s)] for s in servers[victim])}
    pool = [h for h in workstation + list(SERVERS) if h not in usual]
    lateral = [str(h) for h in rng.choice(pool, size=8, replace=False)]
    for k, target in enumerate(lateral):
        t = t_a + 120 + 180 * k
        auth(t, names[victim], ROGUE, target, True)
        proc(t + 20, target, names[victim], "psexec.exe")
        proc(t + 45, target, names[victim], "powershell.exe")

    # campaign B: beaconing to a command-and-control address, then exfiltration
    infected = int(rng.choice(np.setdiff1d(np.arange(users), [victim])))
    start_b = min(13, hours - 1) * 3600
    stop_b = min(start_b + 6 * 3600, hours * 3600 - 1)
    t = start_b
    while t < stop_b:
        net(t, workstation[infected], C2, int(rng.normal(300, 30)))
        t += 60 + int(rng.integers(-2, 3))
    t_x = min(start_b + 3 * 3600, hours * 3600 - 700)
    for k in range(50):
        net(t_x + 12 * k, workstation[infected], EXFIL, int(rng.normal(1e7, 1e6)))

    events.sort(key=lambda e: e[0])
    lines = [line for _, line in events]
    for pos in sorted(rng.choice(len(lines), size=max(1, len(lines) // 500), replace=False))[::-1]:
        lines.insert(int(pos), "%%% malformed record %%%")
    campaigns = {
        "A": ["host:" + ROGUE, "user:" + names[victim], *("host:" + h for h in lateral)],
        "B": ["host:" + workstation[infected], "ip:" + C2, "ip:" + EXFIL],
    }
    techniques = {
        "password spraying": "host:" + ROGUE,
        "lateral movement": "user:" + names[victim],
        "beaconing": "ip:" + C2,
        "exfiltration": "ip:" + EXFIL,
    }
    return Telemetry(lines, alias, campaigns, techniques, FEED)


# ------------------------------------------------------------------ kernels
def ingest(lines: list[str]) -> tuple[dict[str, Any], dict[str, Any]]:
    cols: dict[str, list[Any]] = {
        k: [] for k in ("ts", "kind", "user", "src", "dst", "host", "ip", "bytes", "ok", "image")
    }
    bad = 0
    for line in lines:
        parts = line.split(" ")
        if len(parts) < 3 or parts[1] not in KIND:
            bad += 1
            continue
        try:
            fields = dict(item.split("=", 1) for item in parts[2:])
            ts = _seconds(parts[0])
        except (ValueError, IndexError):
            bad += 1
            continue
        cols["ts"].append(ts)
        cols["kind"].append(KIND[parts[1]])
        cols["user"].append(fields.get("user", ""))
        cols["src"].append(fields.get("src", ""))
        cols["dst"].append(fields.get("dst", "") if parts[1] != "NET" else "")  # NET: an IP
        cols["host"].append(fields.get("host", ""))
        cols["ip"].append(fields.get("dst", "") if parts[1] == "NET" else "")
        cols["bytes"].append(int(fields.get("bytes", 0) or 0))
        cols["ok"].append(fields.get("result", "OK") == "OK")
        cols["image"].append(fields.get("image", ""))
    events = {
        "ts": np.asarray(cols["ts"], dtype=np.int64),
        "kind": np.asarray(cols["kind"], dtype=np.int8),
        "bytes": np.asarray(cols["bytes"], dtype=np.float64),
        "ok": np.asarray(cols["ok"], dtype=bool),
        **{k: cols[k] for k in ("user", "src", "dst", "host", "ip", "image")},
    }
    return {"events": events}, {"lines": len(lines), "parsed": len(lines) - bad, "malformed": bad}


def canonical(kind: str, raw: str) -> str:
    if kind == "user":
        return "user:" + raw.split("\\")[-1].split("@")[0].lower()
    if kind == "host":
        name = raw.upper()
        return "host:" + (name[: -len(".CORP.LOCAL")] if name.endswith(".CORP.LOCAL") else name)
    return "ip:" + raw


def resolve(events: dict[str, Any], truth: dict[str, str]) -> tuple[dict[str, Any], dict[str, Any]]:
    index: dict[str, int] = {}
    raw_seen: dict[str, str] = {}

    def ids(values: list[str], kind: str) -> np.ndarray:
        out = np.full(len(values), -1, dtype=np.int64)
        for i, raw in enumerate(values):
            if raw:
                key = canonical(kind, raw)
                raw_seen[raw] = key
                out[i] = index.setdefault(key, len(index))
        return out

    resolved = {
        "eu": ids(events["user"], "user"),
        "es": ids(events["src"], "host"),
        "ed": ids(events["dst"], "host"),
        "eh": ids(events["host"], "host"),
        "ei": ids(events["ip"], "ip"),
    }
    names = [""] * len(index)
    for key, i in index.items():
        names[i] = key
    types = np.array([TYPES.index(n.split(":", 1)[0]) for n in names], dtype=np.int8)
    checked = [raw for raw in raw_seen if raw in truth]
    correct = sum(raw_seen[raw] == truth[raw] for raw in checked)
    metrics = {
        "raw identifiers": len(raw_seen),
        "entities": len(names),
        "entity resolution accuracy": correct / max(len(checked), 1),
    }
    return {"ids": resolved, "names": names, "types": types}, metrics


def _distinct(group: np.ndarray, member: np.ndarray, size: int) -> np.ndarray:
    keep = (group >= 0) & (member >= 0)
    span = int(member.max()) + 1 if keep.any() else 1
    pairs = np.unique(group[keep] * span + member[keep])
    return np.bincount(pairs // span, minlength=size).astype(np.float64)


def features(
    events: dict[str, Any],
    ids: dict[str, np.ndarray],
    names: list[str],
    hours: int,
    feed: tuple[str, ...],
) -> tuple[dict[str, Any], dict[str, Any]]:
    n_ent = len(names)
    size = n_ent * hours
    hour = np.minimum(events["ts"] // 3600, hours - 1)
    kind, ok, nbytes = events["kind"], events["ok"], events["bytes"]
    eu, es, ed, eh, ei = ids["eu"], ids["es"], ids["ed"], ids["eh"], ids["ei"]
    raw = np.zeros((size, len(FEATURES)))

    def add(
        column: int, entity: np.ndarray, mask: np.ndarray, weights: np.ndarray | None = None
    ) -> None:
        m = mask & (entity >= 0)
        idx = entity[m] * hours + hour[m]
        w = None if weights is None else weights[m]
        raw[:, column] += np.bincount(idx, weights=w, minlength=size)

    is_auth, is_proc, is_net = kind == 0, kind == 1, kind == 2
    add(0, eu, is_auth & ok)
    add(1, eu, is_auth & ~ok)
    raw[:, 2] = _distinct(np.where(is_auth & (eu >= 0), eu * hours + hour, -1), ed, size)
    add(3, es, is_auth & ~ok)
    raw[:, 4] = _distinct(np.where(is_auth & (es >= 0), es * hours + hour, -1), eu, size)
    admin_tool = np.isin(np.asarray(events["image"], dtype=object), ADMIN_TOOLS)
    add(5, eh, is_proc & admin_tool)
    add(5, eu, is_proc & admin_tool)
    add(6, eh, is_net)
    add(6, ei, is_net)
    add(7, eh, is_net, nbytes)
    add(7, ei, is_net, nbytes)
    raw[:, 8] = _distinct(np.where(is_net & (eh >= 0), eh * hours + hour, -1), ei, size)
    raw[:, 8] += _distinct(np.where(is_net & (ei >= 0), ei * hours + hour, -1), eh, size)
    # regular timing: 1 - coefficient of variation of inter-arrival times per (host, ip, hour)
    net_idx = np.flatnonzero(is_net & (eh >= 0) & (ei >= 0))
    if net_idx.size:
        key = (eh[net_idx] * n_ent + ei[net_idx]) * hours + hour[net_idx]
        order = np.lexsort((events["ts"][net_idx], key))
        key, ts = key[order], events["ts"][net_idx][order]
        same = key[1:] == key[:-1]
        gaps = np.diff(ts).astype(np.float64)[same]
        groups, inverse = np.unique(key[1:][same], return_inverse=True)
        count = np.bincount(inverse)
        mean = np.bincount(inverse, weights=gaps) / count
        var = np.maximum(np.bincount(inverse, weights=gaps**2) / count - mean**2, 0.0)
        regular = np.where(count >= 8, np.clip(1 - np.sqrt(var) / np.maximum(mean, 1e-9), 0, 1), 0)
        g_hour = groups % hours
        pair = groups // hours
        g_host, g_ip = pair // n_ent, pair % n_ent
        np.maximum.at(raw[:, 9], g_host * hours + g_hour, regular)
        np.maximum.at(raw[:, 9], g_ip * hours + g_hour, regular)
    feed_keys = {"ip:" + a for a in feed}
    in_feed = np.array([n in feed_keys for n in names])
    hit = is_net & (ei >= 0) & np.where(ei >= 0, in_feed[np.maximum(ei, 0)], False)
    add(10, eh, hit)
    add(10, ei, hit)

    add(11, ed, is_auth & (es >= 0) & (es != ed))  # logons arriving from another host

    active = np.flatnonzero(raw.sum(axis=1) > 0)
    x = np.log1p(raw[active])
    x = x / np.maximum(np.quantile(x, 0.99, axis=0), 1.0)  # bounded influence of rare counts
    entity = active // hours
    roles = np.array([ROLES.index(role(n)) for n in names], dtype=np.int64)
    group = roles[entity]
    matrix = np.hstack([x, np.eye(len(ROLES))[group]]).astype(np.float32)
    outputs = {
        "x": matrix,
        "raw": raw[active],
        "group": group,
        "row_entity": entity,
        "row_hour": active % hours,
    }
    return outputs, {"rows": int(active.size), "features": int(matrix.shape[1])}


def surprise(raw: np.ndarray, group: np.ndarray) -> np.ndarray:
    """-log10 of the empirical tail probability P(V >= x) of each value within its peer
    group: 0 for typical values, about log10(n) for the rarest of n rows."""
    out = np.zeros_like(raw, dtype=np.float64)
    for g in np.unique(group):
        rows = np.flatnonzero(group == g)
        for f in range(raw.shape[1]):
            values = raw[rows, f]
            tail = 1.0 - np.searchsorted(np.sort(values), values, side="left") / len(values)
            out[rows, f] = -np.log10(np.maximum(tail, 1.0 / len(values)))
    return out


def _percentile(x: np.ndarray) -> np.ndarray:
    return np.argsort(np.argsort(x, kind="stable"), kind="stable") / max(len(x) - 1, 1)


def anomaly(
    x: np.ndarray,
    raw: np.ndarray,
    group: np.ndarray,
    row_entity: np.ndarray,
    n_ent: int,
    width: int,
    epochs: int,
    device: str,
    seed: int,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Two detectors, combined by rank: peer-group rarity (statistics) and an autoencoder
    trained only on rows the statistics call normal, so repeated attack rows cannot be
    memorised. Entities are scored by their most anomalous hour."""
    s = surprise(raw, group)
    rarity = -np.sort(-s, axis=1)[:, :3].sum(axis=1)  # the three rarest features of a row
    normal = rarity < np.quantile(rarity, 0.99)
    batches = math.ceil(int(normal.sum()) / BATCH)
    epochs = max(epochs, math.ceil(MIN_STEPS / max(batches, 1)))  # a step budget, not epochs
    model, loss = ae_train(x[normal], epochs, width, device, seed)
    errors = ae_scores(model, x, device).astype(np.float64)
    row_score = 0.5 * _percentile(rarity) + 0.5 * _percentile(errors)
    score = np.zeros(n_ent)
    np.maximum.at(score, row_entity, row_score)
    worst_row = np.full(n_ent, -1, dtype=np.int64)
    order = np.lexsort((row_score, row_entity))  # by entity, then by score
    by_entity = row_entity[order]
    last = np.r_[by_entity[1:] != by_entity[:-1], True]  # each entity's highest score
    worst_row[by_entity[last]] = order[last]
    return {
        "anomaly": score,
        "row_score": row_score,
        "surprise": s,
        "worst_row": worst_row,
    }, {
        "final loss": loss,
        "rows": len(x),
        "training rows (normal)": int(normal.sum()),
        "epochs": epochs,
    }


def adjacency(ids: dict[str, np.ndarray], n_ent: int) -> Any:
    from scipy.sparse import coo_matrix

    eu, es, ed, eh, ei = ids["eu"], ids["es"], ids["ed"], ids["eh"], ids["ei"]
    pairs = [(eu, es), (eu, ed), (es, ed), (eu, eh), (eh, ei)]
    rows, cols = [], []
    for a, b in pairs:
        m = (a >= 0) & (b >= 0) & (a != b)
        rows += [a[m], b[m]]
        cols += [b[m], a[m]]
    r, c = np.concatenate(rows), np.concatenate(cols)
    w = coo_matrix((np.ones(r.size), (r, c)), shape=(n_ent, n_ent)).tocsr()
    w.data = np.log1p(w.data)
    return w


def propagate(
    w: Any,
    anomaly_score: np.ndarray,
    device: str,
    top_k: int,
    alpha: float = 0.5,
    iterations: int = 30,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Guilt by association: personalised PageRank from the anomalous entities, divided by
    PageRank from a uniform start (the lift). Raw PageRank favours hubs, so shared SaaS
    addresses outranked attack hosts; the lift asks how much more an entity is reached
    from anomalous entities than from anywhere. Both walks run as one two-column product."""
    s = np.maximum(anomaly_score - np.median(anomaly_score), 0.0)
    s = s / s.sum() if s.sum() > 0 else np.full_like(s, 1.0 / len(s))
    seeds = np.stack([s, np.full_like(s, 1.0 / len(s))], axis=1)  # personalised, uniform
    degree = np.asarray(w.sum(axis=1)).ravel()
    inv = np.where(degree > 0, 1.0 / np.maximum(degree, 1e-12), 0.0)
    if device == "cpu":
        transition = w.multiply(inv[:, None]).tocsr().T.tocsr()
        r = seeds.copy()
        for _ in range(iterations):
            r = alpha * (transition @ r) + (1 - alpha) * seeds
    else:
        import torch

        dense = torch.from_numpy((w.multiply(inv[:, None])).T.toarray().astype(np.float32)).to(
            device
        )
        st = torch.from_numpy(seeds.astype(np.float32)).to(device)
        rt = st.clone()
        for _ in range(iterations):
            rt = alpha * (dense @ rt) + (1 - alpha) * st
        r = rt.cpu().numpy().astype(np.float64)
    lift = r[:, 0] / np.maximum(r[:, 1], 1e-12)
    # anomaly scores are rank percentiles that crowd near 1: spread the top of the scale
    # (-log10 of the tail), then let the lift break near-ties. Weight 0.2: accepted on 30 of
    # 30 tuning and 20 of 20 held-out synthetic configurations (raw PageRank: 24 and 17)
    spread = -np.log10(np.maximum(1.0 - anomaly_score, 1e-6))
    a = spread / max(float(spread.max()), 1e-12)
    g = lift / max(float(lift.max()), 1e-12)
    combined = a + GRAPH_WEIGHT * g
    top = np.argsort(-combined)[:top_k]
    return {"propagated": r[:, 0], "lift": lift, "combined": combined, "top": top}, {
        "edges": int(w.nnz // 2),
        "iterations": iterations,
    }


GRAPH_WEIGHT = 0.2
MIN_STEPS = 150  # optimiser steps the autoencoder always gets (small data needs more epochs)
HOT = 0.98  # row-score percentile that marks an entity's anomalous hours
TAU = 0.2  # correlation-clustering threshold on similarity


def similarity(state: dict[str, Any]) -> np.ndarray:
    """Similarity of the top-k suspicious entities: direct graph links, shared neighbours
    and anomalies in the same hours (each in [0, 1], averaged)."""
    top = state["top"]
    w = state["adjacency"]
    sub = w[top][:, top].toarray()
    direct = sub / max(float(sub.max()), 1e-12)
    hot = [
        set(state["row_hour"][(state["row_entity"] == i) & (state["row_score"] >= HOT)].tolist())
        for i in top
    ]
    neighbours = [set(w[i].indices.tolist()) for i in top]
    k = len(top)
    shared, cotimed = np.zeros((k, k)), np.zeros((k, k))
    for i in range(k):
        for j in range(i + 1, k):
            union = len(neighbours[i] | neighbours[j])
            shared[i, j] = shared[j, i] = len(neighbours[i] & neighbours[j]) / union if union else 0
            hours = len(hot[i] | hot[j])
            cotimed[i, j] = cotimed[j, i] = len(hot[i] & hot[j]) / hours if hours else 0
    return (direct + shared + cotimed) / 3.0


def partition_problem(state: dict[str, Any], tau: float = TAU) -> Qubo:
    """Two-way correlation clustering as a weighted MaxCut (a QUBO): cutting a pair gains
    tau - similarity, so similar entities stay together and dissimilar ones split."""
    s = similarity(state)
    k = len(s)
    iu, ju = np.triu_indices(k, 1)
    return Qubo(k, iu, ju, tau - s[iu, ju])


def partition_exact(problem: Qubo) -> tuple[dict[str, Any], dict[str, Any]]:
    cuts = problem.cut_values()
    best = int(np.argmax(cuts))
    labels = np.array([(best >> q) & 1 for q in range(problem.n)], dtype=np.int8)
    return {"labels": labels, "partition_cut": float(cuts[best])}, {
        "entities": problem.n,
        "assignments searched": int(cuts.size),
        "cut": float(cuts[best]),
    }


def _pair_accuracy(labels: np.ndarray, truth: list[str | None]) -> float:
    idx = [i for i, t in enumerate(truth) if t is not None]
    total = correct = 0
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            i, j = idx[a], idx[b]
            total += 1
            correct += (labels[i] == labels[j]) == (truth[i] == truth[j])
    return correct / total if total else float("nan")


def _plain(j: int, x: float) -> str:
    """Feature j with value x as a briefing sentence."""
    value = f"{x / 1e6:.1f} MB" if j == 7 else f"{x:.2f}" if j == 9 else f"{x:,.0f}"
    one, many = PLAIN[j]
    return (one if j not in (7, 9) and round(x) == 1 else many).format(v=value)


@lru_cache(maxsize=1)
def _bench_rows() -> np.ndarray:
    """The rows the autoencoder estimate is timed on (shape of the real feature matrix)."""
    rng = np.random.default_rng(0)
    return rng.standard_normal((8192, len(FEATURES) + len(ROLES))).astype(np.float32)


@lru_cache(maxsize=1)
def _bench_graph() -> tuple[Any, np.ndarray]:
    """The sparse graph the propagation estimate is timed on."""
    from scipy.sparse import random as sparse_random

    w = sparse_random(1024, 1024, density=10 / 1024, format="csr", random_state=0)
    return w + w.T, np.random.default_rng(0).random(1024)


def _timeline(members: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """An incident's entities in time order. Entities of one kind that show the same two
    leading findings in the same hour become one line (eight lateral-movement targets read
    as one event, not eight)."""
    buckets: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for e in members:
        lead = frozenset(f["feature"] for f in e["findings"][:2])
        buckets.setdefault((e["hour"], e["type"], lead), []).append(e)
    lines = []
    for (hour, _kind, lead), group in buckets.items():
        if len(group) > 1 and lead:
            ordered = [f["feature"] for f in group[0]["findings"][:2]]
            text = "; ".join(SHORT[FEATURES.index(f)] for f in ordered)
        elif group[0]["findings"]:
            text = "; ".join(f["text"] for f in group[0]["findings"])
        else:
            text = "linked to the other entities of this incident"
        lines.append(
            {
                "hour": hour,
                "kind": group[0]["type"],
                "role": group[0]["role"],
                "entities": [g["name"] for g in group],
                "on threat feed": any(g["on threat feed"] for g in group),
                "techniques": sorted(
                    {t for g in group for t in g["techniques"]}, key=list(TECHNIQUES).index
                ),
                "text": text,
                "score": max(g["score"] for g in group),
            }
        )
    chain = list(TECHNIQUES)

    def position(line: dict[str, Any]) -> tuple[Any, ...]:
        step = min((chain.index(t) for t in line["techniques"]), default=len(chain))
        return (line["hour"] is None, line["hour"] or 0, step, -line["score"])

    return sorted(lines, key=position)


# ------------------------------------------------------------------ workload
class ThreatDetection(Workload):
    id = "cyber.threat_detection"
    pack = "cyber"
    title = "Threat detection on security telemetry"
    objective = (
        "Find the attack campaigns hidden in a day of authentication, process and network "
        "logs, and explain them with evidence."
    )
    summary = (
        "Ingest, entity resolution, behavioural features, anomaly scoring, graph "
        "correlation and campaign partition: the Cyber / intelligence pack on synthetic "
        "telemetry with two injected campaigns."
    )
    inputs_description = (
        "authentication, process and network logs (synthetic, seeded; ~0.2 % malformed lines)",
        "identifier aliases across sources (user and host name variants)",
        "threat-intelligence feed of known-bad addresses (partial coverage)",
    )
    targets: ClassVar[dict[str, str]] = {
        "quality": "find every injected technique; separate the two campaigns",
        "latency": "under 2 minutes on a laptop",
        "cost": "local compute only",
    }
    security: ClassVar[dict[str, str]] = {
        "deployment": "on-prem / air-gapped capable; no outbound calls",
        "classification": "unclassified (synthetic data)",
        "data handling": "inputs and outputs recorded by digest; nothing leaves the machine",
    }
    params = (
        Param("users", "Users", "int", 800, 100, 3000, help="each with a workstation"),
        Param("hours", "Hours of logs", "int", 24, 12, 72),
        Param("seed", "Seed", "int", 2026, 0, 1_000_000),
        Param("width", "Autoencoder width", "int", 256, 32, 1024, help="hidden units"),
        Param("epochs", "Autoencoder epochs", "int", 6, 2, 20),
        Param(
            "top_k",
            "Suspicious entities to partition",
            "int",
            16,
            6,
            18,
            help="the QUBO size; the QPU emulator stops at 18",
        ),
        Param("qaoa_depth", "QAOA depth (hybrid runs)", "int", 2, 1, 3),
    )
    kernels = (
        Kernel(
            "ingest",
            "Ingest and normalise logs",
            Representation.DATA,
            "parsing",
            description="parse three log formats, count malformed lines",
        ),
        Kernel(
            "entities",
            "Entity resolution",
            Representation.GRAPH_AI,
            "entity resolution",
            ("ingest",),
            description="merge identifier aliases into canonical entities",
        ),
        Kernel(
            "features",
            "Behavioural features",
            Representation.LINEAR_ALGEBRA,
            "feature engineering",
            ("entities",),
            description="per entity and hour: failures, spread, admin tools, volume, timing "
            "regularity, threat-feed contacts",
        ),
        Kernel(
            "anomaly",
            "Anomaly scoring (autoencoder)",
            Representation.GRAPH_AI,
            "neural network",
            ("features",),
            ("cpu", "gpu"),
            description="unsupervised; entities scored by their worst hour",
        ),
        Kernel(
            "graph",
            "Graph correlation",
            Representation.GRAPH_AI,
            "graph propagation",
            ("anomaly",),
            ("cpu", "gpu"),
            description="anomaly propagated over the entity graph; top-k suspicious entities",
        ),
        Kernel(
            "partition",
            "Campaign partition (QUBO)",
            Representation.OPTIMIZATION,
            "QUBO / MaxCut",
            ("graph",),
            ("cpu", "qpu"),
            quantum_candidate=True,
            description="split the suspicious entities into two campaigns: MaxCut on a "
            "dissimilarity graph; exhaustive classical baseline, QAOA as the quantum candidate",
        ),
    )
    acceptance = (
        Criterion("Entity resolution", "entity resolution accuracy", ">=", 0.99),
        Criterion("Precision of the suspicious entities", "precision at k", ">=", 0.6),
        Criterion("Attack techniques recovered", "techniques recovered", ">=", 1.0),
        Criterion("Campaigns separated", "campaign separation", ">=", 0.9),
        Criterion("End-to-end latency", "end-to-end seconds", "<=", 120.0, "s"),
    )

    # ---------------------------------------------------------------- inputs
    def inputs(self, p: dict[str, Any]) -> dict[str, Any]:
        telemetry = generate(p["users"], p["hours"], p["seed"])
        return {"telemetry": telemetry}

    def input_digest(self, state: dict[str, Any]) -> str:
        telemetry: Telemetry = state["telemetry"]
        return digest({"lines": telemetry.lines, "feed": list(telemetry.feed)})

    # ---------------------------------------------------------------- estimates
    def _rows(self, p: dict[str, Any]) -> float:
        # stated model: users and their workstations are active ~10 of 24 hours
        return (2 * p["users"] + 60) * p["hours"] * 10 / 24

    def estimate(
        self, kernel: str, backend: str, p: dict[str, Any], env: Environment
    ) -> float | None:
        if kernel == "anomaly" and backend in ("cpu", "gpu"):
            device = "cpu" if backend == "cpu" else str(env.gpu)
            sample = _bench_rows()
            seconds = measured(
                f"cyber.ae.{device}.w{p['width']}",
                lambda: ae_train(sample, 1, p["width"], device, 0),
                repeats=2,
                warmup=lambda: ae_train(sample[:1024], 1, p["width"], device, 0),
            )
            return seconds * self._rows(p) / 8192 * p["epochs"]
        if kernel == "graph" and backend in ("cpu", "gpu"):
            n_ent = 2 * p["users"] + 60
            device = "cpu" if backend == "cpu" else str(env.gpu)
            w, score = _bench_graph()
            seconds = measured(
                f"cyber.graph.{device}",
                lambda: propagate(w, score, device, 8),
                warmup=lambda: propagate(w, score, device, 8),
            )
            return seconds * (n_ent / 1024 if device == "cpu" else (n_ent / 1024) ** 2)
        if kernel == "partition" and backend == "cpu":
            problem = Qubo(12, *np.triu_indices(12, 1), np.ones(66))
            seconds = measured("cyber.partition.cpu12", lambda: partition_exact(problem))
            k = p["top_k"]
            return seconds * 2 ** (k - 12) * (k * k / 144)
        if kernel == "partition" and backend == "qpu.emulator":
            k = p["top_k"]
            return 240 * p["qaoa_depth"] * k * 2**k * 2e-9
        return None

    # ---------------------------------------------------------------- kernels
    def run_kernel(
        self, kernel: str, backend: str, state: dict[str, Any], p: dict[str, Any], env: Environment
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        device = "cpu" if backend == "cpu" else str(env.gpu)
        if kernel == "ingest":
            return ingest(state["telemetry"].lines)
        if kernel == "entities":
            outputs, metrics = resolve(state["events"], state["telemetry"].alias)
            return {
                **outputs,
                "resolution_accuracy": metrics["entity resolution accuracy"],
            }, metrics
        if kernel == "features":
            return features(
                state["events"], state["ids"], state["names"], p["hours"], state["telemetry"].feed
            )
        if kernel == "anomaly":
            return anomaly(
                state["x"],
                state["raw"],
                state["group"],
                state["row_entity"],
                len(state["names"]),
                p["width"],
                p["epochs"],
                device,
                p["seed"],
            )
        if kernel == "graph":
            w = adjacency(state["ids"], len(state["names"]))
            outputs, metrics = propagate(w, state["anomaly"], device, p["top_k"])
            return {**outputs, "adjacency": w}, metrics
        if kernel == "partition":
            if backend != "cpu":
                raise ValueError(
                    "the partition runs classically here; QPU paths go through providers"
                )
            problem = partition_problem(state)
            return partition_exact(problem)
        raise ValueError(f"unknown kernel {kernel}")

    def agreement(self, kernel: str, a: dict[str, Any], b: dict[str, Any]) -> dict[str, Any]:
        from scipy.stats import spearmanr

        key = {"anomaly": "anomaly", "graph": "combined"}.get(kernel)
        if key is None:
            return {}
        x, y = np.asarray(a[key]), np.asarray(b[key])
        k = 20
        top_a, top_b = set(np.argsort(-x)[:k].tolist()), set(np.argsort(-y)[:k].tolist())
        overlap = len(top_a & top_b) / k
        rank = float(spearmanr(x, y).statistic)
        return {
            "rank correlation": rank,
            "top-20 overlap": overlap,
            "agrees": bool(overlap >= 0.9 and rank >= 0.95),
        }

    # ---------------------------------------------------------------- quantum candidate
    def quantum_problem(self, state: dict[str, Any], p: dict[str, Any]) -> Qubo:
        return partition_problem(state)

    def quantum_acceptance(
        self, classical: dict[str, Any], classical_seconds: float, quantum: dict[str, Any]
    ) -> tuple[bool, str]:
        q_cut, c_cut = float(quantum["cut"]), float(classical["partition_cut"])
        if q_cut + 1e-9 < c_cut:
            return False, f"lower quality (cut {q_cut:.3f} vs classical optimum {c_cut:.3f})"
        return False, (
            f"equal quality (cut {q_cut:.3f}) but not at a matched budget: the classical "
            f"baseline took {classical_seconds * 1e3:.1f} ms; an emulator cannot show an advantage"
        )

    # ---------------------------------------------------------------- report
    def report(self, state: dict[str, Any], p: dict[str, Any]) -> dict[str, Any]:
        telemetry: Telemetry = state["telemetry"]
        names, top = state["names"], state["top"]
        truth_of = {e: c for c, members in telemetry.campaigns.items() for e in members}
        truth_all = set(truth_of)
        labels = state.get("labels", np.zeros(len(top), dtype=np.int8))
        feed = {"ip:" + a for a in telemetry.feed}
        entities = []
        for rank, i in enumerate(top):
            row = int(state["worst_row"][i])
            evidence: list[str] = []
            findings: list[dict[str, Any]] = []
            hour: int | None = None
            if row >= 0:
                rare, raw = state["surprise"][row], state["raw"][row]
                hour = int(state["row_hour"][row])
                peer = ROLES[int(state["group"][row])]
                for j in np.argsort(-rare)[:3]:
                    if rare[j] >= 1.5:  # rarer than 1 in ~30 rows of its peer group
                        shown = f"{raw[j] / 1e6:.1f} MB" if j == 7 else f"{raw[j]:.3g}"
                        one_in = round(10 ** float(rare[j]))
                        evidence.append(
                            f"{FEATURES[j]}: {shown} at hour {hour} (1 in {one_in:,} {peer} hours)"
                        )
                        findings.append(
                            {
                                "feature": FEATURES[j],
                                "value": float(raw[j]),
                                "text": _plain(int(j), float(raw[j])),
                                "hour": hour,
                                "one in": one_in,
                                "peer group": peer,
                            }
                        )
            name = names[i]
            entities.append(
                {
                    "rank": rank + 1,
                    "entity": name,
                    "name": name.split(":", 1)[1],
                    "type": name.split(":", 1)[0],
                    "role": ROLE_LABEL[role(name)],
                    "on threat feed": name in feed,
                    "score": float(state["combined"][i]),
                    "cluster": int(labels[rank]),
                    "hour": hour,
                    "findings": findings,
                    "techniques": recognise({f["feature"]: f["value"] for f in findings}),
                    "evidence": evidence,
                    "ground truth (synthetic)": f"campaign {truth_of[name]}"
                    if name in truth_of
                    else "benign",
                }
            )
        top_names = [names[i] for i in top]
        found = {t: (key in top_names) for t, key in telemetry.techniques.items()}
        incidents = []
        for c in (0, 1):
            members = [e for e in entities if e["cluster"] == c]
            if not members:  # the partition may keep everything together
                continue
            camp = [truth_of[e["entity"]] for e in members if e["entity"] in truth_of]
            first: dict[str, dict[str, Any]] = {}  # each technique's earliest evidence
            for e in sorted(
                members, key=lambda m: (m["hour"] is None, m["hour"] or 0, -m["score"])
            ):
                for t in e["techniques"]:
                    first.setdefault(t, {"entity": e["name"], "first hour": e["hour"]})
            # attack-chain order (credential access, lateral movement, command and control,
            # exfiltration): an entity's evidence is its worst hour, not its first
            techniques = [
                {"name": t, **first[t], **TECHNIQUES[t]} for t in TECHNIQUES if t in first
            ]
            hours = [e["hour"] for e in members if e["hour"] is not None]
            incidents.append(
                {
                    "cluster": c,
                    "title": " → ".join(t["name"] for t in techniques).capitalize()
                    or "Correlated suspicious activity",
                    "techniques": techniques,
                    "first hour": min(hours) if hours else None,
                    "last hour": max(hours) if hours else None,
                    "entities": [e["entity"] for e in members],
                    "timeline": _timeline(members),
                    "matches (synthetic truth)": max(set(camp), key=camp.count) if camp else "none",
                }
            )
        incidents.sort(key=lambda x: (x["first hour"] is None, x["first hour"] or 0))
        number = {x["cluster"]: n + 1 for n, x in enumerate(incidents)}
        for x in incidents:
            x["incident"] = number[x["cluster"]]
        for e in entities:
            e["incident"] = number.get(e["cluster"])
        pair = _pair_accuracy(labels, [truth_of.get(n) for n in top_names])
        metrics = {
            "entity resolution accuracy": state.get("resolution_accuracy", float("nan")),
            "precision at k": len(truth_all & set(top_names)) / len(top_names),
            "techniques recovered": sum(found.values()) / len(found),
            "campaign separation": pair,
        }
        types = np.asarray(state["types"])
        summary = {
            "users": p["users"],
            "hours": p["hours"],
            "log lines": len(telemetry.lines),
            "malformed lines": len(telemetry.lines) - len(state["events"]["ts"]),
            "entities": len(names),
            "accounts": int((types == 0).sum()),
            "hosts": int((types == 1).sum()),
            "external addresses": int((types == 2).sum()),
            "injected campaign entities": len(truth_all),
        }
        recognised = sorted(
            {t for e in entities for t in e["techniques"]}, key=list(TECHNIQUES).index
        )
        return {
            "summary": summary,
            "recognised techniques": recognised,
            "technique rules": {t: v["rule"] for t, v in TECHNIQUES.items()},
            "incidents": incidents,
            "suspicious entities": entities,
            "techniques": {t: ("found" if ok else "missed") for t, ok in found.items()},
            "metrics": metrics,
            "input": "synthetic telemetry with two injected campaigns (TOY)",
        }

    def requirements(self, state: dict[str, Any], p: dict[str, Any]) -> list[dict[str, Any]]:
        k, depth = len(state["top"]), max(p["qaoa_depth"], 1)
        rows = [
            {
                "kernel": "campaign partition (QUBO / MaxCut)",
                "scale": f"demo, {k} entities",
                **resource_estimate(k, k * (k - 1) // 2, depth),
            }
        ]
        for n in (200, 2000):
            rows.append(
                {
                    "kernel": "campaign partition (QUBO / MaxCut)",
                    "scale": f"production assumption, {n:,} entities (dense)",
                    **resource_estimate(n, n * (n - 1) // 2, 3),
                    "note": "classical annealing handles this size in seconds; a quantum "
                    "advantage would have to be shown against it at a matched budget",
                }
            )
        return rows
