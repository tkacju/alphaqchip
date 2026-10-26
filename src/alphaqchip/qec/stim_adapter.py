"""Stim circuit construction (optional dependency: ``pip install -e ".[qec]"``)."""

from __future__ import annotations

from typing import Any, Literal

from alphaqchip.qec.noise_model import CircuitNoiseModel


def is_available() -> bool:
    try:
        import stim  # noqa: F401
    except ImportError:
        return False
    return True


def add_gate_noise(circuit: Any, p1: float, p2: float) -> Any:
    """Copy of ``circuit`` with ``DEPOLARIZE1(p1)`` after every single-qubit unitary gate
    and ``DEPOLARIZE2(p2)`` after every two-qubit unitary gate (REPEAT blocks kept)."""
    import stim

    out = stim.Circuit()
    for inst in circuit:
        if isinstance(inst, stim.CircuitRepeatBlock):
            body = add_gate_noise(inst.body_copy(), p1, p2)
            out.append(stim.CircuitRepeatBlock(inst.repeat_count, body))
            continue
        out.append(inst)
        gate = stim.gate_data(inst.name)
        if not gate.is_unitary:
            continue
        if gate.is_single_qubit_gate and p1 > 0:
            out.append("DEPOLARIZE1", inst.targets_copy(), p1)
        elif gate.is_two_qubit_gate and p2 > 0:
            out.append("DEPOLARIZE2", inst.targets_copy(), p2)
    return out


def biased_idle(circuit: Any, probabilities: tuple[float, float, float]) -> Any:
    """Copy of ``circuit`` with every DEPOLARIZE1 (the generator's data idle noise when its
    Clifford noise is off) replaced by PAULI_CHANNEL_1(px, py, pz)."""
    import stim

    out = stim.Circuit()
    for inst in circuit:
        if isinstance(inst, stim.CircuitRepeatBlock):
            out.append(
                stim.CircuitRepeatBlock(
                    inst.repeat_count, biased_idle(inst.body_copy(), probabilities)
                )
            )
        elif inst.name == "DEPOLARIZE1":
            out.append("PAULI_CHANNEL_1", inst.targets_copy(), list(probabilities))
        else:
            out.append(inst)
    return out


def build_memory_circuit(
    noise: CircuitNoiseModel,
    distance: int,
    rounds: int | None = None,
    basis: Literal["x", "z"] = "z",
    *,
    separate_gate_noise: bool = True,
) -> Any:
    """Rotated surface-code memory experiment with circuit noise from ``noise``.

    Stim's generator places the data idle noise (start of each round), measurement
    flips and reset flips. With ``separate_gate_noise`` the gate noise is inserted
    after every gate with its own 1q and 2q rate (``CircuitNoiseModel.stim_channels``);
    otherwise the generator's single Clifford rate, the 2q value, is used for both
    (``CircuitNoiseModel.stim_parameters``, conservative). With ``noise.idle_pauli`` the
    data idle noise is the biased Pauli channel instead of depolarising noise.
    """
    try:
        import stim
    except ImportError as exc:
        raise ImportError('Stim is optional: pip install -e ".[qec]"') from exc
    task = f"surface_code:rotated_memory_{basis}"
    if not separate_gate_noise:
        return stim.Circuit.generated(
            task, distance=distance, rounds=rounds or distance, **noise.stim_parameters()
        )
    ch = noise.stim_channels()
    circuit = stim.Circuit.generated(
        task,
        distance=distance,
        rounds=rounds or distance,
        after_clifford_depolarization=0.0,
        before_round_data_depolarization=ch["idle"],
        before_measure_flip_probability=ch["measure"],
        after_reset_flip_probability=ch["reset"],
    )
    if noise.idle_pauli is not None and ch["idle"] > 0:
        fx, fy, fz = noise.idle_pauli
        circuit = biased_idle(circuit, (ch["idle"] * fx, ch["idle"] * fy, ch["idle"] * fz))
    return add_gate_noise(circuit, ch["depolarize1"], ch["depolarize2"])
