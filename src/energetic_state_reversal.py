"""Slow mitochondrial energetic-state reversal around the minimal plant.

The module extends :mod:`src.electrochemical_hysteresis` without changing its
seven calibration parameters.  A single slow latent coordinate ``z`` records
whether the electrochemical subsystem is phase responsive (``z ~= 0``) or
phase restricted (``z ~= 1``). It is not a cell-identity score or a
direct biomarker.

Two normalized, abstract model inputs tilt the slow bistable landscape:

``u_res``
    A restriction-promoting preconditioning coordinate.
``u_rec``
    A recovery-promoting coordinate.

After both inputs return to zero, the slow state evolves in the corresponding
zero-input basin. A pulse must place ``z`` across the zero-input basin boundary
to cause persistent state reversal. The coupling attenuates cell-cycle
modulation and blends the binary ETC-source relay into the existing subsystem's
derived continuous relay-equivalent value. This creates a phase-restricted
operating limit without imposing DeltaPsi, Delta pH, or Delta p by hand.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from src.electrochemical_hysteresis import (
    ElectrochemicalParameters,
    cell_cycle_program,
    derivatives,
    proton_motive_force,
    relay_update,
)


Stimulus = Callable[[float], float]

ETC_SOURCE_GAIN_MEAN = 0.562
ATP_RETURN_LOAD_MEAN = 0.663


@dataclass(frozen=True)
class EnergeticStateReversalParameters:
    """One-parameter slow extension of the seven-parameter fast plant."""

    electrochemical: ElectrochemicalParameters = field(
        default_factory=ElectrochemicalParameters
    )
    commitment_time: float = 2.5

    # Fixed modeling conventions, not additional adjustable parameters.
    separatrix: float = 0.5
    landscape_strength: float = 4.0

    def validate(self) -> None:
        self.electrochemical.validate()
        if self.commitment_time <= 0:
            raise ValueError("commitment_time must be positive.")
        if not 0 < self.separatrix < 1:
            raise ValueError("separatrix must lie strictly between zero and one.")
        if self.landscape_strength <= 0:
            raise ValueError("landscape_strength must be positive.")

    @property
    def free_parameter_names(self) -> tuple[str, ...]:
        """Eight free quantities: seven fast-plant terms and one slow time."""

        return self.electrochemical.free_parameter_names + ("commitment_time",)

    @property
    def pmf_setpoint_v(self) -> float:
        """No-new-parameter PMF anchor derived from the relay thresholds."""

        p = self.electrochemical
        return 0.5 * (p.hysteresis_on_v + p.hysteresis_off_v)

    @property
    def steady_engagement(self) -> float:
        """Continuous relay-equivalent value that balances mean proton return."""

        p = self.electrochemical
        setpoint = self.pmf_setpoint_v
        mean_proton_return = (
            p.atp_load_conductance * ATP_RETURN_LOAD_MEAN
            + p.proton_leak_conductance
        ) * setpoint
        backpressure = max(1.0 - setpoint / p.pump_reversal_v, 1e-12)
        regulated_gain = 1.0 + p.cell_cycle_pump_gain * ETC_SOURCE_GAIN_MEAN
        relay_equivalent = (
            mean_proton_return / backpressure - p.basal_pump_fraction
        ) / ((1.0 - p.basal_pump_fraction) * regulated_gain)
        return float(np.clip(relay_equivalent, 0.0, 1.0))


def zero_stimulus(_: float) -> float:
    return 0.0


def rectangular_pulses(
    *windows: tuple[float, float, float],
) -> Stimulus:
    """Return a non-negative piecewise-constant stimulus protocol."""

    checked: list[tuple[float, float, float]] = []
    for start, end, amplitude in windows:
        if end <= start:
            raise ValueError("Each stimulus window must have end > start.")
        if amplitude < 0:
            raise ValueError("Stimulus amplitudes must be non-negative.")
        checked.append((float(start), float(end), float(amplitude)))

    def stimulus(time: float) -> float:
        return float(
            sum(
                amplitude
                for start, end, amplitude in checked
                if start <= time < end
            )
        )

    return stimulus


def slow_state_derivative(
    slow_state: float,
    restriction_input: float,
    recovery_input: float,
    parameters: EnergeticStateReversalParameters,
) -> float:
    """Evaluate the bistable slow-state balance."""

    if min(restriction_input, recovery_input) < 0:
        raise ValueError(
            "Restriction- and recovery-promoting inputs must be non-negative."
        )
    z = float(np.clip(slow_state, 0.0, 1.0))
    landscape = (
        parameters.landscape_strength
        * z
        * (1.0 - z)
        * (z - parameters.separatrix)
    )
    tilt = restriction_input * (1.0 - z) - recovery_input * z
    return (landscape + tilt) / parameters.commitment_time


def effective_program(
    slow_state: float,
    source_gain: float,
    atp_return_load: float,
) -> tuple[float, float, float]:
    """Attenuate phase modulation as the slow state becomes phase restricted."""

    cycle_modulation = float(np.clip(1.0 - slow_state, 0.0, 1.0))
    source_gain_effective = ETC_SOURCE_GAIN_MEAN + cycle_modulation * (
        source_gain - ETC_SOURCE_GAIN_MEAN
    )
    atp_return_load_effective = ATP_RETURN_LOAD_MEAN + cycle_modulation * (
        atp_return_load - ATP_RETURN_LOAD_MEAN
    )
    return (
        cycle_modulation,
        source_gain_effective,
        atp_return_load_effective,
    )


def simulate_state_reversal(
    parameters: EnergeticStateReversalParameters | None = None,
    *,
    cycles: float = 24.0,
    steps_per_cycle: int = 1600,
    initial_delta_psi: float = 0.135,
    initial_delta_ph: float = 0.61,
    initial_relay: int = 1,
    initial_slow_state: float = 0.02,
    restriction_input: Stimulus = zero_stimulus,
    recovery_input: Stimulus = zero_stimulus,
) -> dict[str, np.ndarray]:
    """Simulate the coupled fast electrochemical and slow-state dynamics."""

    p = parameters or EnergeticStateReversalParameters()
    p.validate()
    if cycles <= 0 or steps_per_cycle < 100:
        raise ValueError("Require cycles > 0 and at least 100 steps per cycle.")
    total_steps = int(round(cycles * steps_per_cycle))
    time = np.linspace(0.0, float(cycles), total_steps + 1)
    dt = 1.0 / steps_per_cycle

    delta_psi = np.empty(total_steps + 1)
    delta_ph = np.empty(total_steps + 1)
    delta_p = np.empty(total_steps + 1)
    slow_state = np.empty(total_steps + 1)
    relay = np.empty(total_steps + 1, dtype=int)
    engagement = np.empty(total_steps + 1)
    cycle_modulation = np.empty(total_steps + 1)
    source_gain_program = np.empty(total_steps + 1)
    atp_return_load_program = np.empty(total_steps + 1)
    restriction = np.empty(total_steps + 1)
    recovery = np.empty(total_steps + 1)
    pump = np.empty(total_steps + 1)
    atp = np.empty(total_steps + 1)
    leak = np.empty(total_steps + 1)

    delta_psi[0] = initial_delta_psi
    delta_ph[0] = initial_delta_ph
    slow_state[0] = float(np.clip(initial_slow_state, 0.0, 1.0))
    relay[0] = int(initial_relay)

    fast = p.electrochemical
    for index, current_time in enumerate(time):
        _, source_gain_raw, atp_return_load_raw = cell_cycle_program(current_time)
        source_gain_program[index] = source_gain_raw
        atp_return_load_program[index] = atp_return_load_raw
        restriction[index] = max(float(restriction_input(current_time)), 0.0)
        recovery[index] = max(float(recovery_input(current_time)), 0.0)
        delta_p[index] = proton_motive_force(
            delta_psi[index], delta_ph[index], fast
        )
        relay[index] = relay_update(int(relay[index]), delta_p[index], fast)
        (
            cycle_modulation[index],
            source_gain_effective,
            atp_return_load_effective,
        ) = effective_program(
            slow_state[index],
            source_gain_raw,
            atp_return_load_raw,
        )
        engagement[index] = (
            cycle_modulation[index] * relay[index]
            + slow_state[index] * p.steady_engagement
        )
        dpsi, dph, flow = derivatives(
            delta_psi[index],
            delta_ph[index],
            engagement[index],
            source_gain_effective,
            atp_return_load_effective,
            fast,
        )
        pump[index], atp[index], leak[index], _ = flow
        dz = slow_state_derivative(
            slow_state[index],
            restriction[index],
            recovery[index],
            p,
        )
        if index == total_steps:
            break
        delta_psi[index + 1] = max(delta_psi[index] + dt * dpsi, 0.0)
        delta_ph[index + 1] = max(delta_ph[index] + dt * dph, 0.0)
        slow_state[index + 1] = float(
            np.clip(slow_state[index] + dt * dz, 0.0, 1.0)
        )
        relay[index + 1] = relay[index]

    return {
        "time": time,
        "delta_psi": delta_psi,
        "delta_pH": delta_ph,
        "chemical_voltage": fast.z_t_v_per_ph * delta_ph,
        "delta_p": delta_p,
        "slow_state": slow_state,
        "cycle_modulation": cycle_modulation,
        "relay": relay,
        "engagement": engagement,
        "etc_source_gain_program": source_gain_program,
        "atp_return_load_program": atp_return_load_program,
        "restriction_input": restriction,
        "recovery_input": recovery,
        "pump_flux_equivalent": pump,
        "atp_return_flux_equivalent": atp,
        "leak_flux_equivalent": leak,
    }


def window_metrics(
    result: dict[str, np.ndarray],
    start: float,
    end: float,
) -> dict[str, float]:
    """Quantify electrochemical trajectory variation in a time window."""

    if end <= start:
        raise ValueError("Metric window must have end > start.")
    time = result["time"]
    mask = (time >= start) & (time <= end)
    if np.count_nonzero(mask) < 3:
        raise ValueError("Metric window contains fewer than three samples.")
    delta_psi = result["delta_psi"][mask]
    chemical = result["chemical_voltage"][mask]
    delta_p = result["delta_p"][mask]
    relay = result["relay"][mask]
    scale_psi = 0.035
    scale_h = 0.012
    path_length = np.sum(
        np.sqrt(
            (np.diff(delta_psi) / scale_psi) ** 2
            + (np.diff(chemical) / scale_h) ** 2
        )
    )
    duration = float(time[mask][-1] - time[mask][0])
    return {
        "mean_slow_state": float(np.mean(result["slow_state"][mask])),
        "mean_cycle_modulation": float(
            np.mean(result["cycle_modulation"][mask])
        ),
        "delta_psi_span_mV": float(1000 * np.ptp(delta_psi)),
        "delta_pH_span": float(np.ptp(result["delta_pH"][mask])),
        "delta_p_span_mV": float(1000 * np.ptp(delta_p)),
        "state_space_path_per_cycle": float(path_length / duration),
        "relay_switches_per_cycle": float(
            np.count_nonzero(np.diff(relay)) / duration
        ),
    }


def simulate_slow_state_only(
    *,
    initial_slow_state: float,
    pulse_amplitude: float,
    pulse_duration: float,
    direction: str,
    washout_duration: float = 8.0,
    parameters: EnergeticStateReversalParameters | None = None,
    steps_per_cycle: int = 800,
) -> float:
    """Fast dose-duration classification without integrating the fast plant."""

    p = parameters or EnergeticStateReversalParameters()
    p.validate()
    if direction not in {"restriction", "recovery"}:
        raise ValueError("direction must be 'restriction' or 'recovery'.")
    if min(pulse_amplitude, pulse_duration, washout_duration) < 0:
        raise ValueError(
            "Pulse and input-free recovery durations must be non-negative."
        )
    z = float(np.clip(initial_slow_state, 0.0, 1.0))
    total = pulse_duration + washout_duration
    steps = max(int(round(total * steps_per_cycle)), 1)
    dt = 1.0 / steps_per_cycle
    for index in range(steps):
        current_time = index * dt
        active = current_time < pulse_duration
        restrict = direction == "restriction"
        recover = direction == "recovery"
        u_restrict = pulse_amplitude if active and restrict else 0.0
        u_recover = pulse_amplitude if active and recover else 0.0
        z = float(
            np.clip(
                z + dt * slow_state_derivative(z, u_restrict, u_recover, p),
                0.0,
                1.0,
            )
        )
    return z
