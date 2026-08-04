"""Numerical integration utilities for the five-state biophysical model."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, Optional, Sequence

import numpy as np
from scipy.integrate import solve_ivp

from .model_circuit import MitochondrialCircuitModel


SUPPORTED_SOLVERS = frozenset({"RK23", "RK45", "DOP853", "Radau", "BDF", "LSODA"})


def _validate_solver(method: str) -> str:
    if method not in SUPPORTED_SOLVERS:
        supported = ", ".join(sorted(SUPPORTED_SOLVERS))
        raise ValueError(f"Unsupported solver {method!r}; choose one of {supported}")
    return method


def _atol_vector(value: float | Sequence[float], size: int) -> np.ndarray:
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        return np.full(size, float(array), dtype=float)
    if array.shape != (size,):
        raise ValueError(f"closure_atol must be scalar or shape ({size},), got {array.shape}")
    if np.any(array <= 0.0):
        raise ValueError("closure_atol values must be positive")
    return array


def _endpoint_closure(
    start: np.ndarray,
    end: np.ndarray,
    *,
    rtol: float,
    atol: float | Sequence[float],
) -> np.ndarray:
    absolute = _atol_vector(atol, start.shape[0])
    scale = absolute + rtol * np.maximum(np.abs(start), np.abs(end))
    return np.abs(end - start) / scale


def _trajectory_closure(
    previous: np.ndarray,
    current: np.ndarray,
    *,
    rtol: float,
    atol: float | Sequence[float],
) -> np.ndarray:
    if previous.shape != current.shape:
        raise ValueError("Trajectory closure requires matching sampled waveforms")
    absolute = _atol_vector(atol, current.shape[0])[:, None]
    scale = absolute + rtol * np.maximum(np.abs(previous), np.abs(current))
    return np.max(np.abs(current - previous) / scale, axis=1)


@dataclass
class CircuitSimulationResult:
    t: np.ndarray
    y: np.ndarray
    delta_psi: np.ndarray
    delta_pH: np.ndarray
    delta_pH_eq: np.ndarray
    geometry: np.ndarray
    rho: np.ndarray
    override: np.ndarray
    delta_p: np.ndarray
    delta_p_signed: np.ndarray
    h: np.ndarray
    chemical_fraction: np.ndarray
    protonic_head: np.ndarray
    geometry_setpoint: np.ndarray
    geometry_error: np.ndarray
    geometry_target: np.ndarray
    damage_target: np.ndarray
    delta_p_setpoint: np.ndarray
    proton_error: np.ndarray
    pump_raw_unclipped: np.ndarray
    pump_raw: np.ndarray
    pump_command: np.ndarray
    scheduled_gain: np.ndarray
    area_factor: np.ndarray
    volume_factor: np.ndarray
    cristae_factor: np.ndarray
    leak_density_factor: np.ndarray
    redox_availability: np.ndarray
    backpressure: np.ndarray
    atp_demand: np.ndarray
    workload_flux: np.ndarray
    pump_flux: np.ndarray
    atp_return_flux: np.ndarray
    leak_flux: np.ndarray
    net_proton_flux: np.ndarray
    counterion_flux: np.ndarray
    delta_psi_rate: np.ndarray
    delta_pH_eq_rate: np.ndarray
    h_rate: np.ndarray
    coupling: np.ndarray
    override_target: np.ndarray
    oxidative_support: np.ndarray
    glycolytic_support: np.ndarray
    oxidative_allocation: np.ndarray
    j_ox: np.ndarray
    j_gly: np.ndarray
    oxidative_fraction: np.ndarray
    phase: np.ndarray
    fusion_drive: np.ndarray
    fragmentation_drive: np.ndarray
    respiration_drive: np.ndarray
    input_u_R: np.ndarray
    input_u_L: np.ndarray
    input_u_D: np.ndarray
    input_u_S: np.ndarray
    input_u_K: np.ndarray
    model: MitochondrialCircuitModel
    success: bool
    solver_status: int
    solver_message: str
    solver_method: str = "constructed"
    solver_nfev: int = 0
    solver_njev: int = 0
    solver_nlu: int = 0
    cycles_to_close: int = 1
    closure_error: float = float("nan")
    trajectory_closure_error: float = float("nan")
    endpoint_closure_per_state: Dict[str, float] = field(default_factory=dict)
    trajectory_closure_per_state: Dict[str, float] = field(default_factory=dict)

    @property
    def V(self) -> np.ndarray:
        """Canonical alias for the positive electrical magnitude state."""
        return self.delta_psi

    @property
    def final_state(self) -> np.ndarray:
        return self.y[:, -1].copy()

    def time_average(self, values: np.ndarray) -> float:
        """Trapezoidal time average without double-counting a periodic endpoint."""
        data = np.asarray(values, dtype=float)
        if data.shape != self.t.shape:
            raise ValueError(f"Expected values shape {self.t.shape}, received {data.shape}")
        duration = float(self.t[-1] - self.t[0])
        if duration <= 0.0:
            raise ValueError("Time average requires a positive-duration trajectory")
        return float(np.trapezoid(data, self.t) / duration)

    def time_fraction(self, condition: np.ndarray) -> float:
        return self.time_average(np.asarray(condition, dtype=float))

    def check_periodicity(
        self,
        closure_rtol: float = 2e-3,
        closure_atol: float | Sequence[float] = 2e-5,
    ) -> Dict[str, Any]:
        endpoint_values = _endpoint_closure(
            self.y[:, 0], self.y[:, -1], rtol=closure_rtol, atol=closure_atol
        )
        endpoint_by_state = {
            name: float(value) for name, value in zip(self.model.STATE_NAMES, endpoint_values)
        }
        endpoint_error = float(np.max(endpoint_values))
        worst_idx = int(np.argmax(endpoint_values))

        trajectory_error = float(self.trajectory_closure_error)
        trajectory_available = bool(np.isfinite(trajectory_error))
        endpoint_passed = endpoint_error < 1.0
        trajectory_passed = (not trajectory_available) or trajectory_error < 1.0
        passed = bool(self.success and endpoint_passed and trajectory_passed)
        return {
            "mode": "periodicity",
            "passed": passed,
            "periodic": passed,
            "closure_error": endpoint_error,
            "endpoint_closure_error": endpoint_error,
            "trajectory_closure_error": trajectory_error,
            "trajectory_closure_available": trajectory_available,
            "endpoint_closure_per_state": endpoint_by_state,
            "trajectory_closure_per_state": dict(self.trajectory_closure_per_state),
            "worst_periodic_var": self.model.STATE_NAMES[worst_idx],
            "evaluated_vars": list(self.model.STATE_NAMES),
            "cycles_to_close": int(self.cycles_to_close),
            "solver_success": bool(self.success),
            "solver_method": self.solver_method,
            "solver_message": self.solver_message,
        }

    def saturation_diagnostics(self) -> Dict[str, float]:
        p = self.model.params
        state_bounds = (
            (0.0, p.psi_max),
            (0.0, p.pH_max),
            (p.geometry_min, p.geometry_max),
            (0.0, p.damage_max),
            (0.0, 1.0),
        )
        diagnostics: Dict[str, float] = {
            "pump_saturation_low_fraction": self.time_fraction(
                self.pump_raw_unclipped <= 0.0
            ),
            "pump_saturation_high_fraction": self.time_fraction(
                self.pump_raw_unclipped >= 1.0
            ),
            "pump_saturation_any_fraction": self.time_fraction(
                (self.pump_raw_unclipped <= 0.0) | (self.pump_raw_unclipped >= 1.0)
            ),
            "backpressure_zero_fraction": self.time_fraction(self.backpressure <= 1e-12),
            "redox_zero_fraction": self.time_fraction(self.redox_availability <= 1e-12),
        }
        for index, (name, (lower, upper)) in enumerate(zip(self.model.STATE_NAMES, state_bounds)):
            tolerance = 1e-9 * max(1.0, abs(lower), abs(upper))
            values = self.y[index]
            diagnostics[f"{name}_lower_bound_fraction"] = self.time_fraction(
                values <= lower + tolerance
            )
            diagnostics[f"{name}_upper_bound_fraction"] = self.time_fraction(
                values >= upper - tolerance
            )
            diagnostics[f"{name}_min"] = float(np.min(values))
            diagnostics[f"{name}_max"] = float(np.max(values))
        return diagnostics

    def cycle_summary(self) -> Dict[str, float]:
        """Return quadrature-based cycle metrics and diagnostics."""
        summary = {
            "sigma": float(self.model.sigma),
            "V_mean": self.time_average(self.delta_psi),
            "delta_psi_mean": self.time_average(self.delta_psi),
            "delta_pH_mean": self.time_average(self.delta_pH),
            "delta_pH_eq_mean": self.time_average(self.delta_pH_eq),
            "delta_p_mean": self.time_average(self.delta_p),
            "h_mean": self.time_average(self.h),
            "chemical_fraction_mean": self.time_average(self.chemical_fraction),
            "protonic_head_mean": self.time_average(self.protonic_head),
            "geometry_mean": self.time_average(self.geometry),
            "geometry_setpoint_mean": self.time_average(self.geometry_setpoint),
            "geometry_rmse": float(np.sqrt(self.time_average(self.geometry_error**2))),
            "rho_mean": self.time_average(self.rho),
            "override_mean": self.time_average(self.override),
            "oxidative_fraction_mean": self.time_average(self.oxidative_fraction),
            "oxidative_allocation_mean": self.time_average(self.oxidative_allocation),
            "pump_command_mean": self.time_average(self.pump_command),
            "pump_flux_mean": self.time_average(self.pump_flux),
            "atp_return_flux_mean": self.time_average(self.atp_return_flux),
            "leak_flux_mean": self.time_average(self.leak_flux),
            "net_proton_flux_mean": self.time_average(self.net_proton_flux),
            "counterion_flux_mean": self.time_average(self.counterion_flux),
            "area_factor_mean": self.time_average(self.area_factor),
            "volume_factor_mean": self.time_average(self.volume_factor),
            "cristae_factor_mean": self.time_average(self.cristae_factor),
            "leak_density_factor_mean": self.time_average(self.leak_density_factor),
            "proton_rmse": float(
                np.sqrt(self.time_average((self.delta_p_setpoint - self.delta_p) ** 2))
            ),
            "cycles_to_close": int(self.cycles_to_close),
            "closure_error": float(self.closure_error),
            "trajectory_closure_error": float(self.trajectory_closure_error),
            "solver_nfev": int(self.solver_nfev),
        }
        summary.update(self.saturation_diagnostics())
        return summary


def _build_result(
    model: MitochondrialCircuitModel,
    t: np.ndarray,
    y: np.ndarray,
    *,
    success: bool = True,
    solver_status: int = 0,
    solver_message: str = "constructed",
    solver_method: str = "constructed",
    solver_nfev: int = 0,
    solver_njev: int = 0,
    solver_nlu: int = 0,
    cycles_to_close: int = 1,
    closure_error: float = float("nan"),
    trajectory_closure_error: float = float("nan"),
    endpoint_closure_per_state: Optional[Dict[str, float]] = None,
    trajectory_closure_per_state: Optional[Dict[str, float]] = None,
) -> CircuitSimulationResult:
    t_array = np.asarray(t, dtype=float)
    y_array = np.asarray(y, dtype=float)
    records = [
        model.compute_control_layer(float(time), y_array[:, index])
        for index, time in enumerate(t_array)
    ]

    def values(key: str) -> np.ndarray:
        return np.asarray([record[key] for record in records], dtype=float)

    return CircuitSimulationResult(
        t=t_array,
        y=y_array,
        delta_psi=np.asarray(y_array[model.IDX_PSI], dtype=float),
        delta_pH=np.asarray(y_array[model.IDX_DPH], dtype=float),
        delta_pH_eq=values("delta_pH_eq"),
        geometry=np.asarray(y_array[model.IDX_G], dtype=float),
        rho=np.asarray(y_array[model.IDX_RHO], dtype=float),
        override=np.asarray(y_array[model.IDX_W], dtype=float),
        delta_p=values("delta_p"),
        delta_p_signed=values("delta_p_signed"),
        h=values("h"),
        chemical_fraction=values("chemical_fraction"),
        protonic_head=values("protonic_head"),
        geometry_setpoint=values("geometry_setpoint"),
        geometry_error=values("geometry_error"),
        geometry_target=values("geometry_target"),
        damage_target=values("damage_target"),
        delta_p_setpoint=values("delta_p_setpoint"),
        proton_error=values("proton_error"),
        pump_raw_unclipped=values("pump_raw_unclipped"),
        pump_raw=values("pump_raw"),
        pump_command=values("pump_command"),
        scheduled_gain=values("scheduled_gain"),
        area_factor=values("area_factor"),
        volume_factor=values("volume_factor"),
        cristae_factor=values("cristae_factor"),
        leak_density_factor=values("leak_density_factor"),
        redox_availability=values("redox_availability"),
        backpressure=values("backpressure"),
        atp_demand=values("atp_demand"),
        workload_flux=values("workload_flux"),
        pump_flux=values("pump_flux"),
        atp_return_flux=values("atp_return_flux"),
        leak_flux=values("leak_flux"),
        net_proton_flux=values("net_proton_flux"),
        counterion_flux=values("counterion_flux"),
        delta_psi_rate=values("delta_psi_rate"),
        delta_pH_eq_rate=values("delta_pH_eq_rate"),
        h_rate=values("h_rate"),
        coupling=values("coupling"),
        override_target=values("override_target"),
        oxidative_support=values("oxidative_support"),
        glycolytic_support=values("glycolytic_support"),
        oxidative_allocation=values("oxidative_allocation"),
        j_ox=values("j_ox"),
        j_gly=values("j_gly"),
        oxidative_fraction=values("oxidative_fraction"),
        phase=values("phase"),
        fusion_drive=values("fusion_drive"),
        fragmentation_drive=values("fragmentation_drive"),
        respiration_drive=values("respiration_drive"),
        input_u_R=values("input_u_R"),
        input_u_L=values("input_u_L"),
        input_u_D=values("input_u_D"),
        input_u_S=values("input_u_S"),
        input_u_K=values("input_u_K"),
        model=model,
        success=bool(success),
        solver_status=int(solver_status),
        solver_message=str(solver_message),
        solver_method=str(solver_method),
        solver_nfev=int(solver_nfev),
        solver_njev=int(solver_njev),
        solver_nlu=int(solver_nlu),
        cycles_to_close=int(cycles_to_close),
        closure_error=float(closure_error),
        trajectory_closure_error=float(trajectory_closure_error),
        endpoint_closure_per_state=dict(endpoint_closure_per_state or {}),
        trajectory_closure_per_state=dict(trajectory_closure_per_state or {}),
    )


def simulate(
    model: MitochondrialCircuitModel,
    t_span: tuple[float, float],
    *,
    y0: Optional[np.ndarray] = None,
    t_eval: Optional[np.ndarray] = None,
    method: str = "RK45",
    rtol: float = 1e-7,
    atol: float = 1e-9,
    max_step: float = 0.25,
) -> CircuitSimulationResult:
    method = _validate_solver(method)
    initial = (
        model.get_initial_conditions("reference")
        if y0 is None
        else np.asarray(y0, dtype=float)
    )
    if initial.shape != (5,):
        raise ValueError(f"Expected five initial states, received shape {initial.shape}")
    evaluation_times = (
        np.linspace(t_span[0], t_span[1], 401)
        if t_eval is None
        else np.asarray(t_eval, dtype=float)
    )
    solution = solve_ivp(
        model.derivatives,
        t_span,
        initial,
        t_eval=evaluation_times,
        method=method,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    if not np.all(np.isfinite(solution.y)):
        raise RuntimeError("Non-finite values returned by the ODE solver")
    return _build_result(
        model,
        solution.t,
        solution.y,
        success=solution.success,
        solver_status=solution.status,
        solver_message=solution.message,
        solver_method=method,
        solver_nfev=solution.nfev,
        solver_njev=solution.njev,
        solver_nlu=solution.nlu,
    )


def simulate_to_periodic_cycle(
    model: MitochondrialCircuitModel,
    *,
    y0: Optional[np.ndarray] = None,
    t_eval: Optional[np.ndarray] = None,
    min_cycles: int = 4,
    max_cycles: int = 80,
    closure_rtol: float = 2e-3,
    closure_atol: float | Sequence[float] = 2e-5,
    method: str = "RK45",
    rtol: float = 1e-7,
    atol: float = 1e-9,
    max_step: float = 0.25,
) -> CircuitSimulationResult:
    """Integrate cycles until endpoint and sampled waveform both close."""
    method = _validate_solver(method)
    period = model.params.cell_cycle_period
    phase_t = (
        np.linspace(0.0, period, 241)
        if t_eval is None
        else np.asarray(t_eval, dtype=float)
    )
    if phase_t.ndim != 1 or phase_t.size < 2:
        raise ValueError("t_eval must be a one-dimensional cycle grid")
    if not np.isclose(phase_t[0], 0.0) or not np.isclose(phase_t[-1], period):
        raise ValueError("t_eval for periodic closure must span exactly one cycle from 0 to T")
    if np.any(np.diff(phase_t) <= 0.0):
        raise ValueError("t_eval must be strictly increasing")
    current = (
        model.get_initial_conditions("reference")
        if y0 is None
        else np.asarray(y0, dtype=float).copy()
    )
    if current.shape != (5,):
        raise ValueError(f"Expected five initial states, received shape {current.shape}")

    previous_waveform: Optional[np.ndarray] = None
    endpoint_values = np.full(5, np.inf)
    trajectory_values = np.full(5, np.inf)
    total_nfev = 0
    total_njev = 0
    total_nlu = 0

    for cycle in range(1, max_cycles + 1):
        start = current.copy()
        solution = solve_ivp(
            model.derivatives,
            (0.0, period),
            start,
            t_eval=phase_t,
            method=method,
            rtol=rtol,
            atol=atol,
            max_step=max_step,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        if not np.all(np.isfinite(solution.y)):
            raise RuntimeError("Non-finite values returned by the ODE solver")
        total_nfev += int(solution.nfev)
        total_njev += int(solution.njev)
        total_nlu += int(solution.nlu)
        current = solution.y[:, -1].copy()
        endpoint_values = _endpoint_closure(
            start, current, rtol=closure_rtol, atol=closure_atol
        )
        if previous_waveform is not None:
            trajectory_values = _trajectory_closure(
                previous_waveform, solution.y, rtol=closure_rtol, atol=closure_atol
            )
        previous_waveform = solution.y.copy()

        endpoint_error = float(np.max(endpoint_values))
        trajectory_error = float(np.max(trajectory_values))
        if cycle >= min_cycles and endpoint_error < 1.0 and trajectory_error < 1.0:
            endpoint_by_state = {
                name: float(value)
                for name, value in zip(model.STATE_NAMES, endpoint_values)
            }
            trajectory_by_state = {
                name: float(value)
                for name, value in zip(model.STATE_NAMES, trajectory_values)
            }
            return _build_result(
                model,
                solution.t,
                solution.y,
                success=True,
                solver_status=solution.status,
                solver_message=solution.message,
                solver_method=method,
                solver_nfev=total_nfev,
                solver_njev=total_njev,
                solver_nlu=total_nlu,
                cycles_to_close=cycle,
                closure_error=endpoint_error,
                trajectory_closure_error=trajectory_error,
                endpoint_closure_per_state=endpoint_by_state,
                trajectory_closure_per_state=trajectory_by_state,
            )

    raise RuntimeError(
        "Periodic closure failed after "
        f"{max_cycles} cycles; endpoint error={np.max(endpoint_values):.3g}, "
        f"trajectory error={np.max(trajectory_values):.3g}"
    )


def continuation_sweep(
    sigma_values: Iterable[float],
    *,
    initial_state: Optional[np.ndarray] = None,
    outer_loop_enabled: bool = True,
    inner_loop_enabled: bool = True,
    gain_scheduling_enabled: bool = True,
    method: str = "RK45",
    rtol: float = 1e-7,
    atol: float = 1e-9,
    max_step: float = 0.25,
) -> tuple[list[CircuitSimulationResult], np.ndarray]:
    """Continue phase-closed solutions along the supplied stress sequence."""
    values = [float(value) for value in sigma_values]
    if not values:
        raise ValueError("sigma_values must not be empty")
    seed = initial_state
    results: list[CircuitSimulationResult] = []
    for sigma in values:
        model = MitochondrialCircuitModel(
            sigma=sigma,
            outer_loop_enabled=outer_loop_enabled,
            inner_loop_enabled=inner_loop_enabled,
            gain_scheduling_enabled=gain_scheduling_enabled,
        )
        result = simulate_to_periodic_cycle(
            model,
            y0=seed,
            method=method,
            rtol=rtol,
            atol=atol,
            max_step=max_step,
        )
        results.append(result)
        seed = result.final_state
    return results, np.asarray(seed, dtype=float).copy()


def concatenate_cycles(results: Iterable[CircuitSimulationResult]) -> CircuitSimulationResult:
    """Concatenate cycles while dropping each repeated cycle boundary."""
    items = list(results)
    if not items:
        raise ValueError("At least one result is required")
    period = items[0].model.params.cell_cycle_period
    t_parts: list[np.ndarray] = []
    y_parts: list[np.ndarray] = []
    for index, item in enumerate(items):
        start = 0 if index == 0 else 1
        t_parts.append(item.t[start:] + index * period)
        y_parts.append(item.y[:, start:])
    return _build_result(
        items[-1].model,
        np.concatenate(t_parts),
        np.concatenate(y_parts, axis=1),
        success=all(item.success for item in items),
        solver_message="concatenated cycles",
        solver_method="concatenated",
        solver_nfev=sum(item.solver_nfev for item in items),
        solver_njev=sum(item.solver_njev for item in items),
        solver_nlu=sum(item.solver_nlu for item in items),
        cycles_to_close=sum(item.cycles_to_close for item in items),
    )


__all__ = [
    "CircuitSimulationResult",
    "SUPPORTED_SOLVERS",
    "_build_result",
    "concatenate_cycles",
    "continuation_sweep",
    "simulate",
    "simulate_to_periodic_cycle",
]
