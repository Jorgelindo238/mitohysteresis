"""Numerical integration utilities for the five-state control model."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Iterable, Optional

import numpy as np
from scipy.integrate import solve_ivp

from .model_circuit import MitochondrialCircuitModel


@dataclass
class CircuitSimulationResult:
    t: np.ndarray
    y: np.ndarray
    delta_psi: np.ndarray
    delta_pH: np.ndarray
    geometry: np.ndarray
    rho: np.ndarray
    override: np.ndarray
    delta_p: np.ndarray
    h: np.ndarray
    geometry_setpoint: np.ndarray
    geometry_error: np.ndarray
    delta_p_setpoint: np.ndarray
    proton_error: np.ndarray
    pump_command: np.ndarray
    scheduled_gain: np.ndarray
    coupling: np.ndarray
    override_target: np.ndarray
    j_ox: np.ndarray
    j_gly: np.ndarray
    oxidative_fraction: np.ndarray
    phase: np.ndarray
    fusion_drive: np.ndarray
    fragmentation_drive: np.ndarray
    respiration_drive: np.ndarray
    model: MitochondrialCircuitModel
    success: bool
    solver_status: int
    solver_message: str
    cycles_to_close: int = 1
    closure_error: float = float("nan")

    @property
    def final_state(self) -> np.ndarray:
        return self.y[:, -1].copy()

    def check_periodicity(
        self,
        closure_rtol: float = 2e-3,
        closure_atol: float = 2e-5,
    ) -> Dict[str, Any]:
        scale = closure_atol + closure_rtol * np.maximum(np.abs(self.y[:, 0]), np.abs(self.y[:, -1]))
        per_state = np.abs(self.y[:, -1] - self.y[:, 0]) / scale
        worst_idx = int(np.argmax(per_state))
        closure_error = float(np.max(per_state))
        return {
            "mode": "periodicity",
            "passed": bool(self.success and closure_error < 1.0),
            "periodic": bool(self.success and closure_error < 1.0),
            "closure_error": closure_error,
            "worst_periodic_var": self.model.STATE_NAMES[worst_idx],
            "evaluated_vars": list(self.model.STATE_NAMES),
            "cycles_to_close": int(self.cycles_to_close),
            "solver_success": bool(self.success),
            "solver_message": self.solver_message,
        }

    def cycle_summary(self) -> Dict[str, float]:
        """Return phase-averaged control metrics for continuation analyses."""
        return {
            "sigma": float(self.model.sigma),
            "delta_psi_mean": float(np.mean(self.delta_psi)),
            "delta_pH_mean": float(np.mean(self.delta_pH)),
            "delta_p_mean": float(np.mean(self.delta_p)),
            "h_mean": float(np.mean(self.h)),
            "geometry_mean": float(np.mean(self.geometry)),
            "geometry_setpoint_mean": float(np.mean(self.geometry_setpoint)),
            "geometry_rmse": float(np.sqrt(np.mean(self.geometry_error**2))),
            "rho_mean": float(np.mean(self.rho)),
            "override_mean": float(np.mean(self.override)),
            "oxidative_fraction_mean": float(np.mean(self.oxidative_fraction)),
            "pump_command_mean": float(np.mean(self.pump_command)),
            "proton_rmse": float(np.sqrt(np.mean((self.delta_p_setpoint - self.delta_p) ** 2))),
            "cycles_to_close": int(self.cycles_to_close),
            "closure_error": float(self.closure_error),
        }


def _build_result(
    model: MitochondrialCircuitModel,
    t: np.ndarray,
    y: np.ndarray,
    *,
    success: bool = True,
    solver_status: int = 0,
    solver_message: str = "constructed",
    cycles_to_close: int = 1,
    closure_error: float = float("nan"),
) -> CircuitSimulationResult:
    records = [model.compute_control_layer(float(ti), y[:, idx]) for idx, ti in enumerate(t)]

    def values(key: str) -> np.ndarray:
        return np.asarray([record[key] for record in records], dtype=float)

    return CircuitSimulationResult(
        t=np.asarray(t, dtype=float),
        y=np.asarray(y, dtype=float),
        delta_psi=np.asarray(y[model.IDX_PSI], dtype=float),
        delta_pH=np.asarray(y[model.IDX_DPH], dtype=float),
        geometry=np.asarray(y[model.IDX_G], dtype=float),
        rho=np.asarray(y[model.IDX_RHO], dtype=float),
        override=np.asarray(y[model.IDX_W], dtype=float),
        delta_p=values("delta_p"),
        h=values("h"),
        geometry_setpoint=values("geometry_setpoint"),
        geometry_error=values("geometry_error"),
        delta_p_setpoint=values("delta_p_setpoint"),
        proton_error=values("proton_error"),
        pump_command=values("pump_command"),
        scheduled_gain=values("scheduled_gain"),
        coupling=values("coupling"),
        override_target=values("override_target"),
        j_ox=values("j_ox"),
        j_gly=values("j_gly"),
        oxidative_fraction=values("oxidative_fraction"),
        phase=values("phase"),
        fusion_drive=values("fusion_drive"),
        fragmentation_drive=values("fragmentation_drive"),
        respiration_drive=values("respiration_drive"),
        model=model,
        success=bool(success),
        solver_status=int(solver_status),
        solver_message=str(solver_message),
        cycles_to_close=int(cycles_to_close),
        closure_error=float(closure_error),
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
    initial = model.get_initial_conditions("healthy") if y0 is None else np.asarray(y0, dtype=float)
    if initial.shape != (5,):
        raise ValueError(f"Expected five initial states, received shape {initial.shape}")
    if t_eval is None:
        t_eval = np.linspace(t_span[0], t_span[1], 401)
    solution = solve_ivp(
        model.derivatives,
        t_span,
        initial,
        t_eval=np.asarray(t_eval, dtype=float),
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
    )


def simulate_to_periodic_cycle(
    model: MitochondrialCircuitModel,
    *,
    y0: Optional[np.ndarray] = None,
    t_eval: Optional[np.ndarray] = None,
    min_cycles: int = 4,
    max_cycles: int = 80,
    closure_rtol: float = 2e-3,
    closure_atol: float = 2e-5,
    rtol: float = 1e-7,
    atol: float = 1e-9,
    max_step: float = 0.25,
) -> CircuitSimulationResult:
    """Integrate complete forcing cycles until every state closes."""
    period = model.params.cell_cycle_period
    phase_t = np.linspace(0.0, period, 241) if t_eval is None else np.asarray(t_eval, dtype=float)
    if phase_t[0] != 0.0 or not np.isclose(phase_t[-1], period):
        raise ValueError("t_eval for periodic closure must span exactly one cycle from 0 to T")
    current = model.get_initial_conditions("healthy") if y0 is None else np.asarray(y0, dtype=float).copy()
    last_solution = None
    closure_error = float("inf")

    for cycle in range(1, max_cycles + 1):
        start = current.copy()
        last_solution = solve_ivp(
            model.derivatives,
            (0.0, period),
            start,
            t_eval=phase_t,
            method="RK45",
            rtol=rtol,
            atol=atol,
            max_step=max_step,
        )
        if not last_solution.success:
            raise RuntimeError(last_solution.message)
        current = last_solution.y[:, -1].copy()
        scale = closure_atol + closure_rtol * np.maximum(np.abs(start), np.abs(current))
        closure_error = float(np.max(np.abs(current - start) / scale))
        if cycle >= min_cycles and closure_error < 1.0:
            return _build_result(
                model,
                last_solution.t,
                last_solution.y,
                success=True,
                solver_status=last_solution.status,
                solver_message=last_solution.message,
                cycles_to_close=cycle,
                closure_error=closure_error,
            )

    raise RuntimeError(
        f"Periodic closure failed after {max_cycles} cycles; scaled error={closure_error:.3g}"
    )


def continuation_sweep(
    sigma_values: Iterable[float],
    *,
    initial_state: Optional[np.ndarray] = None,
    outer_loop_enabled: bool = True,
) -> tuple[list[CircuitSimulationResult], np.ndarray]:
    """Continue phase-closed solutions along the supplied stress sequence."""
    values = [float(value) for value in sigma_values]
    if not values:
        raise ValueError("sigma_values must not be empty")
    seed = initial_state
    results: list[CircuitSimulationResult] = []
    for sigma in values:
        model = MitochondrialCircuitModel(sigma=sigma, outer_loop_enabled=outer_loop_enabled)
        result = simulate_to_periodic_cycle(model, y0=seed)
        results.append(result)
        seed = result.y[:, 0].copy()
    return results, seed.copy()


def concatenate_cycles(results: Iterable[CircuitSimulationResult]) -> CircuitSimulationResult:
    """Concatenate consecutive cycle results while dropping duplicate boundaries."""
    items = list(results)
    if not items:
        raise ValueError("At least one result is required")
    period = items[0].model.params.cell_cycle_period
    t_parts: list[np.ndarray] = []
    y_parts: list[np.ndarray] = []
    for idx, item in enumerate(items):
        start = 0 if idx == 0 else 1
        t_parts.append(item.t[start:] + idx * period)
        y_parts.append(item.y[:, start:])
    return _build_result(
        items[-1].model,
        np.concatenate(t_parts),
        np.concatenate(y_parts, axis=1),
        success=all(item.success for item in items),
        solver_message="concatenated cycles",
        cycles_to_close=sum(item.cycles_to_close for item in items),
    )


__all__ = [
    "CircuitSimulationResult",
    "_build_result",
    "simulate",
    "simulate_to_periodic_cycle",
    "continuation_sweep",
    "concatenate_cycles",
]
