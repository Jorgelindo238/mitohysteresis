"""Generate the auditable core analyses for the PLOS manuscript.

This script deliberately separates numerical observations from biological
interpretation.  It generates phase-closed reference and stress responses,
history protocols, controller/geometry ablations, a clamped-geometry
mechanism analysis, a prespecified multistart loop decomposition, actuator
representation sensitivities, recovery diagnostics, and solver-convergence
checks.  The heavier pseudo-arclength, basin, robustness and information
analyses live in ``analysis/formal_dynamics.py`` and are assembled by
``analysis/run_formal_validation.py``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import replace
from pathlib import Path
from typing import Iterable

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.model_circuit import (
    CircuitParameters,
    DisturbanceInputs,
    MitochondrialCircuitModel,
)
from src.simulation_circuit import CircuitSimulationResult, simulate, simulate_to_periodic_cycle


ARTIFACT_DIR = REPO_ROOT / "artifacts"
PERIOD_H = 24.0
PHASE_T = np.linspace(0.0, PERIOD_H, 121)
DEFAULT_STRESS_STEP = 0.025
STRESS_MAX = 1.20
COEXISTENCE_SIGMA = 0.20
ABLATION_SIGMA = 0.40
RECOVERY_START_SIGMA = 1.20
RECOVERY_FINAL_SIGMA = 0.0
RECOVERY_CYCLES = 12
STATE_SCALES = np.array([180.0, 0.40, 1.0, 0.50, 1.0], dtype=float)
DYNAMICS_PHASE_T = np.linspace(0.0, PERIOD_H, 49)
OPERATIONAL_W_GAP = 0.50
OPERATIONAL_P_GAP_MV = 20.0
PHASE_STATE_CLUSTER_TOLERANCE = 0.08


class GeometryClampedModel(MitochondrialCircuitModel):
    """Analysis-only model in which the morphology state is held fixed."""

    def __init__(self, *args, geometry_clamp: float, **kwargs) -> None:
        super().__init__(*args, **kwargs)
        self.geometry_clamp = float(geometry_clamp)

    def derivatives(self, t: float, y: np.ndarray) -> np.ndarray:
        state = np.asarray(y, dtype=float).copy()
        state[self.IDX_G] = self.geometry_clamp
        derivative = super().derivatives(t, state)
        derivative[self.IDX_G] = 0.0
        return derivative

    def compute_control_layer(self, t: float, y: np.ndarray) -> dict[str, float]:
        state = np.asarray(y, dtype=float).copy()
        state[self.IDX_G] = self.geometry_clamp
        return super().compute_control_layer(t, state)


def smooth_clip(value: float, lower: float, upper: float, width: float) -> float:
    """Return a differentiable approximation to ``clip(value, lower, upper)``.

    The difference of two softplus functions is bounded asymptotically and has
    unit slope away from the two transition layers.  It is used only for the
    actuator sensitivity analysis; the manuscript's base model retains its
    hard clip.
    """
    if not lower < upper:
        raise ValueError("smooth_clip requires lower < upper")
    if width <= 0.0:
        raise ValueError("smooth_clip width must be positive")
    scaled_low = (float(value) - lower) / width
    scaled_high = (float(value) - upper) / width
    return float(
        lower
        + width
        * (np.logaddexp(0.0, scaled_low) - np.logaddexp(0.0, scaled_high))
    )


class ActuatorSensitivityModel(MitochondrialCircuitModel):
    """Analysis-only actuator representation; the base model is unchanged."""

    def __init__(
        self,
        *args,
        actuator_kind: str,
        actuator_upper_bound: float = 1.0,
        smooth_width: float = 0.05,
        preserve_maximum_pump_capacity: bool = False,
        **kwargs,
    ) -> None:
        super().__init__(*args, **kwargs)
        if actuator_kind not in {"hard_clip", "smooth_clip"}:
            raise ValueError("actuator_kind must be 'hard_clip' or 'smooth_clip'")
        if actuator_upper_bound <= 0.0:
            raise ValueError("actuator_upper_bound must be positive")
        if smooth_width <= 0.0:
            raise ValueError("smooth_width must be positive")
        self.actuator_kind = actuator_kind
        self.actuator_upper_bound = float(actuator_upper_bound)
        self.smooth_width = float(smooth_width)
        self.preserve_maximum_pump_capacity = bool(preserve_maximum_pump_capacity)

    @property
    def actuator_flux_scale(self) -> float:
        if self.preserve_maximum_pump_capacity:
            return 1.0 / self.actuator_upper_bound
        return 1.0

    def actuate(self, pump_raw_unclipped: float) -> float:
        if self.actuator_kind == "hard_clip":
            return self._clip(
                pump_raw_unclipped, 0.0, self.actuator_upper_bound
            )
        return smooth_clip(
            pump_raw_unclipped,
            0.0,
            self.actuator_upper_bound,
            self.smooth_width,
        )

    def compute_control_layer(self, t: float, y: np.ndarray) -> dict[str, float]:
        """Recompute flux-dependent terms after applying the test actuator."""
        control = super().compute_control_layer(t, y)
        p = self.params
        state = np.asarray(y, dtype=float)
        delta_psi = self._clip(float(state[self.IDX_PSI]), 0.0, p.psi_max)
        delta_pH = self._clip(float(state[self.IDX_DPH]), 0.0, p.pH_max)
        override = self._clip(float(state[self.IDX_W]), 0.0, 1.0)

        pump_raw = self.actuate(control["pump_raw_unclipped"])
        pump_command = pump_raw * (1.0 - p.override_authority_loss * override)
        pump_flux = (
            p.pump_rate_max
            * self.actuator_flux_scale
            * control["cristae_factor"]
            * control["redox_availability"]
            * pump_command
            * control["backpressure"]
        )
        net_proton_flux = float(
            pump_flux - control["atp_return_flux"] - control["leak_flux"]
        )
        electrical_storage = control["area_factor"]
        chemical_buffer = control["volume_factor"]
        delta_psi_rate = (
            control["area_factor"] / electrical_storage
        ) * (net_proton_flux - control["counterion_flux"])
        delta_pH_eq_rate = (
            p.chemical_partition
            * control["area_factor"]
            / chemical_buffer
            * net_proton_flux
            - p.chemical_exchange_rate
            * (control["delta_pH_eq"] - p.chemical_environment_mV)
        )
        delta_pH_rate = delta_pH_eq_rate / p.gamma_pH_mV
        h_rate = float(
            (delta_psi_rate + delta_pH_eq_rate)
            / (delta_psi + p.epsilon_mV)
            - control["delta_p"]
            * delta_psi_rate
            / (delta_psi + p.epsilon_mV) ** 2
        )
        control.update(
            {
                "pump_raw": float(pump_raw),
                "pump_command": float(pump_command),
                "pump_flux": float(pump_flux),
                "net_proton_flux": net_proton_flux,
                "delta_psi_rate": float(delta_psi_rate),
                "delta_pH_eq_rate": float(delta_pH_eq_rate),
                "delta_pH_rate": float(delta_pH_rate),
                "h_rate": h_rate,
            }
        )
        return control


def json_safe(value):
    """Convert NumPy values and non-finite floats to strict JSON values."""
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return [json_safe(item) for item in value.tolist()]
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(path: Path, payload) -> None:
    path.write_text(
        json.dumps(json_safe(payload), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"No rows supplied for {path}")
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    key: ""
                    if isinstance(row.get(key), float) and not np.isfinite(row[key])
                    else row.get(key, "")
                    for key in fieldnames
                }
            )


def summarize(result: CircuitSimulationResult) -> dict[str, float | int | bool | str]:
    summary: dict[str, float | int | bool | str] = dict(result.cycle_summary())
    periodicity = result.check_periodicity()
    summary.update(
        {
            "periodic": bool(periodicity["passed"]),
            "solver_method": result.solver_method,
            "solver_nfev": int(result.solver_nfev),
            "delta_psi_min": float(np.min(result.delta_psi)),
            "delta_psi_max": float(np.max(result.delta_psi)),
            "delta_pH_min": float(np.min(result.delta_pH)),
            "delta_pH_max": float(np.max(result.delta_pH)),
            "delta_pH_eq_min": float(np.min(result.delta_pH_eq)),
            "delta_pH_eq_max": float(np.max(result.delta_pH_eq)),
            "delta_p_min": float(np.min(result.delta_p)),
            "delta_p_max": float(np.max(result.delta_p)),
            "h_min": float(np.min(result.h)),
            "h_max": float(np.max(result.h)),
            "geometry_min": float(np.min(result.geometry)),
            "geometry_max": float(np.max(result.geometry)),
            "rho_min": float(np.min(result.rho)),
            "rho_max": float(np.max(result.rho)),
            "override_min": float(np.min(result.override)),
            "override_max": float(np.max(result.override)),
            "pump_raw_unclipped_min": float(np.min(result.pump_raw_unclipped)),
            "pump_raw_unclipped_max": float(np.max(result.pump_raw_unclipped)),
            "pump_command_min": float(np.min(result.pump_command)),
            "pump_command_max": float(np.max(result.pump_command)),
        }
    )
    summary.update(result.saturation_diagnostics())
    return summary


def phase_rows(label: str, result: CircuitSimulationResult) -> list[dict[str, float | str]]:
    keys = (
        "V",
        "delta_psi",
        "delta_pH",
        "delta_pH_eq",
        "delta_p",
        "delta_p_signed",
        "h",
        "chemical_fraction",
        "protonic_head",
        "geometry_setpoint",
        "geometry",
        "geometry_target",
        "geometry_error",
        "rho",
        "damage_target",
        "override",
        "override_target",
        "delta_p_setpoint",
        "pump_raw_unclipped",
        "pump_command",
        "pump_flux",
        "atp_return_flux",
        "leak_flux",
        "net_proton_flux",
        "counterion_flux",
        "area_factor",
        "volume_factor",
        "cristae_factor",
        "leak_density_factor",
        "oxidative_allocation",
        "phase",
        "fusion_drive",
        "fragmentation_drive",
        "respiration_drive",
        "input_u_R",
        "input_u_L",
        "input_u_D",
        "input_u_S",
        "input_u_K",
    )
    rows: list[dict[str, float | str]] = []
    for index, time_h in enumerate(result.t):
        row: dict[str, float | str] = {
            "condition": label,
            "time_h": float(time_h),
            "sigma": float(result.model.sigma),
        }
        for key in keys:
            row[key] = float(getattr(result, key)[index])
        rows.append(row)
    return rows


def phase_closed(
    model: MitochondrialCircuitModel,
    *,
    y0: np.ndarray | None = None,
    method: str = "RK45",
    rtol: float = 1e-7,
    atol: float = 1e-9,
    max_step: float = 0.25,
) -> CircuitSimulationResult:
    return simulate_to_periodic_cycle(
        model,
        y0=y0,
        t_eval=PHASE_T,
        method=method,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        max_cycles=160,
    )


def phase_closed_dynamics(
    model: MitochondrialCircuitModel,
    *,
    y0: np.ndarray,
) -> CircuitSimulationResult:
    """Moderate-cost periodic closure used for prespecified multistart tests."""
    return simulate_to_periodic_cycle(
        model,
        y0=np.asarray(y0, dtype=float),
        t_eval=DYNAMICS_PHASE_T,
        method="RK45",
        rtol=1e-6,
        atol=1e-8,
        max_step=0.5,
        max_cycles=160,
    )


def coexistence_reference_cycles(
    *,
    use_core_tolerances: bool = False,
) -> dict[str, CircuitSimulationResult]:
    """Return phase-aligned low/high base responses at the declared input."""
    output: dict[str, CircuitSimulationResult] = {}
    solver = phase_closed if use_core_tolerances else phase_closed_dynamics
    for branch, regime in (
        ("low_W_high_P", "low_override"),
        ("high_W_low_P", "high_override"),
    ):
        model = MitochondrialCircuitModel(sigma=COEXISTENCE_SIGMA)
        output[branch] = solver(model, y0=model.get_initial_conditions(regime))
    return output


def multistart_seed_library(
    references: dict[str, CircuitSimulationResult],
    *,
    n_latin_hypercube: int = 8,
    random_seed: int = 20260723,
) -> list[dict[str, object]]:
    """Create phase-zero branch seeds plus a declared five-state multistart."""
    if n_latin_hypercube < 0:
        raise ValueError("n_latin_hypercube must be non-negative")
    seeds: list[dict[str, object]] = [
        {
            "seed_label": "coexistence_low_phase0",
            "seed_source": "base periodic response at sigma=0.2",
            "state": references["low_W_high_P"].y[:, 0].copy(),
        },
        {
            "seed_label": "coexistence_high_phase0",
            "seed_source": "base periodic response at sigma=0.2",
            "state": references["high_W_low_P"].y[:, 0].copy(),
        },
    ]
    if n_latin_hypercube == 0:
        return seeds

    # Bounds are an exploratory, phase-zero search box, not a biological prior.
    lower = np.array([95.0, 0.12, 0.42, 0.02, 0.01], dtype=float)
    upper = np.array([185.0, 0.52, 1.08, 0.48, 0.99], dtype=float)
    rng = np.random.default_rng(random_seed)
    unit = np.empty((n_latin_hypercube, 5), dtype=float)
    for dimension in range(5):
        unit[:, dimension] = (
            rng.permutation(n_latin_hypercube)
            + rng.random(n_latin_hypercube)
        ) / n_latin_hypercube
    states = lower + unit * (upper - lower)
    for index, state in enumerate(states, start=1):
        seeds.append(
            {
                "seed_label": f"lhs5d_{index:02d}",
                "seed_source": (
                    "deterministic Latin-hypercube phase-zero search box; "
                    f"random_seed={random_seed}"
                ),
                "state": state,
            }
        )
    return seeds


def _seed_columns(state: np.ndarray) -> dict[str, float]:
    return {
        "seed_V_mV": float(state[MitochondrialCircuitModel.IDX_PSI]),
        "seed_delta_pH_pH_units": float(state[MitochondrialCircuitModel.IDX_DPH]),
        "seed_G_dimensionless": float(state[MitochondrialCircuitModel.IDX_G]),
        "seed_rho_dimensionless": float(state[MitochondrialCircuitModel.IDX_RHO]),
        "seed_W_dimensionless": float(state[MitochondrialCircuitModel.IDX_W]),
    }


def _phase_state_columns(result: CircuitSimulationResult) -> dict[str, float]:
    phase_state = result.y[:, 0]
    return {
        "phase0_V_mV": float(phase_state[result.model.IDX_PSI]),
        "phase0_delta_pH_pH_units": float(phase_state[result.model.IDX_DPH]),
        "phase0_G_dimensionless": float(phase_state[result.model.IDX_G]),
        "phase0_rho_dimensionless": float(phase_state[result.model.IDX_RHO]),
        "phase0_W_dimensionless": float(phase_state[result.model.IDX_W]),
    }


def _phase_state_from_row(row: dict) -> np.ndarray:
    return np.array(
        [
            row["phase0_V_mV"],
            row["phase0_delta_pH_pH_units"],
            row["phase0_G_dimensionless"],
            row["phase0_rho_dimensionless"],
            row["phase0_W_dimensionless"],
        ],
        dtype=float,
    )


def _outcome_label(summary: dict) -> str:
    if not bool(summary.get("periodic", False)):
        return "not_phase_closed"
    override_mean = float(summary["override_mean"])
    if override_mean <= 0.25:
        return "low_W_high_P_like"
    if override_mean >= 0.75:
        return "high_W_low_P_like"
    return "intermediate_W_response"


def _nearest_reference_diagnostics(
    result: CircuitSimulationResult,
    references: dict[str, CircuitSimulationResult],
) -> dict[str, float | str]:
    state = result.y[:, 0]
    distances = {
        label: float(np.linalg.norm((state - reference.y[:, 0]) / STATE_SCALES))
        for label, reference in references.items()
    }
    nearest = min(distances, key=distances.get)
    return {
        "nearest_base_branch": nearest,
        "distance_to_base_low_scaled": distances["low_W_high_P"],
        "distance_to_base_high_scaled": distances["high_W_low_P"],
    }


def _cluster_count(rows: list[dict]) -> int:
    """Greedy diagnostic count; not a proof of the number of attractors."""
    centers: list[np.ndarray] = []
    for row in rows:
        if not bool(row.get("periodic", False)):
            continue
        state = _phase_state_from_row(row)
        if not any(
            np.linalg.norm((state - center) / STATE_SCALES)
            <= PHASE_STATE_CLUSTER_TOLERANCE
            for center in centers
        ):
            centers.append(state)
    return len(centers)


def summarize_multistart_group(rows: list[dict]) -> dict[str, object]:
    """Summarize recurrent outcomes without making a global necessity claim."""
    recurring = [row for row in rows if bool(row.get("periodic", False))]
    outcomes = {
        label: sum(row.get("branch_outcome") == label for row in recurring)
        for label in (
            "low_W_high_P_like",
            "high_W_low_P_like",
            "intermediate_W_response",
        )
    }
    if recurring:
        override_values = np.asarray(
            [float(row["override_mean"]) for row in recurring], dtype=float
        )
        pmf_values = np.asarray(
            [float(row["delta_p_mean"]) for row in recurring], dtype=float
        )
        geometry_values = np.asarray(
            [float(row["geometry_mean"]) for row in recurring], dtype=float
        )
        saturation_values = np.asarray(
            [float(row["pump_saturation_high_fraction"]) for row in recurring],
            dtype=float,
        )
        w_gap = float(np.ptp(override_values))
        p_gap = float(np.ptp(pmf_values))
        g_gap = float(np.ptp(geometry_values))
        saturation_min = float(np.min(saturation_values))
        saturation_max = float(np.max(saturation_values))
    else:
        w_gap = p_gap = g_gap = saturation_min = saturation_max = float("nan")

    by_seed = {str(row["seed_label"]): row for row in recurring}
    standard_pair = [
        by_seed.get("coexistence_low_phase0"),
        by_seed.get("coexistence_high_phase0"),
    ]
    standard_pair_available = all(row is not None for row in standard_pair)
    if standard_pair_available:
        standard_w_gap = abs(
            float(standard_pair[0]["override_mean"])
            - float(standard_pair[1]["override_mean"])
        )
        standard_p_gap = abs(
            float(standard_pair[0]["delta_p_mean"])
            - float(standard_pair[1]["delta_p_mean"])
        )
    else:
        standard_w_gap = standard_p_gap = float("nan")
    standard_pair_distinct = bool(
        standard_pair_available
        and standard_w_gap >= OPERATIONAL_W_GAP
        and standard_p_gap >= OPERATIONAL_P_GAP_MV
    )
    multistart_distinct = bool(
        len(recurring) >= 2
        and w_gap >= OPERATIONAL_W_GAP
        and p_gap >= OPERATIONAL_P_GAP_MV
    )
    return {
        "n_seeds": len(rows),
        "n_phase_closed": len(recurring),
        "n_failed_to_close": len(rows) - len(recurring),
        "n_low_W_high_P_like": outcomes["low_W_high_P_like"],
        "n_high_W_low_P_like": outcomes["high_W_low_P_like"],
        "n_intermediate_W_response": outcomes["intermediate_W_response"],
        "phase_state_cluster_count_at_declared_tolerance": _cluster_count(rows),
        "phase_state_cluster_tolerance_scaled_euclidean": (
            PHASE_STATE_CLUSTER_TOLERANCE
        ),
        "override_mean_gap": w_gap,
        "delta_p_mean_gap_mV": p_gap,
        "geometry_mean_gap_dimensionless": g_gap,
        "nominal_raw_ge_1_fraction_min": saturation_min,
        "nominal_raw_ge_1_fraction_max": saturation_max,
        "standard_branch_seed_override_gap": standard_w_gap,
        "standard_branch_seed_delta_p_gap_mV": standard_p_gap,
        "standard_branch_seed_operational_two_response_criterion_met": (
            standard_pair_distinct
        ),
        "multistart_operational_two_response_criterion_met": multistart_distinct,
        "interpretation_guard": (
            "Finite multistart evidence describes only the tested phase-zero "
            "search box and does not establish global necessity or exclude "
            "other attractors or subharmonic responses."
        ),
    }


def loop_intervention_specifications() -> dict[str, dict[str, object]]:
    """Prespecified path removals for the same-input loop decomposition."""
    return {
        "base_full_model": {
            "zero_parameters": (),
            "definition": "No path removed.",
        },
        "geometry_to_physics_removed": {
            "zero_parameters": (
                "geometry_area_gain",
                "geometry_volume_gain",
                "geometry_cristae_gain",
                "geometry_leak_gain",
            ),
            "definition": (
                "Remove G effects on area/capacitance, matrix buffering, "
                "cristae/complex density, and leak density."
            ),
        },
        "geometry_to_controller_removed": {
            "zero_parameters": ("geometry_to_proton_gain",),
            "definition": "Remove geometry error from the protonic set point.",
        },
        "geometry_to_selector_and_morphology_removed": {
            "zero_parameters": (
                "override_geometry_gain",
                "geometry_pmf_gain",
                "geometry_chemical_fraction_gain",
                "geometry_damage_loss",
            ),
            "definition": (
                "Remove geometry deficit from W and energetic/impairment "
                "inputs from the dynamic morphology target."
            ),
        },
        "all_geometry_mediated_paths_removed": {
            "zero_parameters": (
                "geometry_area_gain",
                "geometry_volume_gain",
                "geometry_cristae_gain",
                "geometry_leak_gain",
                "geometry_to_proton_gain",
                "override_geometry_gain",
                "geometry_pmf_gain",
                "geometry_chemical_fraction_gain",
                "geometry_damage_loss",
            ),
            "definition": (
                "Remove every declared geometry-to-physics, geometry-to-"
                "controller, geometry-to-selector, and dynamic morphology "
                "feedback path while retaining the phase-programmed G state."
            ),
        },
        "proton_deficit_to_W_removed": {
            "zero_parameters": ("override_proton_gain",),
            "definition": "Remove protonic-head deficit from the selector drive.",
        },
        "impairment_to_W_removed": {
            "zero_parameters": ("override_damage_gain",),
            "definition": "Remove latent impairment rho from the selector drive.",
        },
        "selector_self_feedback_removed": {
            "zero_parameters": ("override_self_feedback",),
            "definition": "Remove W self-feedback from the selector drive.",
        },
    }


def _parameters_with_zeros(parameter_names: tuple[str, ...]) -> CircuitParameters:
    unknown = [name for name in parameter_names if not hasattr(CircuitParameters(), name)]
    if unknown:
        raise ValueError(f"Unknown CircuitParameters fields: {unknown}")
    return replace(
        CircuitParameters(),
        **{name: 0.0 for name in parameter_names},
    )


def loop_decomposition_analysis(
    *,
    n_latin_hypercube: int = 8,
) -> tuple[list[dict], list[dict], dict[str, object]]:
    """Run the prespecified loop removals at the coexistence input."""
    references = coexistence_reference_cycles()
    seeds = multistart_seed_library(
        references, n_latin_hypercube=n_latin_hypercube
    )
    specifications = loop_intervention_specifications()
    rows: list[dict] = []
    summaries: list[dict] = []
    for intervention, specification in specifications.items():
        zero_parameters = tuple(specification["zero_parameters"])
        intervention_rows: list[dict] = []
        for seed in seeds:
            state = np.asarray(seed["state"], dtype=float)
            model = MitochondrialCircuitModel(
                _parameters_with_zeros(zero_parameters),
                sigma=COEXISTENCE_SIGMA,
            )
            base_row: dict[str, object] = {
                "analysis": "prespecified_loop_decomposition",
                "sigma": COEXISTENCE_SIGMA,
                "intervention": intervention,
                "intervention_definition": specification["definition"],
                "parameters_set_to_zero": ";".join(zero_parameters),
                "seed_label": seed["seed_label"],
                "seed_source": seed["seed_source"],
                **_seed_columns(state),
            }
            try:
                result = phase_closed_dynamics(model, y0=state)
                summary = summarize(result)
                row = {
                    **base_row,
                    **summary,
                    **_phase_state_columns(result),
                    **_nearest_reference_diagnostics(result, references),
                }
                row["branch_outcome"] = _outcome_label(row)
                row["run_status"] = "phase_closed"
                row["error"] = ""
            except RuntimeError as exc:
                row = {
                    **base_row,
                    "periodic": False,
                    "branch_outcome": "not_phase_closed",
                    "run_status": "failed_to_close",
                    "error": str(exc),
                }
            rows.append(row)
            intervention_rows.append(row)
        group = summarize_multistart_group(intervention_rows)
        summaries.append(
            {
                "intervention": intervention,
                "intervention_definition": specification["definition"],
                "parameters_set_to_zero": ";".join(zero_parameters),
                **group,
            }
        )
    metadata = {
        "analysis": "prespecified_loop_decomposition",
        "sigma": COEXISTENCE_SIGMA,
        "state_order": list(MitochondrialCircuitModel.CANONICAL_STATE_NAMES),
        "state_units": ["mV", "pH units", "dimensionless", "dimensionless", "dimensionless"],
        "seed_design": {
            "phase_aligned_branch_seeds": 2,
            "latin_hypercube_seeds": n_latin_hypercube,
            "latin_hypercube_random_seed": 20260723,
            "search_box_lower": [95.0, 0.12, 0.42, 0.02, 0.01],
            "search_box_upper": [185.0, 0.52, 1.08, 0.48, 0.99],
        },
        "operational_gap_thresholds": {
            "override_mean_gap": OPERATIONAL_W_GAP,
            "delta_p_mean_gap_mV": OPERATIONAL_P_GAP_MV,
        },
        "numerical_settings": {
            "phase_samples_per_24h_cycle": int(DYNAMICS_PHASE_T.size),
            "solver": "RK45",
            "rtol": 1e-6,
            "atol": 1e-8,
            "max_step_h": 0.5,
            "max_cycles": 160,
            "periodicity_criterion": (
                "endpoint and successive-waveform scaled closure using "
                "CircuitSimulationResult.check_periodicity"
            ),
        },
        "interventions": specifications,
        "claim_scope": (
            "Outcomes are finite multistart recurrence diagnostics. A collapsed "
            "tested seed set is not a proof that a path is globally necessary."
        ),
    }
    return rows, summaries, metadata


def actuator_sensitivity_specifications() -> dict[str, dict[str, object]]:
    return {
        "base_hard_clip_1p00": {
            "actuator_kind": "hard_clip",
            "upper_bound": 1.0,
            "smooth_width": 0.05,
            "preserve_capacity": False,
        },
        "smooth_clip_1p00_width_0p025": {
            "actuator_kind": "smooth_clip",
            "upper_bound": 1.0,
            "smooth_width": 0.025,
            "preserve_capacity": False,
        },
        "smooth_clip_1p00_width_0p050": {
            "actuator_kind": "smooth_clip",
            "upper_bound": 1.0,
            "smooth_width": 0.05,
            "preserve_capacity": False,
        },
        "smooth_clip_1p00_width_0p100": {
            "actuator_kind": "smooth_clip",
            "upper_bound": 1.0,
            "smooth_width": 0.10,
            "preserve_capacity": False,
        },
        "hard_clip_1p25_capacity_preserved": {
            "actuator_kind": "hard_clip",
            "upper_bound": 1.25,
            "smooth_width": 0.05,
            "preserve_capacity": True,
        },
        "hard_clip_1p50_capacity_preserved": {
            "actuator_kind": "hard_clip",
            "upper_bound": 1.50,
            "smooth_width": 0.05,
            "preserve_capacity": True,
        },
        "hard_clip_1p50_unscaled_capacity": {
            "actuator_kind": "hard_clip",
            "upper_bound": 1.50,
            "smooth_width": 0.05,
            "preserve_capacity": False,
        },
    }


def _actuator_diagnostics(
    result: CircuitSimulationResult,
    model: ActuatorSensitivityModel,
) -> dict[str, float | str | bool]:
    raw = np.asarray(result.pump_raw_unclipped, dtype=float)
    effective = np.asarray(result.pump_raw, dtype=float)
    upper = model.actuator_upper_bound
    width = model.smooth_width
    return {
        "actuator_kind": model.actuator_kind,
        "actuator_upper_bound_dimensionless": upper,
        "smooth_transition_width_dimensionless": width,
        "maximum_pump_capacity_preserved": model.preserve_maximum_pump_capacity,
        "pump_flux_scale": model.actuator_flux_scale,
        "raw_above_actuator_upper_fraction": result.time_fraction(raw >= upper),
        "raw_below_zero_fraction": result.time_fraction(raw <= 0.0),
        "actual_hard_upper_saturation_fraction": (
            result.time_fraction(raw >= upper)
            if model.actuator_kind == "hard_clip"
            else 0.0
        ),
        "smooth_upper_transition_layer_fraction": (
            result.time_fraction(raw >= upper - 3.0 * width)
            if model.actuator_kind == "smooth_clip"
            else 0.0
        ),
        "effective_actuator_input_min": float(np.min(effective)),
        "effective_actuator_input_max": float(np.max(effective)),
        "saturation_definition": (
            "actual_hard_upper_saturation_fraction uses raw >= configured "
            "upper bound; pump_saturation_high_fraction remains the legacy "
            "nominal raw >= 1 diagnostic for cross-file compatibility."
        ),
    }


def actuator_sensitivity_analysis(
    *,
    n_latin_hypercube: int = 4,
) -> tuple[list[dict], list[dict], dict[str, object]]:
    """Test representation and upper-bound dependence without changing the base."""
    references = coexistence_reference_cycles()
    seeds = multistart_seed_library(
        references,
        n_latin_hypercube=n_latin_hypercube,
        random_seed=20260724,
    )
    specifications = actuator_sensitivity_specifications()
    rows: list[dict] = []
    summaries: list[dict] = []
    for configuration, specification in specifications.items():
        configuration_rows: list[dict] = []
        for seed in seeds:
            state = np.asarray(seed["state"], dtype=float)
            model = ActuatorSensitivityModel(
                sigma=COEXISTENCE_SIGMA,
                actuator_kind=str(specification["actuator_kind"]),
                actuator_upper_bound=float(specification["upper_bound"]),
                smooth_width=float(specification["smooth_width"]),
                preserve_maximum_pump_capacity=bool(
                    specification["preserve_capacity"]
                ),
            )
            base_row: dict[str, object] = {
                "analysis": "actuator_representation_sensitivity",
                "sigma": COEXISTENCE_SIGMA,
                "configuration": configuration,
                "seed_label": seed["seed_label"],
                "seed_source": seed["seed_source"],
                **_seed_columns(state),
            }
            try:
                result = phase_closed_dynamics(model, y0=state)
                row = {
                    **base_row,
                    **summarize(result),
                    **_phase_state_columns(result),
                    **_nearest_reference_diagnostics(result, references),
                    **_actuator_diagnostics(result, model),
                }
                row["branch_outcome"] = _outcome_label(row)
                row["run_status"] = "phase_closed"
                row["error"] = ""
            except RuntimeError as exc:
                row = {
                    **base_row,
                    "periodic": False,
                    "branch_outcome": "not_phase_closed",
                    "run_status": "failed_to_close",
                    "error": str(exc),
                }
            rows.append(row)
            configuration_rows.append(row)
        group = summarize_multistart_group(configuration_rows)
        summaries.append(
            {
                "configuration": configuration,
                **specification,
                **group,
            }
        )
    metadata = {
        "analysis": "actuator_representation_sensitivity",
        "sigma": COEXISTENCE_SIGMA,
        "base_model_changed": False,
        "analysis_only_subclass": "ActuatorSensitivityModel",
        "smooth_map": (
            "u = width*[softplus(raw/width) - "
            "softplus((raw-upper_bound)/width)]"
        ),
        "smooth_map_property": (
            "Differentiable, asymptotically bounded, and approximately unit "
            "gain outside the two transition layers."
        ),
        "capacity_preserving_bound_test": (
            "For the labelled expanded-bound cases, pump_rate_max is multiplied "
            "by 1/upper_bound so maximum pump flux authority is unchanged."
        ),
        "seed_design": {
            "phase_aligned_branch_seeds": 2,
            "latin_hypercube_seeds": n_latin_hypercube,
            "latin_hypercube_random_seed": 20260724,
        },
        "numerical_settings": {
            "phase_samples_per_24h_cycle": int(DYNAMICS_PHASE_T.size),
            "solver": "RK45",
            "rtol": 1e-6,
            "atol": 1e-8,
            "max_step_h": 0.5,
            "max_cycles": 160,
        },
        "claim_scope": (
            "This is an actuator-representation sensitivity analysis at one "
            "input, not a continuation proof over actuator parameters."
        ),
    }
    return rows, summaries, metadata


def history_sweep(
    values: Iterable[float],
    *,
    initial_state: np.ndarray | None = None,
) -> list[CircuitSimulationResult]:
    seed = None if initial_state is None else np.asarray(initial_state, dtype=float).copy()
    output: list[CircuitSimulationResult] = []
    for sigma in values:
        model = MitochondrialCircuitModel(sigma=float(sigma))
        result = phase_closed(model, y0=seed)
        output.append(result)
        # Phase zero and phase T are equivalent on a closed cycle.  final_state
        # avoids relying on a raw solver state from a previous forcing phase.
        seed = result.final_state
    return output


def transition_bracket(rows_in_path_order: list[dict], *, to_high: bool) -> dict:
    previous = rows_in_path_order[0]
    for current in rows_in_path_order[1:]:
        crossed = (
            float(previous["override_mean"]) < 0.5 <= float(current["override_mean"])
            if to_high
            else float(previous["override_mean"]) >= 0.5 > float(current["override_mean"])
        )
        if crossed:
            return {
                "sigma_low": min(float(previous["sigma"]), float(current["sigma"])),
                "sigma_high": max(float(previous["sigma"]), float(current["sigma"])),
                "left_override_mean": float(previous["override_mean"]),
                "right_override_mean": float(current["override_mean"]),
            }
        previous = current
    raise RuntimeError("No W=0.5 crossing was found on the supplied path")


def controller_ablations() -> tuple[list[dict], dict[str, CircuitSimulationResult]]:
    base = CircuitParameters()
    configurations = {
        "full": (base, True, True, True),
        "outer_off": (base, False, True, True),
        "inner_off": (base, True, False, True),
        "fixed_inner_gain": (base, True, True, False),
        "feedforward_only": (base, False, False, False),
        "geometry_physics_zero": (
            replace(
                base,
                geometry_area_gain=0.0,
                geometry_volume_gain=0.0,
                geometry_cristae_gain=0.0,
                geometry_leak_gain=0.0,
            ),
            True,
            True,
            True,
        ),
    }
    rows: list[dict] = []
    results: dict[str, CircuitSimulationResult] = {}
    for label, (params, outer, inner, schedule) in configurations.items():
        model = MitochondrialCircuitModel(
            params,
            sigma=ABLATION_SIGMA,
            outer_loop_enabled=outer,
            inner_loop_enabled=inner,
            gain_scheduling_enabled=schedule,
        )
        result = phase_closed(model, y0=model.get_initial_conditions("reference"))
        results[label] = result
        rows.append({"configuration": label, **summarize(result)})
    return rows, results


def selector_ablation() -> list[dict]:
    rows: list[dict] = []
    for feedback_label, self_feedback in (("on", 0.86), ("off", 0.0)):
        params = replace(CircuitParameters(), override_self_feedback=self_feedback)
        for regime in ("low_override", "high_override"):
            model = MitochondrialCircuitModel(params, sigma=COEXISTENCE_SIGMA)
            result = phase_closed(model, y0=model.get_initial_conditions(regime))
            rows.append(
                {
                    "selector_self_feedback": feedback_label,
                    "initial_regime": regime,
                    **summarize(result),
                }
            )
    return rows


def clamped_geometry_analysis() -> list[dict]:
    """Separate physical and controller paths at sigma=0 and coexistence.

    At sigma=0.2, low- and high-W phase-zero periodic responses are declared
    separately and followed from opposite ends of the clamp grid.  The
    ``declared_seed_branch`` field describes the initialized path, whereas
    ``branch_outcome`` records what the integration actually approached.
    """
    base = CircuitParameters()
    no_physics = replace(
        base,
        geometry_area_gain=0.0,
        geometry_volume_gain=0.0,
        geometry_cristae_gain=0.0,
        geometry_leak_gain=0.0,
    )
    configurations = {
        "full_maps_plus_outer_control": (base, True),
        "physical_maps_only": (base, False),
        "outer_control_only": (no_physics, True),
        "neither_maps_nor_outer": (no_physics, False),
    }
    sigma_zero_model = MitochondrialCircuitModel(sigma=0.0)
    sigma_zero_reference = phase_closed(
        sigma_zero_model,
        y0=sigma_zero_model.get_initial_conditions("reference"),
    )
    coexistence_references = coexistence_reference_cycles(use_core_tolerances=True)
    conditions = {
        0.0: (
            (
                "reference",
                "base phase-zero periodic response at sigma=0.0",
                sigma_zero_reference.y[:, 0],
                np.linspace(1.05, 0.55, 11),
            ),
        ),
        COEXISTENCE_SIGMA: (
            (
                "low_W_high_P",
                "base low-W phase-zero periodic response at sigma=0.2",
                coexistence_references["low_W_high_P"].y[:, 0],
                np.linspace(1.05, 0.55, 11),
            ),
            (
                "high_W_low_P",
                "base high-W phase-zero periodic response at sigma=0.2",
                coexistence_references["high_W_low_P"].y[:, 0],
                np.linspace(0.55, 1.05, 11),
            ),
        ),
    }
    rows: list[dict] = []
    for configuration, (params, outer_enabled) in configurations.items():
        for sigma, paths in conditions.items():
            for declared_branch, seed_source, initial_seed, geometry_values in paths:
                seed = np.asarray(initial_seed, dtype=float).copy()
                path_direction = (
                    "ascending"
                    if geometry_values[-1] > geometry_values[0]
                    else "descending"
                )
                for path_step, geometry in enumerate(geometry_values):
                    model = GeometryClampedModel(
                        params,
                        sigma=float(sigma),
                        geometry_clamp=float(geometry),
                        outer_loop_enabled=outer_enabled,
                    )
                    seed = np.asarray(seed, dtype=float).copy()
                    seed[model.IDX_G] = geometry
                    step_seed = seed.copy()
                    result = phase_closed(model, y0=seed)
                    seed = result.final_state
                    seed[model.IDX_G] = geometry
                    row = {
                        "analysis": "clamped_geometry_path_decomposition",
                        "configuration": configuration,
                        "physical_geometry_maps_enabled": configuration
                        in {"full_maps_plus_outer_control", "physical_maps_only"},
                        "outer_geometry_control_enabled": bool(outer_enabled),
                        "declared_seed_branch": declared_branch,
                        "seed_source": seed_source,
                        "geometry_path_direction": path_direction,
                        "path_step": path_step,
                        "geometry_clamp": float(geometry),
                        "geometry_clamp_unit": "dimensionless normalized morphology index",
                        **_seed_columns(step_seed),
                        **summarize(result),
                        **_phase_state_columns(result),
                    }
                    row["branch_outcome"] = _outcome_label(row)
                    if np.isclose(sigma, COEXISTENCE_SIGMA):
                        row.update(
                            _nearest_reference_diagnostics(
                                result, coexistence_references
                            )
                        )
                    else:
                        row.update(
                            {
                                "nearest_base_branch": "sigma0_reference",
                                "distance_to_base_low_scaled": "",
                                "distance_to_base_high_scaled": "",
                            }
                        )
                    rows.append(row)
    return rows


def summarize_geometry_clamp_groups(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple[object, ...], list[dict]] = {}
    for row in rows:
        key = (
            row["configuration"],
            float(row["sigma"]),
            row["declared_seed_branch"],
            row["geometry_path_direction"],
        )
        grouped.setdefault(key, []).append(row)
    summaries: list[dict] = []
    for (
        configuration,
        sigma,
        declared_branch,
        path_direction,
    ), group in grouped.items():
        ordered = sorted(group, key=lambda row: int(row["path_step"]))
        pmf = np.asarray([float(row["delta_p_mean"]) for row in ordered])
        voltage = np.asarray([float(row["V_mean"]) for row in ordered])
        delta_pH = np.asarray([float(row["delta_pH_mean"]) for row in ordered])
        override = np.asarray([float(row["override_mean"]) for row in ordered])
        saturation = np.asarray(
            [float(row["pump_saturation_high_fraction"]) for row in ordered]
        )
        summaries.append(
            {
                "configuration": configuration,
                "sigma": sigma,
                "declared_seed_branch": declared_branch,
                "geometry_path_direction": path_direction,
                "n_clamp_values": len(ordered),
                "all_phase_closed": all(bool(row["periodic"]) for row in ordered),
                "geometry_clamp_start": float(ordered[0]["geometry_clamp"]),
                "geometry_clamp_end": float(ordered[-1]["geometry_clamp"]),
                "delta_p_mean_range_mV": float(np.ptp(pmf)),
                "V_mean_range_mV": float(np.ptp(voltage)),
                "delta_pH_mean_range_pH_units": float(np.ptp(delta_pH)),
                "override_mean_range": float(np.ptp(override)),
                "nominal_raw_ge_1_fraction_min": float(np.min(saturation)),
                "nominal_raw_ge_1_fraction_max": float(np.max(saturation)),
                "observed_branch_outcomes": ";".join(
                    sorted({str(row["branch_outcome"]) for row in ordered})
                ),
            }
        )
    return summaries


def geometry_clamp_section(
    geometry_summaries: list[dict],
    geometry_rows: list[dict],
) -> dict[str, object]:
    return {
        "metadata": {
            "sigma_values": [0.0, COEXISTENCE_SIGMA],
            "sigma_0_seed_paths": ["reference"],
            "sigma_0p2_seed_paths": ["low_W_high_P", "high_W_low_P"],
            "branch_semantics": (
                "declared_seed_branch identifies initialization/path history; "
                "branch_outcome identifies the returned recurring response."
            ),
            "path_initialization": (
                "Each warm-started clamp path begins at the grid endpoint "
                "nearest the mean G of its declared base branch."
            ),
            "geometry_clamp_unit": "dimensionless normalized morphology index",
            "numerical_settings": {
                "phase_samples_per_24h_cycle": int(PHASE_T.size),
                "solver": "RK45",
                "rtol": 1e-7,
                "atol": 1e-9,
                "max_step_h": 0.25,
                "max_cycles": 160,
            },
            "configurations": sorted(
                {str(row["configuration"]) for row in geometry_rows}
            ),
        },
        "summaries": geometry_summaries,
    }


def refresh_geometry_clamp_artifacts() -> dict[str, object]:
    """Regenerate the dual-sigma clamp outputs and refresh the bundle section."""
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    rows = clamped_geometry_analysis()
    summaries = summarize_geometry_clamp_groups(rows)
    section = geometry_clamp_section(summaries, rows)
    write_csv(ARTIFACT_DIR / "geometry_clamp.csv", rows)
    write_csv(ARTIFACT_DIR / "geometry_clamp_summary.csv", summaries)
    bundle_path = ARTIFACT_DIR / "dynamics_remediation.json"
    if bundle_path.exists():
        payload = json.loads(bundle_path.read_text(encoding="utf-8"))
        payload["geometry_clamp"] = section
        write_json(bundle_path, payload)
    return section


def _read_multistart_rows(path: Path) -> list[dict]:
    numeric_fields = {
        "override_mean",
        "delta_p_mean",
        "geometry_mean",
        "pump_saturation_high_fraction",
        "phase0_V_mV",
        "phase0_delta_pH_pH_units",
        "phase0_G_dimensionless",
        "phase0_rho_dimensionless",
        "phase0_W_dimensionless",
    }
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        row["periodic"] = str(row.get("periodic", "")).lower() == "true"
        for field in numeric_fields:
            if row.get(field, "") != "":
                row[field] = float(row[field])
    return rows


def refresh_multistart_summary_artifacts() -> dict[str, object]:
    """Refresh summary formatting/metadata from existing full row artifacts."""
    loop_rows = _read_multistart_rows(
        ARTIFACT_DIR / "loop_decomposition_multistart.csv"
    )
    actuator_rows = _read_multistart_rows(
        ARTIFACT_DIR / "actuator_sensitivity_multistart.csv"
    )
    loop_specifications = loop_intervention_specifications()
    loop_summaries: list[dict] = []
    for intervention, specification in loop_specifications.items():
        group = [
            row for row in loop_rows if row["intervention"] == intervention
        ]
        loop_summaries.append(
            {
                "intervention": intervention,
                "intervention_definition": specification["definition"],
                "parameters_set_to_zero": ";".join(
                    specification["zero_parameters"]
                ),
                **summarize_multistart_group(group),
            }
        )
    actuator_specifications = actuator_sensitivity_specifications()
    actuator_summaries: list[dict] = []
    for configuration, specification in actuator_specifications.items():
        group = [
            row
            for row in actuator_rows
            if row["configuration"] == configuration
        ]
        actuator_summaries.append(
            {
                "configuration": configuration,
                **specification,
                **summarize_multistart_group(group),
            }
        )
    write_csv(ARTIFACT_DIR / "loop_decomposition_summary.csv", loop_summaries)
    write_csv(ARTIFACT_DIR / "actuator_sensitivity_summary.csv", actuator_summaries)

    bundle_path = ARTIFACT_DIR / "dynamics_remediation.json"
    payload = json.loads(bundle_path.read_text(encoding="utf-8"))
    payload["loop_decomposition"]["summaries"] = loop_summaries
    payload["actuator_sensitivity"]["summaries"] = actuator_summaries
    payload["loop_decomposition"]["metadata"]["numerical_settings"] = {
        "phase_samples_per_24h_cycle": int(DYNAMICS_PHASE_T.size),
        "solver": "RK45",
        "rtol": 1e-6,
        "atol": 1e-8,
        "max_step_h": 0.5,
        "max_cycles": 160,
    }
    payload["actuator_sensitivity"]["metadata"]["numerical_settings"] = {
        "phase_samples_per_24h_cycle": int(DYNAMICS_PHASE_T.size),
        "solver": "RK45",
        "rtol": 1e-6,
        "atol": 1e-8,
        "max_step_h": 0.5,
        "max_cycles": 160,
    }
    write_json(bundle_path, payload)
    return {
        "loop_decomposition": loop_summaries,
        "actuator_sensitivity": actuator_summaries,
    }


def dynamics_remediation_bundle(
    *,
    loop_lhs_seeds: int = 8,
    actuator_lhs_seeds: int = 4,
) -> dict[str, object]:
    """Run and persist the nonlinear-dynamics reviewer remediations."""
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    geometry_rows = clamped_geometry_analysis()
    geometry_summaries = summarize_geometry_clamp_groups(geometry_rows)
    loop_rows, loop_summaries, loop_metadata = loop_decomposition_analysis(
        n_latin_hypercube=loop_lhs_seeds
    )
    actuator_rows, actuator_summaries, actuator_metadata = (
        actuator_sensitivity_analysis(
            n_latin_hypercube=actuator_lhs_seeds
        )
    )

    write_csv(ARTIFACT_DIR / "geometry_clamp.csv", geometry_rows)
    write_csv(ARTIFACT_DIR / "geometry_clamp_summary.csv", geometry_summaries)
    write_csv(ARTIFACT_DIR / "loop_decomposition_multistart.csv", loop_rows)
    write_csv(ARTIFACT_DIR / "loop_decomposition_summary.csv", loop_summaries)
    write_csv(ARTIFACT_DIR / "actuator_sensitivity_multistart.csv", actuator_rows)
    write_csv(ARTIFACT_DIR / "actuator_sensitivity_summary.csv", actuator_summaries)

    payload = {
        "analysis_revision": "nonlinear-dynamics-remediation-v1",
        "geometry_clamp": geometry_clamp_section(
            geometry_summaries, geometry_rows
        ),
        "loop_decomposition": {
            "metadata": loop_metadata,
            "summaries": loop_summaries,
        },
        "actuator_sensitivity": {
            "metadata": actuator_metadata,
            "summaries": actuator_summaries,
        },
        "artifact_files": {
            "geometry_rows": "artifacts/geometry_clamp.csv",
            "geometry_summary": "artifacts/geometry_clamp_summary.csv",
            "loop_rows": "artifacts/loop_decomposition_multistart.csv",
            "loop_summary": "artifacts/loop_decomposition_summary.csv",
            "actuator_rows": "artifacts/actuator_sensitivity_multistart.csv",
            "actuator_summary": "artifacts/actuator_sensitivity_summary.csv",
        },
        "interpretation_guard": (
            "These finite multistart and representation-sensitivity tests "
            "support scoped statements about tested responses. They do not "
            "prove global pathway necessity, exhaust all attractors, or replace "
            "continuation in the modified parameterizations."
        ),
    }
    write_json(ARTIFACT_DIR / "dynamics_remediation.json", payload)
    return payload


def recovery_analysis(reference: CircuitSimulationResult) -> tuple[list[dict], list[dict]]:
    high_model = MitochondrialCircuitModel(sigma=RECOVERY_START_SIGMA)
    high = phase_closed(high_model, y0=high_model.get_initial_conditions("high_override"))
    seed = high.final_state
    cycle_rows: list[dict] = []
    trace_rows: list[dict] = []
    for cycle in range(1, RECOVERY_CYCLES + 1):
        model = MitochondrialCircuitModel(sigma=RECOVERY_FINAL_SIGMA)
        result = simulate(
            model,
            (0.0, PERIOD_H),
            y0=seed,
            t_eval=PHASE_T,
            method="RK45",
            rtol=1e-7,
            atol=1e-9,
            max_step=0.25,
        )
        seed = result.final_state
        endpoint_scaled = np.abs(result.final_state - result.y[:, 0]) / STATE_SCALES
        reference_scaled = np.abs(result.y - reference.y) / STATE_SCALES[:, None]
        cycle_rows.append(
            {
                "cycle": cycle,
                **result.cycle_summary(),
                "within_cycle_scaled_closure_max": float(np.max(endpoint_scaled)),
                "reference_waveform_scaled_max": float(np.max(reference_scaled)),
                "reference_waveform_scaled_rms": float(np.sqrt(np.mean(reference_scaled**2))),
            }
        )
        for row in phase_rows(f"recovery_cycle_{cycle}", result):
            row["cycle"] = cycle
            row["time_h"] = float(row["time_h"]) + (cycle - 1) * PERIOD_H
            trace_rows.append(row)
    return cycle_rows, trace_rows


def solver_convergence() -> list[dict]:
    settings = (
        ("RK45_base", "RK45", 1e-7, 1e-9, 0.25),
        ("RK45_tight", "RK45", 2e-9, 2e-11, 0.10),
        ("DOP853_tight", "DOP853", 2e-9, 2e-11, 0.10),
        ("Radau_tight", "Radau", 2e-9, 2e-11, 0.10),
    )
    cases = ((0.0, "reference"), (COEXISTENCE_SIGMA, "high_override"))
    rows: list[dict] = []
    for sigma, regime in cases:
        reference_result: CircuitSimulationResult | None = None
        for label, method, rtol, atol, max_step in settings:
            model = MitochondrialCircuitModel(sigma=sigma)
            result = phase_closed(
                model,
                y0=model.get_initial_conditions(regime),
                method=method,
                rtol=rtol,
                atol=atol,
                max_step=max_step,
            )
            if reference_result is None:
                reference_result = result
            state_difference = np.max(
                np.abs(result.y - reference_result.y) / STATE_SCALES[:, None]
            )
            rows.append(
                {
                    "case_sigma": sigma,
                    "initial_regime": regime,
                    "setting": label,
                    "rtol": rtol,
                    "atol": atol,
                    "max_step_h": max_step,
                    "scaled_waveform_difference_from_RK45_base": float(state_difference),
                    **summarize(result),
                }
            )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stress-step", type=float, default=DEFAULT_STRESS_STEP)
    parser.add_argument(
        "--only-dynamics-remediation",
        action="store_true",
        help=(
            "Run only the sigma-matched geometry clamp, multistart loop "
            "decomposition, and actuator sensitivity artifacts."
        ),
    )
    parser.add_argument(
        "--only-geometry-clamp",
        action="store_true",
        help="Regenerate only the dual-sigma geometry-clamp artifacts.",
    )
    parser.add_argument("--loop-lhs-seeds", type=int, default=8)
    parser.add_argument("--actuator-lhs-seeds", type=int, default=4)
    args = parser.parse_args()
    if not 0.005 <= args.stress_step <= 0.10:
        raise ValueError("--stress-step must lie between 0.005 and 0.10")
    if args.loop_lhs_seeds < 0 or args.actuator_lhs_seeds < 0:
        raise ValueError("Latin-hypercube seed counts must be non-negative")
    if args.only_dynamics_remediation and args.only_geometry_clamp:
        raise ValueError("Choose at most one --only-* mode")

    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    if args.only_geometry_clamp:
        section = refresh_geometry_clamp_artifacts()
        print(json.dumps(json_safe(section), indent=2, ensure_ascii=False))
        return
    if args.only_dynamics_remediation:
        payload = dynamics_remediation_bundle(
            loop_lhs_seeds=args.loop_lhs_seeds,
            actuator_lhs_seeds=args.actuator_lhs_seeds,
        )
        print(json.dumps(json_safe(payload), indent=2, ensure_ascii=False))
        return

    stress_values = np.round(
        np.arange(0.0, STRESS_MAX + args.stress_step / 2.0, args.stress_step), 8
    )

    reference_model = MitochondrialCircuitModel(sigma=0.0)
    reference = phase_closed(
        reference_model, y0=reference_model.get_initial_conditions("reference")
    )

    ascending = history_sweep(stress_values)
    descending = history_sweep(stress_values[::-1], initial_state=ascending[-1].final_state)
    ascending_rows = [
        {"direction": "ascending", **summarize(result)} for result in ascending
    ]
    descending_path_rows = [
        {"direction": "descending", **summarize(result)} for result in descending
    ]
    descending_rows = sorted(descending_path_rows, key=lambda row: float(row["sigma"]))

    coexistence: dict[str, CircuitSimulationResult] = {}
    for label, regime in (("low_branch", "low_override"), ("high_branch", "high_override")):
        model = MitochondrialCircuitModel(sigma=COEXISTENCE_SIGMA)
        coexistence[label] = phase_closed(model, y0=model.get_initial_conditions(regime))

    ablation_rows, ablation_results = controller_ablations()
    selector_rows = selector_ablation()
    dynamics_payload = dynamics_remediation_bundle(
        loop_lhs_seeds=args.loop_lhs_seeds,
        actuator_lhs_seeds=args.actuator_lhs_seeds,
    )
    recovery_rows, recovery_trace_rows = recovery_analysis(reference)
    solver_rows = solver_convergence()

    ascending_w = np.asarray([row["override_mean"] for row in ascending_rows], dtype=float)
    descending_w = np.asarray([row["override_mean"] for row in descending_rows], dtype=float)
    hysteresis_area = float(np.trapezoid(np.abs(descending_w - ascending_w), stress_values))
    ascending_bracket = transition_bracket(ascending_rows, to_high=True)
    descending_bracket = transition_bracket(descending_path_rows, to_high=False)

    low_w_entry = next(
        (int(row["cycle"]) for row in recovery_rows if float(row["override_mean"]) < 0.5),
        None,
    )
    close_reference_entry = next(
        (
            int(row["cycle"])
            for row in recovery_rows
            if float(row["reference_waveform_scaled_max"]) < 0.05
        ),
        None,
    )

    results = {
        "model_revision": "biophysical-proton-flux-control-v1.0.0",
        "analysis_settings": {
            "stress_values": stress_values.tolist(),
            "stress_step": float(args.stress_step),
            "coexistence_sigma": COEXISTENCE_SIGMA,
            "ablation_sigma": ABLATION_SIGMA,
            "recovery_start_sigma": RECOVERY_START_SIGMA,
            "recovery_final_sigma": RECOVERY_FINAL_SIGMA,
            "recovery_cycles": RECOVERY_CYCLES,
            "phase_samples": int(PHASE_T.size),
            "closure_min_cycles": 4,
            "closure_max_cycles": 160,
            "base_solver": "RK45",
            "base_rtol": 1e-7,
            "base_atol": 1e-9,
            "base_max_step_h": 0.25,
            "state_scales": STATE_SCALES.tolist(),
            "canonical_state_names": list(MitochondrialCircuitModel.CANONICAL_STATE_NAMES),
            "legacy_state_names": list(MitochondrialCircuitModel.STATE_NAMES),
            "disturbance_input_coordinates": list(
                DisturbanceInputs().to_dict()
            ),
            "composite_input_diagonal_at_sigma_0p2": (
                DisturbanceInputs.from_composite(COEXISTENCE_SIGMA).to_dict()
            ),
        },
        "definition_checks": {
            "gamma_pH_mV_per_pH": CircuitParameters().gamma_pH_mV,
            "delta_p_magnitude": "V + gamma_T * delta_pH",
            "delta_p_signed": "-(V + gamma_T * delta_pH)",
            "pmf_to_voltage_ratio": "unregularized h0 = delta_p_signed / DeltaPsi = P/V; reported h = P/(V + epsilon_V); descriptive PMF-to-voltage magnitude ratio only",
            "bounded_chemical_fraction": "chi_H = H / (delta_p + epsilon_V); epsilon_V is epsilon_mV in code",
            "controller_tracking_ratio": "eta_P = delta_p_hat / (delta_p_setpoint + epsilon_V); epsilon_V is epsilon_mV in code",
            "electrical_state_alias": "V is canonical; delta_psi is the backward-compatible export alias for the same positive magnitude",
        },
        "low_stress_reference": summarize(reference),
        "operational_path_following": {
            "ascending_transition_bracket": ascending_bracket,
            "descending_transition_bracket": descending_bracket,
            "grid_dependent_override_loop_area": hysteresis_area,
        },
        "coexistence": {
            label: summarize(result) for label, result in coexistence.items()
        },
        "controller_ablations": ablation_rows,
        "selector_self_feedback_ablation": selector_rows,
        "geometry_clamp_design": {
            "interpretation": (
                "Analysis-only clamping separates uncertain physical geometry maps "
                "from the outer geometry-error correction; both sigma=0 and "
                "sigma=0.2 are reported, with branch-seed paths declared at "
                "the coexistence input."
            ),
            **dynamics_payload["geometry_clamp"]["metadata"],
        },
        "nonlinear_dynamics_remediation": dynamics_payload,
        "recovery": {
            "low_override_entry_cycle": low_w_entry,
            "reference_scaled_max_below_0.05_cycle": close_reference_entry,
            "cycles": recovery_rows,
        },
        "solver_convergence": solver_rows,
        "claims_guard": {
            "parameters_fitted_to_data": False,
            "h_is_power_or_capacity": False,
            "metabolic_readouts_are_conserved_fluxes": False,
            "sigma_is_a_universal_biological_stress_scale": False,
            "W_has_an_identified_molecular_identity": False,
        },
    }
    write_json(ARTIFACT_DIR / "validated_results.json", results)

    write_csv(ARTIFACT_DIR / "healthy_cycle_source_data.csv", phase_rows("reference", reference))
    branch_rows: list[dict] = []
    for label, result in coexistence.items():
        branch_rows.extend(phase_rows(label, result))
    write_csv(ARTIFACT_DIR / "branch_cycle_source_data.csv", branch_rows)
    write_csv(ARTIFACT_DIR / "stress_sweep.csv", ascending_rows + descending_rows)
    write_csv(ARTIFACT_DIR / "controller_ablation.csv", ablation_rows)
    write_csv(ARTIFACT_DIR / "selector_ablation.csv", selector_rows)
    write_csv(ARTIFACT_DIR / "recovery_trajectories.csv", recovery_rows)
    write_csv(ARTIFACT_DIR / "recovery_source_data.csv", recovery_trace_rows)
    write_csv(ARTIFACT_DIR / "solver_convergence.csv", solver_rows)
    for label, result in ablation_results.items():
        write_csv(
            ARTIFACT_DIR / f"ablation_{label}_cycle.csv",
            phase_rows(label, result),
        )

    print(json.dumps(json_safe(results), indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
