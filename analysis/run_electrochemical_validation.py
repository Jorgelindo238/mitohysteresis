"""Validate the seven-parameter electrochemical hysteresis model."""

from __future__ import annotations

import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy.stats import qmc


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.run_electrochemical_perturbation_scenarios import (  # noqa: E402
    detect_periodic_orbit,
)
from src.electrochemical_hysteresis import (  # noqa: E402
    ElectrochemicalParameters,
    PHASE_NAMES,
    cycle_slice,
    simulate_cycle,
)


ARTIFACTS = ROOT / "artifacts"
REFERENCE_SAMPLES_PER_CYCLE = 1200
IDENTIFIABILITY_SAMPLES_PER_CYCLE = 240
ROBUSTNESS_CYCLES = 20
ROBUSTNESS_OUTPUT_SAMPLES_PER_CYCLE = 200
ROBUSTNESS_MAX_INTERNAL_STEP = 1.0 / 16.0
ROBUSTNESS_CLOSURE_DELTA_P_MV_TOL = 0.5
ROBUSTNESS_CLOSURE_DELTA_PSI_MV_TOL = 0.5
ROBUSTNESS_CLOSURE_DELTA_PH_TOL = 0.01
REGIME_MAP_OUTPUT_SAMPLES_PER_CYCLE = 100
CYCLES = 16


def _last_cycle(
    result: dict[str, np.ndarray],
    *,
    include_endpoint: bool = False,
) -> slice:
    """Return one complete, phase-aligned cycle without a sample offset."""

    return cycle_slice(result, -1, include_endpoint=include_endpoint)


def _summary(result: dict[str, np.ndarray]) -> dict[str, float]:
    tail = _last_cycle(result)
    start_time = float(result["time"][tail.start])
    end_time = start_time + 1.0
    event_mask = (
        (result["event_time"] >= start_time - 1e-12)
        & (result["event_time"] < end_time - 1e-12)
        & (result["event_direction"] != "initial_projection")
    )
    return {
        "mean_delta_psi_mV": float(1000 * np.mean(result["delta_psi"][tail])),
        "min_delta_psi_mV": float(1000 * np.min(result["delta_psi"][tail])),
        "max_delta_psi_mV": float(1000 * np.max(result["delta_psi"][tail])),
        "mean_delta_pH": float(np.mean(result["delta_pH"][tail])),
        "min_delta_pH": float(np.min(result["delta_pH"][tail])),
        "max_delta_pH": float(np.max(result["delta_pH"][tail])),
        "mean_delta_p_mV": float(1000 * np.mean(result["delta_p"][tail])),
        "min_delta_p_mV": float(1000 * np.min(result["delta_p"][tail])),
        "max_delta_p_mV": float(1000 * np.max(result["delta_p"][tail])),
        "pump_duty": float(np.mean(result["relay"][tail])),
        "mean_pump_flux_equivalent": float(
            np.mean(result["pump_flux_equivalent"][tail])
        ),
        "switches_per_cycle": int(np.count_nonzero(event_mask)),
    }


def _phase_summary(result: dict[str, np.ndarray]) -> list[dict[str, float | str]]:
    tail = _last_cycle(result)
    rows: list[dict[str, float | str]] = []
    phase_tail = result["phase"][tail]
    for index, name in enumerate(PHASE_NAMES):
        mask = phase_tail == index
        rows.append(
            {
                "phase": name,
                "mean_delta_psi_mV": float(
                    1000 * np.mean(result["delta_psi"][tail][mask])
                ),
                "mean_delta_pH": float(np.mean(result["delta_pH"][tail][mask])),
                "mean_delta_p_mV": float(
                    1000 * np.mean(result["delta_p"][tail][mask])
                ),
                "pump_duty": float(np.mean(result["relay"][tail][mask])),
            }
        )
    return rows


def _cycle_convergence(result: dict[str, np.ndarray]) -> dict[str, object]:
    """Quantify phase-aligned recurrence of the last two sampled cycles.

    Formal event-localized stability and time-step convergence are delegated to
    ``electrochemical_hybrid_numerics_validation.json``.
    """

    latest = cycle_slice(result, -1, include_endpoint=True)
    previous = cycle_slice(result, -2, include_endpoint=True)
    psi_scale = max(np.ptp(result["delta_psi"][latest]), 1e-9)
    ph_scale = max(np.ptp(result["delta_pH"][latest]), 1e-9)
    psi_nrmse = float(
        np.sqrt(np.mean((result["delta_psi"][latest] - result["delta_psi"][previous]) ** 2))
        / psi_scale
    )
    ph_nrmse = float(
        np.sqrt(np.mean((result["delta_pH"][latest] - result["delta_pH"][previous]) ** 2))
        / ph_scale
    )
    return {
        "delta_psi_cycle_nrmse": psi_nrmse,
        "delta_pH_cycle_nrmse": ph_nrmse,
        "periodic_tolerance": 0.02,
        "periodic": bool(max(psi_nrmse, ph_nrmse) < 0.02),
        "comparison": "phase-aligned complete cycles including both endpoints",
        "stability_inference": "none; recurrence diagnostic only",
        "authoritative_hybrid_numerics_artifact": (
            "artifacts/electrochemical_hybrid_numerics_validation.json"
        ),
    }


def _hybrid_stability_reference() -> dict[str, object]:
    """Load the authoritative event-localized hybrid stability result."""

    artifact_path = ARTIFACTS / "electrochemical_hybrid_numerics_validation.json"
    if not artifact_path.exists():
        raise FileNotFoundError(
            "Run analysis/run_hybrid_numerics_validation.py before the broad "
            "electrochemical validation."
        )
    report = json.loads(artifact_path.read_text(encoding="utf-8"))
    return {
        "source_artifact": str(artifact_path.relative_to(ROOT)).replace("\\", "/"),
        "analysis": report["analysis"],
        "periodic_point": report["periodic_point"],
        "event_itinerary": report["event_itinerary"],
        "timestep_convergence": report["timestep_convergence"],
        "output_sampling_convergence": report["output_sampling_convergence"],
        "saltation_monodromy": report["saltation_monodromy"],
        "finite_difference_poincare": report["finite_difference_poincare"],
        "cross_method_agreement": report["cross_method_agreement"],
        "weighted_flux_conservation": report["weighted_flux_conservation"],
        "claim_boundary": report["claim_boundary"],
    }


def _observable_vector(
    parameters: ElectrochemicalParameters,
    *,
    sample_count: int = 48,
) -> np.ndarray:
    protocols = (
        {},
        {"leak_scale": 1.5},
        {"demand_scale": 1.2},
        {"pump_scale": 0.75},
    )
    observations = []
    for protocol in protocols:
        result = simulate_cycle(
            parameters,
            cycles=12,
            steps_per_cycle=IDENTIFIABILITY_SAMPLES_PER_CYCLE,
            max_internal_step=1.0 / 8.0,
            relative_tolerance=1e-8,
            absolute_tolerance=1e-10,
            **protocol,
        )
        tail = cycle_slice(result, -1, include_endpoint=True)
        indices = np.linspace(
            tail.start,
            tail.stop - 1,
            sample_count,
        )
        indices = np.rint(indices).astype(int)
        observations.append(result["delta_psi"][indices])
        observations.append(
            parameters.z_t_v_per_ph * result["delta_pH"][indices]
        )
    return np.concatenate(observations)


def _local_identifiability(
    parameters: ElectrochemicalParameters,
) -> tuple[dict[str, object], list[dict[str, float | str]]]:
    base_observable = _observable_vector(parameters)
    scale = max(float(np.std(base_observable)), 1e-6)
    columns = []
    rows: list[dict[str, float | str]] = []
    for name in parameters.free_parameter_names:
        value = float(getattr(parameters, name))
        step = max(abs(value) * 0.01, 1e-5)
        low = value - step
        high = value + step
        if name == "cell_cycle_pump_gain":
            low = max(low, 0.0)
        if name == "hysteresis_on_v":
            high = min(high, parameters.hysteresis_off_v - 1e-4)
        if name == "hysteresis_off_v":
            low = max(low, parameters.hysteresis_on_v + 1e-4)
        p_low = replace(parameters, **{name: low})
        p_high = replace(parameters, **{name: high})
        derivative = (
            _observable_vector(p_high) - _observable_vector(p_low)
        ) / (high - low)
        relative = derivative * max(abs(value), 1e-6) / scale
        columns.append(relative)
        rows.append(
            {
                "parameter": name,
                "relative_sensitivity_norm": float(np.linalg.norm(relative)),
            }
        )
    sensitivity = np.column_stack(columns)
    singular = np.linalg.svd(sensitivity, compute_uv=False)
    tolerance = singular[0] * 1e-6
    rank = int(np.sum(singular > tolerance))
    condition = float(singular[0] / max(singular[-1], np.finfo(float).eps))
    rows.sort(key=lambda row: float(row["relative_sensitivity_norm"]), reverse=True)
    return (
        {
            "observable": (
                "sampled DeltaPsi_m and Z_T Delta pH under baseline, "
                "proton-leak, ATP-linked-proton-return, and normalized-"
                "ETC-source-scale protocols"
            ),
            "finite_difference_fraction": 0.01,
            "singular_values": singular.tolist(),
            "numerical_rank": rank,
            "parameter_count": len(parameters.free_parameter_names),
            "condition_number": condition,
            "interpretation": (
                "Full numerical rank applies only to this scaled local "
                "finite-difference calculation at the nominal parameter vector. "
                "It establishes neither structural nor practical identifiability; "
                "the condition number quantifies local anisotropy."
            ),
        },
        rows,
    )


def sample_latin_hypercube_parameters(
    parameters: ElectrochemicalParameters,
    *,
    draws: int = 128,
    seed: int = 20260727,
) -> tuple[np.ndarray, list[ElectrochemicalParameters]]:
    """Generate a seeded 7D Latin-hypercube parameter ensemble."""

    sampler = qmc.LatinHypercube(d=7, seed=seed)
    unit_samples = sampler.random(n=draws)
    lower_bounds = np.array([0.8, 0.8, 0.8, 0.8, 0.8, 0.8, -0.005], dtype=float)
    upper_bounds = np.array([1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 0.005], dtype=float)
    scaled = qmc.scale(unit_samples, lower_bounds, upper_bounds)

    centre = 0.5 * (parameters.hysteresis_on_v + parameters.hysteresis_off_v)
    base_width = parameters.hysteresis_off_v - parameters.hysteresis_on_v
    candidates: list[ElectrochemicalParameters] = []
    for row in scaled:
        width = base_width * float(row[5])
        shift = float(row[6])
        candidates.append(
            replace(
                parameters,
                electrical_storage_time=parameters.electrical_storage_time
                * float(row[0]),
                chemical_storage_time=parameters.chemical_storage_time
                * float(row[1]),
                proton_leak_conductance=parameters.proton_leak_conductance
                * float(row[2]),
                atp_load_conductance=parameters.atp_load_conductance
                * float(row[3]),
                cell_cycle_pump_gain=parameters.cell_cycle_pump_gain
                * float(row[4]),
                hysteresis_on_v=centre + shift - width / 2.0,
                hysteresis_off_v=centre + shift + width / 2.0,
            )
        )
    return unit_samples, candidates


def _evaluate_robustness_draw(
    task: tuple[int, ElectrochemicalParameters, int],
) -> tuple[dict[str, object], bool, bool, int | None]:
    sample, candidate, cycles = task
    result = simulate_cycle(
        candidate,
        cycles=cycles,
        steps_per_cycle=ROBUSTNESS_OUTPUT_SAMPLES_PER_CYCLE,
        max_internal_step=ROBUSTNESS_MAX_INTERNAL_STEP,
    )
    summary = _summary(result)
    valid = (
        80 <= summary["min_delta_psi_mV"] <= summary["max_delta_psi_mV"] <= 200
        and 0.1 <= summary["min_delta_pH"] <= summary["max_delta_pH"] <= 1.2
        and 120 <= summary["min_delta_p_mV"] <= summary["max_delta_p_mV"] <= 230
        and 0 <= summary["switches_per_cycle"] <= 6
    )

    orbit = detect_periodic_orbit(
        result,
        candidate_periods=(1, 2, 3, 4),
        closure_delta_p_mv_tol=ROBUSTNESS_CLOSURE_DELTA_P_MV_TOL,
        closure_delta_psi_mv_tol=ROBUSTNESS_CLOSURE_DELTA_PSI_MV_TOL,
        closure_delta_ph_tol=ROBUSTNESS_CLOSURE_DELTA_PH_TOL,
    )
    end_idx = len(result["time"]) - 1
    one_cycle_start_idx = end_idx - ROBUSTNESS_OUTPUT_SAMPLES_PER_CYCLE
    closure_1cyc_delta_p_mv = 1000.0 * float(
        abs(result["delta_p"][end_idx] - result["delta_p"][one_cycle_start_idx])
    )
    final_switches = int(summary["switches_per_cycle"])
    even_switches = final_switches % 2 == 0

    detected_period = orbit["detected_period_cycles"]
    period1_closed = detected_period == 1
    period1_two_switch = bool(period1_closed and final_switches == 2)
    if period1_two_switch:
        regime = "period1_two_switch"
    elif period1_closed and final_switches == 0:
        regime = "unswitched"
    elif period1_closed and final_switches > 2:
        regime = "period1_multi_switch"
    else:
        regime = "subharmonic_or_unlocked"

    row: dict[str, object] = {
        "sample": sample,
        "accepted": bool(valid),
        "numerically_bounded": bool(valid),
        "detected_period_cycles": detected_period,
        "period1_closed": bool(period1_closed),
        "period1_two_switch": bool(period1_two_switch),
        "final_cycle_even_switches": bool(even_switches),
        "closure_delta_p_mV": closure_1cyc_delta_p_mv,
        "orbit_closure_delta_p_mV": float(orbit["closure_delta_p_mV"]),
        "dynamical_regime": regime,
        **summary,
    }
    return row, bool(valid), bool(even_switches), (
        int(detected_period) if detected_period is not None else None
    )


def _robustness(
    parameters: ElectrochemicalParameters,
    *,
    draws: int = 128,
    seed: int = 20260727,
    cycles: int = ROBUSTNESS_CYCLES,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    _, candidates = sample_latin_hypercube_parameters(
        parameters, draws=draws, seed=seed
    )
    tasks = [
        (sample, candidate, cycles) for sample, candidate in enumerate(candidates)
    ]
    worker_count = max(1, min(6, os.cpu_count() or 1))
    if worker_count > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=worker_count) as pool:
            evaluated = list(pool.map(_evaluate_robustness_draw, tasks))
    else:
        evaluated = [_evaluate_robustness_draw(task) for task in tasks]

    accepted = 0
    odd_final_cycle_switch_draws = 0
    higher_period_closed_draws = 0
    unlocked_draws = 0
    regime_counts: dict[str, int] = {
        "period1_two_switch": 0,
        "period1_multi_switch": 0,
        "unswitched": 0,
        "subharmonic_or_unlocked": 0,
    }
    rows: list[dict[str, object]] = []
    for row, valid, even_switches, detected_period in evaluated:
        accepted += int(valid)
        if not even_switches:
            odd_final_cycle_switch_draws += 1
        regime = str(row["dynamical_regime"])
        regime_counts[regime] += 1
        if regime == "subharmonic_or_unlocked":
            if detected_period is not None:
                higher_period_closed_draws += 1
            else:
                unlocked_draws += 1
        rows.append(row)

    total = len(rows)
    return (
        {
            "seed": seed,
            "draws": total,
            "sampling_method": "scipy.stats.qmc.LatinHypercube",
            "integration_cycles": cycles,
            "accepted": accepted,
            "accepted_fraction": accepted / total,
            "period1_two_switch_draws": regime_counts["period1_two_switch"],
            "period1_two_switch_fraction": regime_counts["period1_two_switch"] / total,
            "period1_multi_switch_draws": regime_counts["period1_multi_switch"],
            "period1_multi_switch_fraction": regime_counts["period1_multi_switch"]
            / total,
            "unswitched_draws": regime_counts["unswitched"],
            "unswitched_fraction": regime_counts["unswitched"] / total,
            "subharmonic_or_unlocked_draws": regime_counts["subharmonic_or_unlocked"],
            "subharmonic_or_unlocked_fraction": regime_counts[
                "subharmonic_or_unlocked"
            ]
            / total,
            "higher_period_closed_draws": higher_period_closed_draws,
            "unlocked_draws": unlocked_draws,
            "odd_final_cycle_switch_draws": odd_final_cycle_switch_draws,
            "regime_counts": regime_counts,
            "closure_tolerances": {
                "delta_p_mV": ROBUSTNESS_CLOSURE_DELTA_P_MV_TOL,
                "delta_psi_mV": ROBUSTNESS_CLOSURE_DELTA_PSI_MV_TOL,
                "delta_pH": ROBUSTNESS_CLOSURE_DELTA_PH_TOL,
            },
            "sampling": (
                "seeded 7D Latin-hypercube design (scipy.stats.qmc.LatinHypercube): "
                "±20% variation of the five kinetic parameters, ±20% threshold-width "
                "variation, and ±5 mV common threshold shift"
            ),
            "acceptance_window": {
                "delta_psi_mV": [80, 200],
                "delta_pH": [0.1, 1.2],
                "delta_p_mV": [120, 230],
                "maximum_switches_per_cycle": 6,
            },
            "interpretation": (
                "Numerical boundedness and period-1 two-switch closure screen under "
                "a prescribed Latin-hypercube distribution; distinguishes trajectory "
                "boundedness from genuine 1:1 two-switch periodic locking and is not "
                "evidence of biological robustness or a population probability."
            ),
        },
        rows,
    )


def _evaluate_regime_point(
    task: tuple[ElectrochemicalParameters, float, float],
) -> dict[str, object]:
    parameters, leak_scale, pump_scale = task
    result = simulate_cycle(
        parameters,
        cycles=9,
        steps_per_cycle=REGIME_MAP_OUTPUT_SAMPLES_PER_CYCLE,
        max_internal_step=1.0 / 8.0,
        relative_tolerance=1e-7,
        absolute_tolerance=1e-9,
        pump_scale=pump_scale,
        leak_scale=leak_scale,
    )
    summary = _summary(result)
    switches = int(summary["switches_per_cycle"])
    duty = float(summary["pump_duty"])
    if switches == 2:
        regime = "two_switch_cycle"
    elif switches == 0 and duty >= 0.95:
        regime = "continuously_engaged"
    elif switches == 0 and duty <= 0.05:
        regime = "continuously_disengaged"
    else:
        regime = "other_switching"
    return {
        "pump_scale": pump_scale,
        "leak_scale": leak_scale,
        "regime": regime,
        **summary,
    }


def _switching_regime_map(
    parameters: ElectrochemicalParameters,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Classify final-cycle relay events on an ETC-source/proton-leak grid."""

    pump_scales = np.linspace(0.25, 1.20, 25)
    leak_scales = np.linspace(0.50, 2.50, 25)
    tasks = [
        (parameters, float(leak_scale), float(pump_scale))
        for leak_scale in leak_scales
        for pump_scale in pump_scales
    ]
    worker_count = max(1, min(6, os.cpu_count() or 1))
    if worker_count > 1:
        with ProcessPoolExecutor(max_workers=worker_count) as pool:
            rows = list(pool.map(_evaluate_regime_point, tasks))
    else:
        rows = [_evaluate_regime_point(task) for task in tasks]
    counts: dict[str, int] = {}
    for row in rows:
        regime = str(row["regime"])
        counts[regime] = counts.get(regime, 0) + 1
    return (
        {
            "pump_scale_range": [
                float(pump_scales.min()),
                float(pump_scales.max()),
            ],
            "leak_scale_range": [
                float(leak_scales.min()),
                float(leak_scales.max()),
            ],
            "grid_shape": [len(leak_scales), len(pump_scales)],
            "regime_counts": counts,
            "interpretation": (
                "This finite-resolution map classifies final-cycle switching "
                "events. It does not assign asymptotic regimes or bifurcation "
                "types because recurrence and local stability were not evaluated "
                "at every grid point."
            ),
        },
        rows,
    )


def _write_trace(result: dict[str, np.ndarray]) -> None:
    path = ARTIFACTS / "electrochemical_cycle_trace.csv"
    tail = cycle_slice(result, -1, include_endpoint=True)
    fields = (
        "time",
        "phase",
        "etc_source_gain",
        "atp_return_load",
        "relay",
        "delta_psi",
        "delta_pH",
        "delta_p",
        "pump_flux_equivalent",
        "atp_return_flux_equivalent",
        "leak_flux_equivalent",
    )
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for index in range(tail.start, tail.stop):
            writer.writerow({field: result[field][index] for field in fields})


def _load_or_run_robustness(
    parameters: ElectrochemicalParameters,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Reuse the matching LHS boundedness screen artifact if up-to-date, else compute."""

    json_path = ARTIFACTS / "electrochemical_boundedness_screen.json"
    csv_path = ARTIFACTS / "electrochemical_boundedness_screen.csv"
    if json_path.exists() and csv_path.exists():
        cached = json.loads(json_path.read_text(encoding="utf-8"))
        screen = cached.get("screen", {})
        if (
            cached.get("model_parameters") == asdict(parameters)
            and screen.get("sampling_method") == "scipy.stats.qmc.LatinHypercube"
            and screen.get("draws") == 128
            and screen.get("integration_cycles") == ROBUSTNESS_CYCLES
        ):
            with csv_path.open("r", newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            if len(rows) == 128:
                return screen, rows
    return _robustness(parameters)


def main() -> None:
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    parameters = ElectrochemicalParameters()
    parameters.validate()
    baseline = simulate_cycle(
        parameters,
        cycles=CYCLES,
        steps_per_cycle=REFERENCE_SAMPLES_PER_CYCLE,
        max_internal_step=ROBUSTNESS_MAX_INTERNAL_STEP,
    )

    scenarios = {
        "baseline": {},
        "moderate_proton_leak": {"leak_scale": 1.8},
        "moderate_etc_source_reduction": {"pump_scale": 0.60},
        "severe_etc_source_reduction": {"pump_scale": 0.30},
        "increased_atp_linked_proton_return": {"demand_scale": 1.30},
    }
    scenario_summary = {
        name: _summary(
            simulate_cycle(
                parameters,
                cycles=CYCLES,
                steps_per_cycle=REFERENCE_SAMPLES_PER_CYCLE,
                max_internal_step=ROBUSTNESS_MAX_INTERNAL_STEP,
                **protocol,
            )
        )
        for name, protocol in scenarios.items()
    }
    identifiability, sensitivity_rows = _local_identifiability(parameters)
    robustness, robustness_rows = _load_or_run_robustness(parameters)
    regime_map, regime_rows = _switching_regime_map(parameters)
    report = {
        "model": "minimal-electrochemical-hysteresis-v0.3",
        "status": "developmental-not-yet-fitted-to-phase-resolved-data",
        "state_definition": {
            "delta_psi": "abs(psi_matrix - psi_IMS), V",
            "delta_pH": "pH_matrix - pH_IMS, pH units",
            "delta_p": "delta_psi + (2.303RT/F) delta_pH, V",
        },
        "free_parameter_count": len(parameters.free_parameter_names),
        "free_parameter_names": list(parameters.free_parameter_names),
        "fixed_structural_constants": {
            "basal_pump_fraction": parameters.basal_pump_fraction,
            "status": (
                "Fixed at 0.05 in the reference scenario, excluded from the "
                "seven fitted quantities, and scanned from 0 to 0.10 in "
                "artifacts/electrochemical_basal_fraction_sensitivity.csv."
            ),
        },
        "forcing_status": (
            "The nominal phase-linked source and proton-return inputs are a "
            "synthetic prescribed scenario, not an empirically calibrated "
            "cell-cycle program."
        ),
        "parameters": asdict(parameters),
        "numerical_method": {
            "continuous_integrator": "adaptive DOP853",
            "relay_switching": "active-guard root localization",
            "prescribed_phase_changes": "exact segment boundaries",
            "reference_output_samples_per_cycle": REFERENCE_SAMPLES_PER_CYCLE,
            "output_sampling_note": (
                "Output sampling is independent of adaptive internal integration."
            ),
            "authoritative_hybrid_numerics_artifact": (
                "artifacts/electrochemical_hybrid_numerics_validation.json"
            ),
        },
        "baseline": _summary(baseline),
        "phase_summary": _phase_summary(baseline),
        "cycle_convergence": _cycle_convergence(baseline),
        "hybrid_stability": _hybrid_stability_reference(),
        "scenarios": scenario_summary,
        "robustness": robustness,
        "switching_regime_map": regime_map,
        "local_identifiability": identifiability,
        "claim_boundary": (
            "The relay encodes the hypothesized hysteresis. The simulation "
            "tests its consequences; it does not prove that physiological "
            "cell-cycle hysteresis exists."
        ),
        "reference_map": "reviews/electrochemical_model_reference_map.md",
    }
    (ARTIFACTS / "electrochemical_minimal_validation.json").write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )
    with (ARTIFACTS / "electrochemical_phase_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(report["phase_summary"][0]))
        writer.writeheader()
        writer.writerows(report["phase_summary"])
    with (ARTIFACTS / "electrochemical_sensitivity.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(sensitivity_rows[0]))
        writer.writeheader()
        writer.writerows(sensitivity_rows)
    with (ARTIFACTS / "electrochemical_robustness.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(robustness_rows[0]))
        writer.writeheader()
        writer.writerows(robustness_rows)
    with (ARTIFACTS / "electrochemical_switching_regime_map.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(regime_rows[0]))
        writer.writeheader()
        writer.writerows(regime_rows)
    _write_trace(baseline)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
