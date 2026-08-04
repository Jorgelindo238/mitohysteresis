"""Formal dynamical-systems diagnostics for the five-state mitochondrial model.

This module is intentionally standalone: it imports the active model but does
not alter its equations, parameters, analysis artifacts, or manuscript files.
The routines are designed for reviewer-requested analyses of periodically
forced responses:

* one-cycle Poincare maps and finite-difference monodromy/Floquet multipliers;
* adaptive bidirectional stable-branch path following with operational jumps;
* pseudo-arclength shooting continuation through folds and unstable cycles;
* basin-of-attraction maps relative to phase-aligned reference cycles;
* Latin-hypercube conditional-design studies and rank-based global sensitivity;
* local synthetic sensitivity-information diagnostics for an explicit
  experimental observation operator.

The pseudo-arclength routine solves the periodic shooting equations directly
and can therefore follow unstable cycles. It remains a finite-difference
shooting method, not a collocation package: accuracy must be checked against
step size, solver tolerance, clipping surfaces, and (for publication) an
independent continuation implementation.
"""

from __future__ import annotations

import argparse
import copy
import itertools
import json
import sys
import time
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.stats import qmc, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.model_circuit import CircuitParameters, MitochondrialCircuitModel
from src.simulation_circuit import CircuitSimulationResult, simulate_to_periodic_cycle


# Typical magnitudes used only to condition nonlinear solves and distances.
# delta_pH is now the physical, dimensionless pH difference (about 0.36), not
# its roughly 22-mV voltage equivalent.
STATE_SCALES = np.array([180.0, 0.40, 1.0, 0.5, 1.0], dtype=float)


def experimental_observation_operator() -> dict:
    """Return the declared bridge between model variables and experiments.

    The prospective scalar-proxy design intentionally excludes direct observations
    of ``rho`` and ``W``. They are latent model coordinates without unique
    molecular identities. ``P`` is retained as a derived readout, but because
    it is deterministically reconstructed from the same calibrated voltage and
    pH measurements it is not counted as an independent information channel.

    ``G`` is operational only after a morphology score has been locked before
    fitting or hypothesis testing. Whole-network light microscopy alone does
    not identify the cristae, area, volume, and leak maps that the model couples
    to this scalar coordinate.
    """
    return {
        "schema_version": "experimental-observation-operator-v2",
        "synthetic_scalar_proxy_design": ["V", "delta_pH", "G"],
        "primary_realizable_design": ["V", "delta_pH", "G"],
        "primary_realizable_design_schema_status": (
            "deprecated key; G assumes an independently calibrated mapping that "
            "is not supplied by this study"
        ),
        "prospective_primary_endpoint": [
            "V_calibrated",
            "delta_pH_calibrated",
            "full_preregistered_3D_morphology_feature_vector",
        ],
        "direct_observables": {
            "V": {
                "model_coordinate": "V=-DeltaPsi",
                "result_attribute": "delta_psi",
                "units": "mV",
                "experimental_status": "prospectively calibratable physical quantity",
                "experimental_definition": (
                    "Positive magnitude of inner-membrane voltage from a "
                    "potential reporter calibrated in situ and normalized "
                    "independently of mitochondrial mass."
                ),
                "required_controls": [
                    "plasma-membrane-potential control",
                    "non-quench/ratiometric calibration",
                    "mitochondrial-mass normalization",
                    "reporter phototoxicity and bleaching controls",
                ],
                "default_synthetic_noise_sd": 5.0,
            },
            "delta_pH": {
                "model_coordinate": "pH_matrix-pH_reference",
                "result_attribute": "delta_pH",
                "units": "pH unit",
                "experimental_status": "prospectively calibratable physical quantity",
                "experimental_definition": (
                    "Physical matrix-minus-intermembrane-space-side pH difference "
                    "from contemporaneously calibrated reporters; cytosolic pH is "
                    "only an explicitly validated approximation, and culture-medium "
                    "pH is not a substitute."
                ),
                "required_controls": [
                    "matrix and reference-compartment calibration",
                    "dynamic-range and bleaching controls",
                    "declared reference compartment",
                ],
                "default_synthetic_noise_sd": 0.05,
            },
            "G": {
                "model_coordinate": "G",
                "result_attribute": "geometry",
                "units": "normalized morphology score",
                "experimental_status": (
                    "optional prospective scalar proxy; calibration is not supplied"
                ),
                "experimental_definition": (
                    "A preregistered scalar score from 3D network features "
                    "(branch length, junction density, connectivity, object "
                    "number, aspect ratio, and mitochondrial volume), locked "
                    "in an independent calibration set and normalized so the "
                    "reference morphology is near one."
                ),
                "required_controls": [
                    "segmentation reliability",
                    "cell size and mitochondrial mass",
                    "independent cristae validation in a subset",
                    "fixed feature weights before model testing",
                ],
                "default_synthetic_noise_sd": 0.05,
                "scope_limit": (
                    "This score does not directly measure inner-membrane area, "
                    "cristae density, matrix volume, or proton-leak density."
                ),
                "confirmatory_endpoint": (
                    "the preregistered complete 3D morphology feature vector; "
                    "G_obs is optional frozen dimension reduction"
                ),
            },
        },
        "derived_readouts": {
            "P": {
                "formula": "P = V + gamma_T * delta_pH",
                "units": "mV-equivalent",
                "source_observables": ["V", "delta_pH"],
                "independent_information_channel": False,
            },
            "h": {
                "formula": "h = P / V",
                "units": "dimensionless PMF-to-voltage magnitude ratio",
                "source_observables": ["V", "delta_pH"],
                "independent_information_channel": False,
                "interpretation": (
                    "(h - 1)=H/V describes the chemical contribution relative to the "
                    "electrical contribution; h is not a bounded fraction, power, "
                    "respiratory capacity, or controller state"
                ),
            },
        },
        "latent_states": {
            "rho": {
                "status": "latent; no direct observation in the scalar-proxy design",
                "scale_status": (
                    "model-defined normalized scale; not a concentration or probability"
                ),
                "possible_proxies": [
                    "ROS/redox reporter",
                    "lipid-peroxidation reporter",
                    "respiratory reserve",
                    "damage-response reporter",
                ],
                "proxy_rule": (
                    "Each proxy requires its own calibrated observation equation; "
                    "it must not be relabeled as a direct rho measurement."
                ),
                "prospective_observation_model": (
                    "z_rho(t) = H_rho(phase) * rho(t) + epsilon_rho(t); "
                    "estimate loadings and error model on training lineages and "
                    "validate them on held-out lineages"
                ),
                "identification_rule": (
                    "preregister scale and sign anchors and evaluate fit in observed "
                    "proxy space rather than treating numerical rho as measured"
                ),
            },
            "W": {
                "status": "latent selector/controller coordinate",
                "scale_status": (
                    "model-defined normalized scale; not a concentration or probability"
                ),
                "possible_proxies": [
                    "candidate feedback-node activity",
                    "post-state-establishment perturbation response",
                ],
                "proxy_rule": (
                    "A molecular proxy is exploratory until a selective "
                    "intervention and observation equation are validated."
                ),
                "prospective_observation_model": (
                    "z_W(t) = H_W(phase) * W(t) + epsilon_W(t); causal identity "
                    "additionally requires an acute reversible perturbation with "
                    "target engagement and rescue"
                ),
                "identification_rule": (
                    "preregister scale and sign anchors and evaluate fit in observed "
                    "proxy space rather than treating numerical W as measured"
                ),
            },
        },
        "imposed_input": {
            "sigma": {
                "status": "composite model path; not an experimental dose",
                "bundled_routes": [
                    "redox availability",
                    "proton leak",
                    "impairment drive",
                    "controller gain scheduling",
                    "selector drive",
                ],
                "experimental_requirement": (
                    "Test separately calibrated one-dimensional inputs for "
                    "respiratory availability, proton leak, and damage/ROS drive; "
                    "do not map a drug concentration directly to sigma."
                ),
            },
            "decomposed_axes": {
                "u_R": {
                    "software_field": "respiratory_loss",
                    "direct_model_path": "respiratory/redox availability",
                    "candidate_calibration": (
                        "normalized loss of an assay-specific respiratory-capacity "
                        "or availability measure over a viable reversible range"
                    ),
                    "experimentally_actionable_before_selector_identification": True,
                },
                "u_L": {
                    "software_field": "proton_leak",
                    "direct_model_path": "proton-leak conductance",
                    "candidate_calibration": (
                        "normalized change in independently estimated proton-leak "
                        "conductance"
                    ),
                    "experimentally_actionable_before_selector_identification": True,
                },
                "u_D": {
                    "software_field": "impairment",
                    "direct_model_path": "exogenous impairment target",
                    "candidate_calibration": (
                        "normalized contemporaneous administered exposure or proximal "
                        "target-engagement measure over a cell-cycle-compatible range; "
                        "integrated exposure is a separate protocol covariate and the "
                        "downstream injury panel is reserved for rho"
                    ),
                    "protocol_covariate": (
                        "A_D(t) = integral_0^t E_D(tau) d tau; balance separately "
                        "and do not substitute for instantaneous u_D(t)"
                    ),
                    "experimentally_actionable_before_selector_identification": True,
                },
                "u_S": {
                    "software_field": "selector_bias",
                    "direct_model_path": "selector drive",
                    "candidate_calibration": None,
                    "experimentally_actionable_before_selector_identification": False,
                },
                "u_K": {
                    "software_field": "gain_schedule",
                    "direct_model_path": "controller gain schedule",
                    "candidate_calibration": None,
                    "experimentally_actionable_before_selector_identification": False,
                },
            },
            "composite_diagonal": "u_R = u_L = u_D = u_S = u_K = sigma",
        },
    }


_OBSERVABLE_ALIASES = {
    "V": "V",
    "delta_psi": "V",
    "delta_pH": "delta_pH",
    "G": "G",
    "geometry": "G",
    "P": "P",
    "delta_p": "P",
    "h": "h",
    "rho": "rho",
    "W": "W",
    "override": "W",
}


def observe_cycle(
    result: CircuitSimulationResult,
    observable_names: Sequence[str],
    *,
    realizable_only: bool = True,
) -> dict[str, np.ndarray]:
    """Apply the declared observation operator to a simulated cycle."""
    canonical = [_OBSERVABLE_ALIASES.get(name, name) for name in observable_names]
    if realizable_only:
        invalid = [name for name in canonical if name not in {"V", "delta_pH", "G", "P", "h"}]
        if invalid:
            raise ValueError(
                "The prospective scalar-proxy operator excludes direct latent-state "
                f"measurements: {sorted(set(invalid))}"
            )
    values = {
        "V": np.asarray(result.delta_psi, dtype=float),
        "delta_pH": np.asarray(result.delta_pH, dtype=float),
        "G": np.asarray(result.geometry, dtype=float),
        "P": np.asarray(result.delta_p, dtype=float),
        "h": np.asarray(result.h, dtype=float),
        "rho": np.asarray(result.rho, dtype=float),
        "W": np.asarray(result.override, dtype=float),
    }
    unknown = [name for name in canonical if name not in values]
    if unknown:
        raise ValueError(f"Unknown observation-operator outputs: {unknown}")
    return {
        original: values[name]
        for original, name in zip(observable_names, canonical)
    }


@dataclass(frozen=True)
class FloquetReport:
    sigma: float
    phase_state: list[float]
    map_residual: list[float]
    scaled_residual_max: float
    monodromy: list[list[float]]
    multipliers: list[dict[str, float]]
    spectral_radius: float
    stable: bool
    fd_relative_spectral_change: float | None
    refined: bool
    refinement_success: bool | None
    refinement_message: str | None


@dataclass(frozen=True)
class ContinuationPoint:
    sigma: float
    phase_state: list[float]
    delta_p_mean: float
    geometry_mean: float
    rho_mean: float
    override_mean: float
    oxidative_fraction_mean: float
    proton_rmse: float
    geometry_rmse: float
    cycles_to_close: int
    closure_error: float
    pump_saturation_fraction: float


@dataclass(frozen=True)
class PseudoArclengthPoint:
    index: int
    sigma: float
    phase_state: list[float]
    scaled_shooting_residual: float
    arclength_step: float
    tangent_sigma: float
    corrector_success: bool
    corrector_nfev: int
    corrector_elapsed_s: float
    multipliers: list[dict[str, float]]
    spectral_radius: float | None
    stable: bool | None
    distance_to_unit_multiplier: float | None


@dataclass
class DynamicsInstrumentation:
    phase_map_evaluations: int = 0
    phase_map_seconds: float = 0.0
    corrector_seconds: float = 0.0
    stability_seconds: float = 0.0


def state_bounds(params: CircuitParameters) -> tuple[np.ndarray, np.ndarray]:
    lower = np.array([0.0, 0.0, params.geometry_min, 0.0, 0.0], dtype=float)
    upper = np.array(
        [params.psi_max, params.pH_max, params.geometry_max, params.damage_max, 1.0],
        dtype=float,
    )
    return lower, upper


def phase_map(
    model: MitochondrialCircuitModel,
    state: Sequence[float],
    *,
    rtol: float = 1e-9,
    atol: float = 1e-11,
    max_step: float = 0.125,
    instrumentation: DynamicsInstrumentation | None = None,
) -> np.ndarray:
    """Integrate one forcing period and return P(x), the phase-zero map."""
    initial = np.asarray(state, dtype=float)
    if initial.shape != (5,):
        raise ValueError(f"Expected a five-state vector, received {initial.shape}")
    period = float(model.params.cell_cycle_period)
    started = time.perf_counter()
    try:
        solution = solve_ivp(
            model.derivatives,
            (0.0, period),
            initial,
            method="RK45",
            rtol=rtol,
            atol=atol,
            max_step=max_step,
            t_eval=np.array([period]),
        )
    finally:
        if instrumentation is not None:
            instrumentation.phase_map_evaluations += 1
            instrumentation.phase_map_seconds += time.perf_counter() - started
    if not solution.success or not np.all(np.isfinite(solution.y)):
        raise RuntimeError(f"Phase-map integration failed: {solution.message}")
    return solution.y[:, -1].copy()


def refine_periodic_state(
    model: MitochondrialCircuitModel,
    approximate_state: Sequence[float],
    *,
    map_rtol: float = 2e-9,
    map_atol: float = 2e-11,
    map_max_step: float = 0.125,
    max_nfev: int = 80,
) -> tuple[np.ndarray, bool, str]:
    """Refine P(x)-x=0 by bounded nonlinear least squares.

    The residual is scaled by typical state magnitudes. Bounded least squares is
    used because unconstrained root finding can evaluate nonphysical seeds.
    """
    guess = np.asarray(approximate_state, dtype=float)
    lower, upper = state_bounds(model.params)
    margin = 1e-10 * np.maximum(upper - lower, 1.0)
    guess = np.clip(guess, lower + margin, upper - margin)

    def residual(candidate: np.ndarray) -> np.ndarray:
        mapped = phase_map(
            model,
            candidate,
            rtol=map_rtol,
            atol=map_atol,
            max_step=map_max_step,
        )
        return (mapped - candidate) / STATE_SCALES

    fit = least_squares(
        residual,
        guess,
        bounds=(lower, upper),
        x_scale=STATE_SCALES,
        xtol=1e-10,
        ftol=1e-10,
        gtol=1e-10,
        max_nfev=max_nfev,
    )
    return fit.x.copy(), bool(fit.success), str(fit.message)


def finite_difference_monodromy(
    model: MitochondrialCircuitModel,
    periodic_state: Sequence[float],
    *,
    bounds: tuple[Sequence[float], Sequence[float]] | None = None,
    relative_step: float = 2e-5,
    absolute_step: float = 1e-7,
    map_rtol: float = 1e-9,
    map_atol: float = 1e-11,
    map_max_step: float = 0.125,
    instrumentation: DynamicsInstrumentation | None = None,
) -> np.ndarray:
    """Estimate DP(x*) by phase-aligned central finite differences."""
    center = np.asarray(periodic_state, dtype=float)
    if bounds is None:
        lower, upper = state_bounds(model.params)
    else:
        lower = np.asarray(bounds[0], dtype=float)
        upper = np.asarray(bounds[1], dtype=float)
        if lower.shape != center.shape or upper.shape != center.shape:
            raise ValueError("Finite-difference bounds must match the state shape")
    matrix = np.empty((5, 5), dtype=float)
    for idx in range(5):
        step = absolute_step + relative_step * max(abs(center[idx]), STATE_SCALES[idx])
        plus = center.copy()
        minus = center.copy()
        plus[idx] = min(center[idx] + step, upper[idx] - 1e-12)
        minus[idx] = max(center[idx] - step, lower[idx] + 1e-12)
        denominator = plus[idx] - minus[idx]
        if denominator <= 0.0:
            raise ValueError(f"Cannot perturb state index {idx} inside its bounds")
        p_plus = phase_map(
            model,
            plus,
            rtol=map_rtol,
            atol=map_atol,
            max_step=map_max_step,
            instrumentation=instrumentation,
        )
        p_minus = phase_map(
            model,
            minus,
            rtol=map_rtol,
            atol=map_atol,
            max_step=map_max_step,
            instrumentation=instrumentation,
        )
        matrix[:, idx] = (p_plus - p_minus) / denominator
    return matrix


def finite_difference_parameter_column(
    model_factory: Callable[[float], MitochondrialCircuitModel],
    sigma: float,
    state: Sequence[float],
    *,
    sigma_bounds: tuple[float, float],
    relative_step: float = 2e-5,
    absolute_step: float = 1e-6,
    map_rtol: float = 1e-9,
    map_atol: float = 1e-11,
    map_max_step: float = 0.125,
    instrumentation: DynamicsInstrumentation | None = None,
) -> np.ndarray:
    """Estimate partial P_sigma(x)/partial sigma by central differences."""
    lower_sigma, upper_sigma = map(float, sigma_bounds)
    step = absolute_step + relative_step * max(abs(float(sigma)), 1.0)
    plus_sigma = min(float(sigma) + step, upper_sigma - 1e-12)
    minus_sigma = max(float(sigma) - step, lower_sigma + 1e-12)
    denominator = plus_sigma - minus_sigma
    if denominator <= 0.0:
        raise ValueError("Cannot perturb sigma inside its continuation bounds")
    p_plus = phase_map(
        model_factory(plus_sigma),
        state,
        rtol=map_rtol,
        atol=map_atol,
        max_step=map_max_step,
        instrumentation=instrumentation,
    )
    p_minus = phase_map(
        model_factory(minus_sigma),
        state,
        rtol=map_rtol,
        atol=map_atol,
        max_step=map_max_step,
        instrumentation=instrumentation,
    )
    return (p_plus - p_minus) / denominator


def floquet_analysis(
    model: MitochondrialCircuitModel,
    *,
    periodic_state: Sequence[float] | None = None,
    regime: str = "healthy",
    refine: bool = True,
    relative_step: float = 2e-5,
    check_step_convergence: bool = True,
    stability_margin: float = 1e-3,
) -> FloquetReport:
    """Return monodromy and Floquet multipliers of a phase-locked cycle."""
    if periodic_state is None:
        orbit = simulate_to_periodic_cycle(
            model,
            y0=model.get_initial_conditions(regime),
            rtol=1e-9,
            atol=1e-11,
            max_step=0.125,
        )
        state = orbit.y[:, 0].copy()
    else:
        state = np.asarray(periodic_state, dtype=float).copy()

    refined = False
    refinement_success: bool | None = None
    refinement_message: str | None = None
    if refine:
        state, refinement_success, refinement_message = refine_periodic_state(model, state)
        refined = True

    mapped = phase_map(model, state)
    residual = mapped - state
    scaled_residual = float(np.max(np.abs(residual) / STATE_SCALES))
    monodromy = finite_difference_monodromy(
        model, state, relative_step=relative_step
    )
    multipliers = np.linalg.eigvals(monodromy)
    spectral_radius = float(np.max(np.abs(multipliers)))

    fd_change: float | None = None
    if check_step_convergence:
        half = finite_difference_monodromy(
            model, state, relative_step=relative_step / 2.0
        )
        half_radius = float(np.max(np.abs(np.linalg.eigvals(half))))
        fd_change = float(abs(half_radius - spectral_radius) / max(half_radius, 1e-14))

    return FloquetReport(
        sigma=float(model.sigma),
        phase_state=state.tolist(),
        map_residual=residual.tolist(),
        scaled_residual_max=scaled_residual,
        monodromy=monodromy.tolist(),
        multipliers=[{"real": float(v.real), "imag": float(v.imag), "abs": float(abs(v))} for v in multipliers],
        spectral_radius=spectral_radius,
        stable=bool(spectral_radius < 1.0 - stability_margin),
        fd_relative_spectral_change=fd_change,
        refined=refined,
        refinement_success=refinement_success,
        refinement_message=refinement_message,
    )


def shooting_residual(
    model_factory: Callable[[float], MitochondrialCircuitModel],
    sigma: float,
    state: Sequence[float],
    *,
    state_scales: Sequence[float] = STATE_SCALES,
    map_rtol: float = 1e-9,
    map_atol: float = 1e-11,
    map_max_step: float = 0.125,
    instrumentation: DynamicsInstrumentation | None = None,
) -> np.ndarray:
    """Return the scaled periodic-shooting residual P_sigma(x)-x."""
    candidate = np.asarray(state, dtype=float)
    scales = np.asarray(state_scales, dtype=float)
    if candidate.shape != (5,) or scales.shape != (5,):
        raise ValueError("Shooting continuation currently requires five states")
    mapped = phase_map(
        model_factory(float(sigma)),
        candidate,
        rtol=map_rtol,
        atol=map_atol,
        max_step=map_max_step,
        instrumentation=instrumentation,
    )
    return (mapped - candidate) / scales


def refine_fixed_parameter_cycle(
    model_factory: Callable[[float], MitochondrialCircuitModel],
    sigma: float,
    approximate_state: Sequence[float],
    *,
    bounds: tuple[Sequence[float], Sequence[float]] | None = None,
    state_scales: Sequence[float] = STATE_SCALES,
    max_nfev: int = 80,
    map_rtol: float = 2e-7,
    map_atol: float = 1e-9,
    map_max_step: float = 0.25,
    instrumentation: DynamicsInstrumentation | None = None,
) -> tuple[np.ndarray, bool, float, str]:
    """Refine a stable or unstable cycle at fixed sigma by shooting."""
    model = model_factory(float(sigma))
    if bounds is None:
        lower, upper = state_bounds(model.params)
    else:
        lower = np.asarray(bounds[0], dtype=float)
        upper = np.asarray(bounds[1], dtype=float)
    scales = np.asarray(state_scales, dtype=float)
    guess = np.asarray(approximate_state, dtype=float)
    margin = 1e-10 * np.maximum(upper - lower, 1.0)
    guess = np.clip(guess, lower + margin, upper - margin)
    scaled_lower = lower / scales
    scaled_upper = upper / scales

    def residual(scaled_state: np.ndarray) -> np.ndarray:
        return shooting_residual(
            model_factory,
            sigma,
            scaled_state * scales,
            state_scales=scales,
            map_rtol=map_rtol,
            map_atol=map_atol,
            map_max_step=map_max_step,
            instrumentation=instrumentation,
        )

    fit = least_squares(
        residual,
        guess / scales,
        bounds=(scaled_lower, scaled_upper),
        x_scale="jac",
        xtol=1e-11,
        ftol=1e-11,
        gtol=1e-11,
        max_nfev=max_nfev,
    )
    state = fit.x * scales
    residual_norm = float(np.max(np.abs(residual(fit.x))))
    return state, bool(fit.success), residual_norm, str(fit.message)


def _pseudo_point(
    index: int,
    sigma: float,
    state: np.ndarray,
    tangent_sigma: float,
    arclength_step: float,
    corrector_success: bool,
    corrector_nfev: int,
    corrector_elapsed_s: float,
    *,
    model_factory: Callable[[float], MitochondrialCircuitModel],
    bounds: tuple[np.ndarray, np.ndarray],
    state_scales: np.ndarray,
    stability_margin: float,
    compute_stability: bool,
    map_rtol: float,
    map_atol: float,
    map_max_step: float,
    instrumentation: DynamicsInstrumentation,
) -> PseudoArclengthPoint:
    residual_norm = float(
        np.max(
            np.abs(
                shooting_residual(
                    model_factory,
                    sigma,
                    state,
                    state_scales=state_scales,
                    map_rtol=map_rtol,
                    map_atol=map_atol,
                    map_max_step=map_max_step,
                    instrumentation=instrumentation,
                )
            )
        )
    )
    eigenvalues = np.array([], dtype=complex)
    spectral_radius: float | None = None
    distance_to_one: float | None = None
    stable: bool | None = None
    if compute_stability:
        stability_started = time.perf_counter()
        monodromy = finite_difference_monodromy(
            model_factory(float(sigma)),
            state,
            bounds=bounds,
            map_rtol=map_rtol,
            map_atol=map_atol,
            map_max_step=map_max_step,
            instrumentation=instrumentation,
        )
        eigenvalues = np.linalg.eigvals(monodromy)
        spectral_radius = float(np.max(np.abs(eigenvalues)))
        distance_to_one = float(np.min(np.abs(eigenvalues - 1.0)))
        stable = bool(spectral_radius < 1.0 - stability_margin)
        instrumentation.stability_seconds += time.perf_counter() - stability_started
    return PseudoArclengthPoint(
        index=index,
        sigma=float(sigma),
        phase_state=state.tolist(),
        scaled_shooting_residual=residual_norm,
        arclength_step=float(arclength_step),
        tangent_sigma=float(tangent_sigma),
        corrector_success=bool(corrector_success),
        corrector_nfev=int(corrector_nfev),
        corrector_elapsed_s=float(corrector_elapsed_s),
        multipliers=[
            {"real": float(value.real), "imag": float(value.imag), "abs": float(abs(value))}
            for value in eigenvalues
        ],
        spectral_radius=spectral_radius,
        stable=stable,
        distance_to_unit_multiplier=distance_to_one,
    )


def pseudo_arclength_shooting(
    model_factory: Callable[[float], MitochondrialCircuitModel],
    first_sigma: float,
    first_state: Sequence[float],
    second_sigma: float,
    second_state: Sequence[float],
    *,
    n_steps: int = 40,
    arclength_step: float = 0.04,
    min_arclength_step: float = 0.0025,
    max_arclength_step: float = 0.08,
    sigma_scale: float = 0.5,
    sigma_bounds: tuple[float, float] = (0.0, 2.0),
    bounds: tuple[Sequence[float], Sequence[float]] | None = None,
    state_scales: Sequence[float] = STATE_SCALES,
    refine_initial_points: bool = True,
    corrector_tolerance: float = 2e-7,
    max_corrector_nfev: int = 35,
    stability_margin: float = 1e-3,
    fold_multiplier_tolerance: float = 0.08,
    compute_stability: bool = True,
    stability_stride: int = 1,
    corrector_jacobian: str = "2-point",
    map_rtol: float = 2e-7,
    map_atol: float = 1e-9,
    map_max_step: float = 0.25,
) -> dict:
    """Continue periodic shooting solutions through folds by pseudo-arclength.

    The augmented unknown is ``z=[x, sigma]``. Two phase-aligned periodic
    solutions define a secant tangent. A predictor advances in scaled
    arclength, and a bounded least-squares corrector solves the five shooting
    equations plus a hyperplane arclength constraint. Unlike warm-started
    forward integration, this solve can follow unstable saddle-type periodic
    cycles.

    Fold candidates require a reversal of the sigma component along the curve.
    A candidate is marked Floquet-consistent when a multiplier is close to +1,
    as expected for a generic saddle-node of cycles.
    """
    if n_steps < 0:
        raise ValueError("n_steps must be non-negative")
    if stability_stride < 1:
        raise ValueError("stability_stride must be at least one")
    if corrector_jacobian not in {"2-point", "shooting"}:
        raise ValueError("corrector_jacobian must be '2-point' or 'shooting'")
    instrumentation = DynamicsInstrumentation()
    continuation_started = time.perf_counter()
    state_scale = np.asarray(state_scales, dtype=float)
    if state_scale.shape != (5,) or np.any(state_scale <= 0.0):
        raise ValueError("state_scales must contain five positive values")
    if sigma_scale <= 0.0:
        raise ValueError("sigma_scale must be positive")
    if bounds is None:
        physical_bounds = state_bounds(model_factory(float(second_sigma)).params)
    else:
        physical_bounds = (
            np.asarray(bounds[0], dtype=float),
            np.asarray(bounds[1], dtype=float),
        )
    lower_state, upper_state = physical_bounds
    if lower_state.shape != (5,) or upper_state.shape != (5,):
        raise ValueError("state bounds must contain five lower and upper values")

    x0 = np.asarray(first_state, dtype=float)
    x1 = np.asarray(second_state, dtype=float)
    initial_refinement: list[dict] = []
    if refine_initial_points:
        x0, ok0, residual0, message0 = refine_fixed_parameter_cycle(
            model_factory,
            first_sigma,
            x0,
            bounds=physical_bounds,
            state_scales=state_scale,
            map_rtol=map_rtol,
            map_atol=map_atol,
            map_max_step=map_max_step,
            instrumentation=instrumentation,
        )
        x1, ok1, residual1, message1 = refine_fixed_parameter_cycle(
            model_factory,
            second_sigma,
            x1,
            bounds=physical_bounds,
            state_scales=state_scale,
            map_rtol=map_rtol,
            map_atol=map_atol,
            map_max_step=map_max_step,
            instrumentation=instrumentation,
        )
        initial_refinement = [
            {"success": ok0, "residual": residual0, "message": message0},
            {"success": ok1, "residual": residual1, "message": message1},
        ]
        if not ok0 or not ok1 or max(residual0, residual1) > corrector_tolerance:
            raise RuntimeError("Initial shooting points could not be refined sufficiently")

    z_scale = np.concatenate([state_scale, np.array([sigma_scale])])
    lower_z = np.concatenate([lower_state, np.array([sigma_bounds[0]])])
    upper_z = np.concatenate([upper_state, np.array([sigma_bounds[1]])])
    lower_y = lower_z / z_scale
    upper_y = upper_z / z_scale
    y0 = np.concatenate([x0, np.array([float(first_sigma)])]) / z_scale
    y1 = np.concatenate([x1, np.array([float(second_sigma)])]) / z_scale
    tangent = y1 - y0
    tangent_norm = float(np.linalg.norm(tangent))
    if tangent_norm <= 1e-12:
        raise ValueError("Initial continuation points must be distinct")
    tangent /= tangent_norm

    first_point = _pseudo_point(
        0,
        first_sigma,
        x0,
        tangent[-1],
        0.0,
        True,
        0,
        0.0,
        model_factory=model_factory,
        bounds=physical_bounds,
        state_scales=state_scale,
        stability_margin=stability_margin,
        compute_stability=compute_stability and 0 % stability_stride == 0,
        map_rtol=map_rtol,
        map_atol=map_atol,
        map_max_step=map_max_step,
        instrumentation=instrumentation,
    )
    second_point = _pseudo_point(
        1,
        second_sigma,
        x1,
        tangent[-1],
        tangent_norm,
        True,
        0,
        0.0,
        model_factory=model_factory,
        bounds=physical_bounds,
        state_scales=state_scale,
        stability_margin=stability_margin,
        compute_stability=compute_stability and 1 % stability_stride == 0,
        map_rtol=map_rtol,
        map_atol=map_atol,
        map_max_step=map_max_step,
        instrumentation=instrumentation,
    )
    points = [first_point, second_point]
    current_step = float(np.clip(arclength_step, min_arclength_step, max_arclength_step))
    termination = "requested_steps_completed"

    for _ in range(n_steps):
        predictor = y1 + current_step * tangent

        def augmented(candidate_y: np.ndarray) -> np.ndarray:
            candidate_z = candidate_y * z_scale
            state = candidate_z[:5]
            sigma = float(candidate_z[5])
            periodic = shooting_residual(
                model_factory,
                sigma,
                state,
                state_scales=state_scale,
                map_rtol=map_rtol,
                map_atol=map_atol,
                map_max_step=map_max_step,
                instrumentation=instrumentation,
            )
            hyperplane = float(np.dot(candidate_y - predictor, tangent))
            return np.concatenate([periodic, np.array([hyperplane])])

        def jacobian(candidate_y: np.ndarray) -> np.ndarray:
            candidate_z = candidate_y * z_scale
            state = candidate_z[:5]
            sigma = float(candidate_z[5])
            monodromy = finite_difference_monodromy(
                model_factory(sigma),
                state,
                bounds=physical_bounds,
                map_rtol=map_rtol,
                map_atol=map_atol,
                map_max_step=map_max_step,
                instrumentation=instrumentation,
            )
            parameter_column = finite_difference_parameter_column(
                model_factory,
                sigma,
                state,
                sigma_bounds=sigma_bounds,
                map_rtol=map_rtol,
                map_atol=map_atol,
                map_max_step=map_max_step,
                instrumentation=instrumentation,
            )
            top = np.empty((5, 6), dtype=float)
            top[:, :5] = (
                (monodromy - np.eye(5))
                * state_scale[np.newaxis, :]
                / state_scale[:, np.newaxis]
            )
            top[:, 5] = parameter_column * sigma_scale / state_scale
            return np.vstack([top, tangent])

        accepted = False
        fit = None
        corrector_started = time.perf_counter()
        while current_step >= min_arclength_step * (1.0 - 1e-12):
            predictor = y1 + current_step * tangent
            fit = least_squares(
                augmented,
                np.clip(predictor, lower_y + 1e-12, upper_y - 1e-12),
                jac=jacobian if corrector_jacobian == "shooting" else "2-point",
                diff_step=2e-5,
                bounds=(lower_y, upper_y),
                x_scale="jac",
                xtol=1e-10,
                ftol=1e-10,
                gtol=1e-10,
                max_nfev=max_corrector_nfev,
            )
            residual_norm = float(np.max(np.abs(augmented(fit.x))))
            forward_progress = float(np.dot(fit.x - y1, tangent))
            if fit.success and residual_norm <= corrector_tolerance and forward_progress > 0.0:
                accepted = True
                break
            current_step /= 2.0
        corrector_elapsed = time.perf_counter() - corrector_started
        instrumentation.corrector_seconds += corrector_elapsed
        if not accepted or fit is None:
            termination = "corrector_failed_at_minimum_step"
            break

        y2 = fit.x.copy()
        secant = y2 - y1
        actual_step = float(np.linalg.norm(secant))
        new_tangent = secant / max(actual_step, 1e-15)
        if float(np.dot(new_tangent, tangent)) < 0.0:
            new_tangent *= -1.0
        z2 = y2 * z_scale
        point = _pseudo_point(
            len(points),
            float(z2[5]),
            z2[:5],
            new_tangent[-1],
            actual_step,
            True,
            int(fit.nfev),
            corrector_elapsed,
            model_factory=model_factory,
            bounds=physical_bounds,
            state_scales=state_scale,
            stability_margin=stability_margin,
            compute_stability=(
                compute_stability and len(points) % stability_stride == 0
            ),
            map_rtol=map_rtol,
            map_atol=map_atol,
            map_max_step=map_max_step,
            instrumentation=instrumentation,
        )
        points.append(point)
        y0, y1 = y1, y2
        tangent = new_tangent
        if fit.nfev <= 5:
            current_step = min(current_step * 1.20, max_arclength_step)
        elif fit.nfev >= max_corrector_nfev // 2:
            current_step = max(current_step * 0.70, min_arclength_step)

    folds: list[dict] = []
    for left, middle, right in zip(points, points[1:], points[2:]):
        left_delta = middle.sigma - left.sigma
        right_delta = right.sigma - middle.sigma
        tangent_reversal = left_delta * right_delta < 0.0
        if tangent_reversal:
            folds.append(
                {
                    "point_index": middle.index,
                    "sigma": middle.sigma,
                    "sigma_bracket": [
                        min(left.sigma, middle.sigma, right.sigma),
                        max(left.sigma, middle.sigma, right.sigma),
                    ],
                    "distance_to_unit_multiplier": middle.distance_to_unit_multiplier,
                    "floquet_consistent": (
                        None
                        if middle.distance_to_unit_multiplier is None
                        else bool(
                            middle.distance_to_unit_multiplier
                            <= fold_multiplier_tolerance
                        )
                    ),
                    "stability_changes": (
                        None
                        if left.stable is None or right.stable is None
                        else bool(left.stable != right.stable)
                    ),
                }
            )

    instrumentation_record = asdict(instrumentation)
    instrumentation_record["continuation_wall_seconds"] = (
        time.perf_counter() - continuation_started
    )
    return {
        "method": "phase-fixed periodic shooting with scaled pseudo-arclength corrector",
        "settings": {
            "requested_steps": n_steps,
            "initial_arclength_step": arclength_step,
            "minimum_arclength_step": min_arclength_step,
            "maximum_arclength_step": max_arclength_step,
            "state_scales": state_scale.tolist(),
            "sigma_scale": sigma_scale,
            "sigma_bounds": list(map(float, sigma_bounds)),
            "corrector_tolerance": corrector_tolerance,
            "fold_multiplier_tolerance": fold_multiplier_tolerance,
            "compute_stability": compute_stability,
            "stability_stride": stability_stride,
            "corrector_jacobian": corrector_jacobian,
            "map_rtol": map_rtol,
            "map_atol": map_atol,
            "map_max_step": map_max_step,
        },
        "initial_refinement": initial_refinement,
        "points": [asdict(point) for point in points],
        "fold_candidates": folds,
        "termination": termination,
        "instrumentation": instrumentation_record,
        "limitations": [
            "finite-difference shooting is sensitive to clipping and solver tolerances",
            "fold sigma is bracketed by discrete arclength points, not solved as an augmented fold system",
            "a multiplier near +1 is necessary for a generic fold of cycles but does not exclude higher-codimension events",
        ],
    }


def pseudo_arclength_current_model(
    first_sigma: float,
    second_sigma: float,
    *,
    params: CircuitParameters | None = None,
    regime: str = "healthy",
    n_steps: int = 40,
    arclength_step: float = 0.04,
    seed_rtol: float = 2e-7,
    seed_atol: float = 1e-9,
    seed_max_step: float = 0.25,
    **kwargs,
) -> dict:
    """Seed pseudo-arclength shooting from two attracting current-model cycles.

    The second forward integration is seeded from the first phase-zero state to
    keep both initial points on the same attracting branch. After these two
    points, continuation solves the shooting equations and may enter an
    unstable branch.
    """
    base = params or CircuitParameters()

    def factory(sigma: float) -> MitochondrialCircuitModel:
        return MitochondrialCircuitModel(base, sigma=sigma)

    helper_started = time.perf_counter()
    seeding_started = time.perf_counter()
    first_model = factory(first_sigma)
    first = simulate_to_periodic_cycle(
        first_model,
        y0=first_model.get_initial_conditions(regime),
        rtol=seed_rtol,
        atol=seed_atol,
        max_step=seed_max_step,
    )
    second = simulate_to_periodic_cycle(
        factory(second_sigma),
        y0=first.y[:, 0],
        rtol=seed_rtol,
        atol=seed_atol,
        max_step=seed_max_step,
    )
    seeding_seconds = time.perf_counter() - seeding_started
    report = pseudo_arclength_shooting(
        factory,
        first_sigma,
        first.y[:, 0],
        second_sigma,
        second.y[:, 0],
        n_steps=n_steps,
        arclength_step=arclength_step,
        **kwargs,
    )
    report["instrumentation"]["seeding_seconds"] = seeding_seconds
    report["instrumentation"]["total_wall_seconds"] = time.perf_counter() - helper_started
    report["settings"]["seed_rtol"] = seed_rtol
    report["settings"]["seed_atol"] = seed_atol
    report["settings"]["seed_max_step"] = seed_max_step
    return report


def annotate_pseudo_arclength_stability(
    report: Mapping[str, object],
    model_factory: Callable[[float], MitochondrialCircuitModel],
    *,
    indices: Iterable[int] | None = None,
    stride: int = 1,
    bounds: tuple[Sequence[float], Sequence[float]] | None = None,
    stability_margin: float = 1e-3,
    fold_multiplier_tolerance: float = 0.08,
    map_rtol: float = 1e-8,
    map_atol: float = 1e-10,
    map_max_step: float = 0.20,
) -> dict:
    """Add Floquet diagnostics to selected continuation points after solving.

    Separating this pass keeps the corrector fast and permits high-accuracy
    stability calculations only at folds, endpoints, or a declared stride.
    The input report is deep-copied and is not mutated.
    """
    if stride < 1:
        raise ValueError("stride must be at least one")
    output = copy.deepcopy(dict(report))
    points = output.get("points")
    if not isinstance(points, list):
        raise ValueError("Continuation report does not contain a points list")
    if indices is None:
        selected = set(range(0, len(points), stride))
    else:
        selected = {int(index) for index in indices}
    invalid = sorted(index for index in selected if index < 0 or index >= len(points))
    if invalid:
        raise IndexError(f"Stability annotation indices out of range: {invalid}")
    instrumentation = DynamicsInstrumentation()
    started = time.perf_counter()
    for index in sorted(selected):
        point = points[index]
        sigma = float(point["sigma"])
        state = np.asarray(point["phase_state"], dtype=float)
        model = model_factory(sigma)
        physical_bounds = state_bounds(model.params) if bounds is None else (
            np.asarray(bounds[0], dtype=float),
            np.asarray(bounds[1], dtype=float),
        )
        monodromy = finite_difference_monodromy(
            model,
            state,
            bounds=physical_bounds,
            map_rtol=map_rtol,
            map_atol=map_atol,
            map_max_step=map_max_step,
            instrumentation=instrumentation,
        )
        eigenvalues = np.linalg.eigvals(monodromy)
        spectral_radius = float(np.max(np.abs(eigenvalues)))
        point["multipliers"] = [
            {"real": float(value.real), "imag": float(value.imag), "abs": float(abs(value))}
            for value in eigenvalues
        ]
        point["spectral_radius"] = spectral_radius
        point["stable"] = bool(spectral_radius < 1.0 - stability_margin)
        point["distance_to_unit_multiplier"] = float(
            np.min(np.abs(eigenvalues - 1.0))
        )

    point_by_index = {int(point["index"]): point for point in points}
    for fold in output.get("fold_candidates", []):
        point = point_by_index.get(int(fold["point_index"]))
        if point is not None and point.get("distance_to_unit_multiplier") is not None:
            fold["distance_to_unit_multiplier"] = point["distance_to_unit_multiplier"]
            fold["floquet_consistent"] = bool(
                point["distance_to_unit_multiplier"] <= fold_multiplier_tolerance
            )

    output["stability_annotation"] = {
        "selected_indices": sorted(selected),
        "stability_margin": stability_margin,
        "fold_multiplier_tolerance": fold_multiplier_tolerance,
        "map_rtol": map_rtol,
        "map_atol": map_atol,
        "map_max_step": map_max_step,
        "phase_map_evaluations": instrumentation.phase_map_evaluations,
        "phase_map_seconds": instrumentation.phase_map_seconds,
        "wall_seconds": time.perf_counter() - started,
    }
    return output


def _continuation_point(result: CircuitSimulationResult) -> ContinuationPoint:
    summary = result.cycle_summary()
    # The physical-model result stores the command before clipping, so use the
    # actual saturation event rather than reconstructing it from W authority.
    if hasattr(result, "pump_raw_unclipped"):
        saturated = (result.pump_raw_unclipped <= 0.0) | (result.pump_raw_unclipped >= 1.0)
    else:
        denominator = 1.0 - result.model.params.override_authority_loss * result.override
        pump_raw = result.pump_command / np.maximum(denominator, 1e-12)
        saturated = np.isclose(pump_raw, 1.0, atol=2e-4) | np.isclose(
            pump_raw, 0.0, atol=2e-4
        )
    return ContinuationPoint(
        sigma=float(result.model.sigma),
        phase_state=result.y[:, 0].tolist(),
        delta_p_mean=float(summary["delta_p_mean"]),
        geometry_mean=float(summary["geometry_mean"]),
        rho_mean=float(summary["rho_mean"]),
        override_mean=float(summary["override_mean"]),
        oxidative_fraction_mean=float(summary["oxidative_fraction_mean"]),
        proton_rmse=float(summary["proton_rmse"]),
        geometry_rmse=float(summary["geometry_rmse"]),
        cycles_to_close=int(summary["cycles_to_close"]),
        closure_error=float(summary["closure_error"]),
        pump_saturation_fraction=float(np.mean(saturated)),
    )


def _response_jump(a: ContinuationPoint, b: ContinuationPoint) -> float:
    components = (
        abs(a.override_mean - b.override_mean),
        abs(a.delta_p_mean - b.delta_p_mean) / 180.0,
        abs(a.geometry_mean - b.geometry_mean),
        abs(a.rho_mean - b.rho_mean),
    )
    return float(max(components))


def adaptive_continuation(
    sigma_start: float,
    sigma_end: float,
    *,
    params: CircuitParameters | None = None,
    initial_state: Sequence[float] | None = None,
    initial_regime: str = "healthy",
    initial_step: float = 0.05,
    min_step: float = 0.0025,
    max_step: float = 0.10,
    jump_tolerance: float = 0.20,
    closure_rtol: float = 5e-4,
    closure_atol: float = 5e-6,
) -> dict:
    """Follow stable phase-locked responses with adaptive stress steps.

    A response jump causes step bisection until ``min_step``. A jump accepted at
    the minimum step is returned as an operational transition bracket. This
    routine cannot continue an unstable orbit through a saddle-node fold.
    """
    base = params or CircuitParameters()
    direction = 1.0 if sigma_end >= sigma_start else -1.0
    step = direction * min(max(abs(initial_step), min_step), max_step)
    sigma = float(sigma_start)
    model = MitochondrialCircuitModel(base, sigma=sigma)
    seed = (
        model.get_initial_conditions(initial_regime)
        if initial_state is None
        else np.asarray(initial_state, dtype=float)
    )
    result = simulate_to_periodic_cycle(
        model,
        y0=seed,
        closure_rtol=closure_rtol,
        closure_atol=closure_atol,
        rtol=1e-8,
        atol=1e-10,
        max_step=0.125,
    )
    points = [_continuation_point(result)]
    transitions: list[dict[str, float]] = []

    while direction * (sigma_end - sigma) > 1e-12:
        candidate_sigma = sigma + step
        if direction * (candidate_sigma - sigma_end) > 0:
            candidate_sigma = float(sigma_end)
        candidate_model = MitochondrialCircuitModel(base, sigma=candidate_sigma)
        candidate = simulate_to_periodic_cycle(
            candidate_model,
            y0=result.y[:, 0],
            closure_rtol=closure_rtol,
            closure_atol=closure_atol,
            rtol=1e-8,
            atol=1e-10,
            max_step=0.125,
        )
        candidate_point = _continuation_point(candidate)
        jump = _response_jump(points[-1], candidate_point)
        if jump > jump_tolerance and abs(step) > min_step * (1.0 + 1e-12):
            step = direction * max(abs(step) / 2.0, min_step)
            continue
        if jump > jump_tolerance:
            transitions.append(
                {
                    "sigma_low": min(sigma, candidate_sigma),
                    "sigma_high": max(sigma, candidate_sigma),
                    "response_jump": jump,
                }
            )
        sigma = float(candidate_sigma)
        result = candidate
        points.append(candidate_point)
        if jump < jump_tolerance / 4.0:
            step = direction * min(abs(step) * 1.5, max_step)

    return {
        "direction": "ascending" if direction > 0 else "descending",
        "settings": {
            "initial_step": initial_step,
            "min_step": min_step,
            "max_step": max_step,
            "jump_tolerance": jump_tolerance,
            "closure_rtol": closure_rtol,
            "closure_atol": closure_atol,
        },
        "points": [asdict(point) for point in points],
        "operational_transition_brackets": transitions,
    }


def adaptive_bidirectional_continuation(
    sigma_min: float = 0.0,
    sigma_max: float = 1.4,
    *,
    params: CircuitParameters | None = None,
    **kwargs,
) -> dict:
    """Run ascending continuation, then seed descending from its final cycle."""
    upward = adaptive_continuation(
        sigma_min,
        sigma_max,
        params=params,
        initial_regime="healthy",
        **kwargs,
    )
    high_state = np.asarray(upward["points"][-1]["phase_state"], dtype=float)
    downward = adaptive_continuation(
        sigma_max,
        sigma_min,
        params=params,
        initial_state=high_state,
        initial_regime="high_override",
        **kwargs,
    )
    return {"ascending": upward, "descending": downward}


def classify_phase_state(
    state: Sequence[float],
    references: Mapping[str, Sequence[float]],
    *,
    scales: Sequence[float] = STATE_SCALES,
) -> tuple[str, dict[str, float]]:
    """Classify a phase-aligned state by scaled distance to reference cycles."""
    candidate = np.asarray(state, dtype=float)
    scale = np.asarray(scales, dtype=float)
    distances = {
        label: float(np.linalg.norm((candidate - np.asarray(reference, dtype=float)) / scale))
        for label, reference in references.items()
    }
    return min(distances, key=distances.get), distances


def basin_map(
    sigma: float,
    *,
    params: CircuitParameters | None = None,
    axes: Mapping[int, Sequence[float]] | None = None,
    template_state: Sequence[float] | None = None,
    reference_states: Mapping[str, Sequence[float]] | None = None,
    ambiguity_ratio: float | None = None,
) -> dict:
    """Map attraction basins on a user-defined phase-zero state grid.

    Default axes vary damage (rho) and override (W). All seeds use the same
    forcing phase; mixing phases would invalidate nearest-cycle classification.
    """
    if ambiguity_ratio is not None and ambiguity_ratio <= 1.0:
        raise ValueError("ambiguity_ratio must be greater than one")
    base = params or CircuitParameters()
    model = MitochondrialCircuitModel(base, sigma=sigma)
    if reference_states is None:
        low = simulate_to_periodic_cycle(model, y0=model.get_initial_conditions("healthy"))
        high = simulate_to_periodic_cycle(model, y0=model.get_initial_conditions("high_override"))
        reference_states = {"low": low.y[:, 0], "high": high.y[:, 0]}
    if template_state is None:
        template_state = np.mean(
            np.stack([np.asarray(value, dtype=float) for value in reference_states.values()]),
            axis=0,
        )
    if axes is None:
        axes = {3: np.linspace(0.05, 0.60, 8), 4: np.linspace(0.0, 1.0, 11)}

    indices = list(axes)
    values = [list(axes[index]) for index in indices]
    rows: list[dict] = []
    for coordinate in itertools.product(*values):
        seed = np.asarray(template_state, dtype=float).copy()
        for index, value in zip(indices, coordinate):
            seed[index] = float(value)
        try:
            orbit = simulate_to_periodic_cycle(
                MitochondrialCircuitModel(base, sigma=sigma),
                y0=seed,
                rtol=1e-8,
                atol=1e-10,
                max_step=0.125,
            )
            label, distances = classify_phase_state(orbit.y[:, 0], reference_states)
            if ambiguity_ratio is not None:
                ordered = sorted(distances.values())
                if len(ordered) >= 2 and ordered[1] <= ambiguity_ratio * ordered[0]:
                    label = "ambiguous"
            row = {
                **{f"state_{index}": float(value) for index, value in zip(indices, coordinate)},
                "label": label,
                "distances": distances,
                "phase_state": orbit.y[:, 0].tolist(),
                # These means are classification diagnostics only; manuscript
                # branch summaries use the endpoint-safe quadrature routine.
                "override_mean": float(np.mean(orbit.override)),
                "delta_p_mean": float(np.mean(orbit.delta_p)),
                "closure_error": float(orbit.closure_error),
            }
        except (RuntimeError, ValueError) as exc:
            row = {
                **{f"state_{index}": float(value) for index, value in zip(indices, coordinate)},
                "label": "failed",
                "error": str(exc),
            }
        rows.append(row)
    counts = {label: sum(row["label"] == label for row in rows) for label in set(row["label"] for row in rows)}
    return {
        "sigma": float(sigma),
        "axis_state_indices": indices,
        "ambiguity_ratio": ambiguity_ratio,
        "references": {key: list(map(float, value)) for key, value in reference_states.items()},
        "counts": counts,
        "rows": rows,
    }


def latin_hypercube_parameters(
    base: CircuitParameters,
    bounds: Mapping[str, tuple[float, float]],
    n_samples: int,
    *,
    seed: int = 20260721,
) -> list[CircuitParameters]:
    """Generate reproducible absolute parameter samples inside given bounds."""
    names = list(bounds)
    sampler = qmc.LatinHypercube(d=len(names), seed=seed)
    unit = sampler.random(n_samples)
    lower = np.array([bounds[name][0] for name in names], dtype=float)
    upper = np.array([bounds[name][1] for name in names], dtype=float)
    samples = qmc.scale(unit, lower, upper)
    return [replace(base, **dict(zip(names, row))) for row in samples]


def default_robustness_bounds() -> dict[str, tuple[float, float]]:
    """Return physical-model parameter ranges for the robustness pilot."""
    return {
        "override_self_feedback": (0.65, 1.05),
        "override_width": (0.08, 0.18),
        "override_threshold": (0.65, 1.05),
        "override_stress_gain": (0.50, 0.90),
        "tau_override": (4.0, 14.0),
        "override_damage_gain": (0.35, 0.75),
        "override_authority_loss": (0.55, 0.95),
        "geometry_to_proton_gain": (35.0, 85.0),
        "geometry_area_gain": (-0.10, 0.40),
        "geometry_volume_gain": (-0.10, 0.25),
        "geometry_cristae_gain": (-0.10, 0.40),
        "geometry_leak_gain": (-0.10, 0.50),
    }


def robustness_data_dictionary() -> dict:
    """Describe the conditional-design CSV schema and diagnostic units."""
    return {
        "schema_version": "two-seed-conditional-design-v2",
        "row_grain": "one Latin-hypercube parameter set",
        "classification": (
            "two seeded simulations pass periodic closure and exceed both "
            "declared mean-response gaps; this is not global coexistence proof"
        ),
        "fields": {
            "sample_id": {"type": "integer", "units": "none"},
            "design_seed": {"type": "integer", "units": "none"},
            "success": {
                "type": "boolean",
                "definition": "both seeded integrations reached periodic closure",
            },
            "error": {"type": "string", "definition": "empty on success"},
            "coexistence": {
                "type": "boolean",
                "definition": "two-seed operational gap criterion",
            },
            "override_gap": {"type": "number", "units": "dimensionless W"},
            "delta_p_gap": {"type": "number", "units": "mV-equivalent"},
            "phase_state_scaled_distance": {
                "type": "number",
                "units": "dimensionless scaled Euclidean distance",
            },
            "low/high_cycles_to_close": {"type": "integer", "units": "cycles"},
            "low/high_endpoint_closure_error": {
                "type": "number",
                "units": "declared tolerance units; pass when <1",
            },
            "low/high_trajectory_closure_error": {
                "type": "number",
                "units": "declared tolerance units; pass when <1",
            },
            "low/high_pump_saturation_*_fraction": {
                "type": "number",
                "units": "fraction of one forcing cycle",
            },
            "low/high_state_bound_contact_max_fraction": {
                "type": "number",
                "units": "maximum fraction of cycle at any state bound",
            },
        },
        "parameter_columns": {
            name: {
                "sampled_bounds": list(map(float, bounds)),
                "units": "model parameter units; see CircuitParameters",
            }
            for name, bounds in default_robustness_bounds().items()
        },
        "denominator_rule": (
            "All sampled rows, including failed integrations, remain in the "
            "conditional-design fraction denominator."
        ),
    }


def robustness_ensemble(
    *,
    sigma: float = 0.2,
    bounds: Mapping[str, tuple[float, float]] | None = None,
    n_samples: int = 128,
    seed: int = 20260721,
    override_gap_threshold: float = 0.50,
    delta_p_gap_threshold: float = 20.0,
) -> dict:
    """Run a two-seed conditional-design pilot over one Latin hypercube.

    This function does not certify global coexistence or estimate a biological
    probability. Each row now retains numerical-closure, actuator-saturation,
    and state-bound-contact diagnostics so that operational classifications can
    be audited. Failed runs always remain in the total-sample denominator.
    """
    if n_samples < 1:
        raise ValueError("n_samples must be positive")
    if override_gap_threshold < 0.0 or delta_p_gap_threshold < 0.0:
        raise ValueError("classification thresholds must be non-negative")
    base = CircuitParameters()
    if bounds is None:
        bounds = default_robustness_bounds()
    parameter_sets = latin_hypercube_parameters(base, bounds, n_samples, seed=seed)
    rows: list[dict] = []
    for sample_id, params in enumerate(parameter_sets):
        model_low = MitochondrialCircuitModel(params, sigma=sigma)
        model_high = MitochondrialCircuitModel(params, sigma=sigma)
        record = {
            "sample_id": sample_id,
            "design_seed": int(seed),
            **{name: getattr(params, name) for name in bounds},
            "success": False,
            "coexistence": False,
            "error": "",
        }
        try:
            low = simulate_to_periodic_cycle(model_low, y0=model_low.get_initial_conditions("healthy"))
            high = simulate_to_periodic_cycle(model_high, y0=model_high.get_initial_conditions("high_override"))
            low_summary = low.cycle_summary()
            high_summary = high.cycle_summary()
            # cycle_summary uses time quadrature, so these comparisons are not
            # biased by the number or spacing of stored samples.
            override_gap = float(
                abs(high_summary["override_mean"] - low_summary["override_mean"])
            )
            delta_p_gap = float(
                abs(high_summary["delta_p_mean"] - low_summary["delta_p_mean"])
            )
            phase_state_scaled_distance = float(
                np.linalg.norm((high.y[:, 0] - low.y[:, 0]) / STATE_SCALES)
            )

            def numerical_diagnostics(prefix: str, orbit, summary: Mapping[str, float]) -> dict:
                bound_fractions = [
                    float(value)
                    for key, value in summary.items()
                    if key.endswith(("_lower_bound_fraction", "_upper_bound_fraction"))
                ]
                return {
                    f"{prefix}_cycles_to_close": int(summary["cycles_to_close"]),
                    f"{prefix}_endpoint_closure_error": float(summary["closure_error"]),
                    f"{prefix}_trajectory_closure_error": float(
                        summary["trajectory_closure_error"]
                    ),
                    f"{prefix}_solver_method": str(orbit.solver_method),
                    f"{prefix}_solver_nfev": int(orbit.solver_nfev),
                    f"{prefix}_pump_saturation_low_fraction": float(
                        summary["pump_saturation_low_fraction"]
                    ),
                    f"{prefix}_pump_saturation_high_fraction": float(
                        summary["pump_saturation_high_fraction"]
                    ),
                    f"{prefix}_pump_saturation_any_fraction": float(
                        summary["pump_saturation_any_fraction"]
                    ),
                    f"{prefix}_pump_raw_min": float(np.min(orbit.pump_raw_unclipped)),
                    f"{prefix}_pump_raw_max": float(np.max(orbit.pump_raw_unclipped)),
                    f"{prefix}_state_bound_contact_max_fraction": (
                        max(bound_fractions) if bound_fractions else 0.0
                    ),
                    f"{prefix}_periodicity_passed": bool(
                        orbit.check_periodicity()["passed"]
                    ),
                }

            classified = bool(
                override_gap > override_gap_threshold
                and delta_p_gap > delta_p_gap_threshold
            )
            record.update(
                {
                    "success": True,
                    "success_reason": "both seeded cycles reached declared periodic closure",
                    "coexistence": classified,
                    "classification_label": (
                        "two-seed operational coexistence"
                        if classified
                        else "two-seed gap criterion not met"
                    ),
                    "override_gap_threshold": float(override_gap_threshold),
                    "delta_p_gap_threshold_mV": float(delta_p_gap_threshold),
                    "override_gap": override_gap,
                    "delta_p_gap": delta_p_gap,
                    "phase_state_scaled_distance": phase_state_scaled_distance,
                    "low_override_mean": float(low_summary["override_mean"]),
                    "high_override_mean": float(high_summary["override_mean"]),
                    "low_delta_p_mean": float(low_summary["delta_p_mean"]),
                    "high_delta_p_mean": float(high_summary["delta_p_mean"]),
                    "scalar_slope_condition": bool(
                        params.override_self_feedback / (4.0 * params.override_width) > 1.0
                    ),
                    **numerical_diagnostics("low", low, low_summary),
                    **numerical_diagnostics("high", high, high_summary),
                }
            )
        except (RuntimeError, ValueError) as exc:
            record.update(
                {
                    "success": False,
                    "coexistence": False,
                    "success_reason": "integration or periodic-closure failure",
                    "classification_label": "failed; counted as non-coexistence",
                    "override_gap_threshold": float(override_gap_threshold),
                    "delta_p_gap_threshold_mV": float(delta_p_gap_threshold),
                    "error": str(exc),
                }
            )
        rows.append(record)
    successful = [row for row in rows if row["success"]]
    coexistence_count = sum(bool(row["coexistence"]) for row in rows)
    threshold_sensitivity = robustness_threshold_sensitivity(rows)
    return {
        "sigma": float(sigma),
        "bounds": dict(bounds),
        "n_samples": int(n_samples),
        "design_seed": int(seed),
        "classification": {
            "name": "two-seed operational coexistence",
            "override_gap_threshold": float(override_gap_threshold),
            "delta_p_gap_threshold_mV": float(delta_p_gap_threshold),
            "global_or_stability_certification": False,
        },
        "successful_count": len(successful),
        "coexistence_count": int(coexistence_count),
        "successful_fraction": len(successful) / max(len(rows), 1),
        "coexistence_fraction": coexistence_count / max(len(rows), 1),
        "coexistence_denominator": "all sampled parameter sets, including failures",
        "threshold_sensitivity": threshold_sensitivity,
        "interpretation_limit": (
            "Conditional fraction in one expert-bounded Latin-hypercube design; "
            "not a calibrated probability, global coexistence proof, or "
            "stability-certified robustness estimate."
        ),
        "rows": rows,
    }


def robustness_threshold_sensitivity(
    rows: Sequence[Mapping[str, object]],
    *,
    override_thresholds: Sequence[float] = (0.40, 0.50, 0.60),
    delta_p_thresholds: Sequence[float] = (15.0, 20.0, 25.0, 30.0),
) -> list[dict]:
    """Reclassify a fixed design over declared operational gap thresholds."""
    total = len(rows)
    successful = sum(bool(row.get("success", False)) for row in rows)
    output: list[dict] = []
    for override_threshold in override_thresholds:
        for delta_p_threshold in delta_p_thresholds:
            count = sum(
                bool(row.get("success", False))
                and float(row.get("override_gap", -np.inf)) > float(override_threshold)
                and float(row.get("delta_p_gap", -np.inf)) > float(delta_p_threshold)
                for row in rows
            )
            output.append(
                {
                    "override_gap_threshold": float(override_threshold),
                    "delta_p_gap_threshold_mV": float(delta_p_threshold),
                    "coexistence_count": int(count),
                    "total_sample_count": int(total),
                    "successful_sample_count": int(successful),
                    "conditional_design_fraction": count / max(total, 1),
                }
            )
    return output


def replicated_robustness_pilot(
    *,
    sigma: float = 0.2,
    bounds: Mapping[str, tuple[float, float]] | None = None,
    samples_per_replicate: int = 16,
    seeds: Sequence[int] = (20260722, 20260723, 20260724),
    override_gap_threshold: float = 0.50,
    delta_p_gap_threshold: float = 20.0,
) -> dict:
    """Run a computationally bounded replicated-design stability pilot."""
    if not seeds:
        raise ValueError("At least one replicate seed is required")
    reports = [
        robustness_ensemble(
            sigma=sigma,
            bounds=bounds,
            n_samples=samples_per_replicate,
            seed=int(seed),
            override_gap_threshold=override_gap_threshold,
            delta_p_gap_threshold=delta_p_gap_threshold,
        )
        for seed in seeds
    ]
    replicate_rows = [
        {
            "design_seed": int(report["design_seed"]),
            "n_samples": int(report["n_samples"]),
            "successful_count": int(report["successful_count"]),
            "coexistence_count": int(report["coexistence_count"]),
            "successful_fraction": float(report["successful_fraction"]),
            "conditional_design_fraction": float(report["coexistence_fraction"]),
        }
        for report in reports
    ]
    fractions = np.asarray(
        [row["conditional_design_fraction"] for row in replicate_rows], dtype=float
    )
    return {
        "sigma": float(sigma),
        "samples_per_replicate": int(samples_per_replicate),
        "replicate_count": len(reports),
        "replicates": replicate_rows,
        "mean_conditional_design_fraction": float(np.mean(fractions)),
        "min_conditional_design_fraction": float(np.min(fractions)),
        "max_conditional_design_fraction": float(np.max(fractions)),
        "standard_deviation_across_designs": (
            float(np.std(fractions, ddof=1)) if len(fractions) > 1 else 0.0
        ),
        "interpretation_limit": (
            "Replicate-to-replicate design stability pilot only. The ranges are "
            "not a probability distribution, so these summaries are not "
            "biological confidence intervals."
        ),
    }


def spearman_global_sensitivity(
    rows: Sequence[Mapping[str, float]],
    parameter_names: Sequence[str],
    output_names: Sequence[str],
) -> dict:
    """Compute exploratory rank correlations for an ensemble.

    These are global monotonic associations, not variance-decomposition Sobol
    indices. Correlated or non-monotone effects require PRCC, Morris, or Sobol
    analysis with the corresponding sampling design.
    """
    output: dict[str, dict[str, dict[str, float]]] = {}
    for metric in output_names:
        output[metric] = {}
        y = np.asarray([row[metric] for row in rows], dtype=float)
        raw_pvalues = []
        for parameter in parameter_names:
            x = np.asarray([row[parameter] for row in rows], dtype=float)
            statistic = spearmanr(x, y, nan_policy="omit")
            pvalue = float(statistic.pvalue)
            raw_pvalues.append((parameter, pvalue))
            output[metric][parameter] = {
                "rho": float(statistic.statistic),
                "pvalue_raw": pvalue,
            }
        # Benjamini-Hochberg adjustment is reported only as an exploratory
        # multiplicity diagnostic for this deterministic screening design.
        ordered = sorted(raw_pvalues, key=lambda item: item[1])
        adjusted: dict[str, float] = {}
        running = 1.0
        count = len(ordered)
        for reverse_index in range(count - 1, -1, -1):
            parameter, pvalue = ordered[reverse_index]
            rank = reverse_index + 1
            running = min(running, pvalue * count / rank)
            adjusted[parameter] = float(min(running, 1.0))
        for parameter, pvalue in raw_pvalues:
            output[metric][parameter].update(
                {
                    # Compatibility key retained for existing table readers.
                    "pvalue": pvalue,
                    "qvalue_bh": adjusted[parameter],
                    "inference_scope": (
                        "exploratory marginal association in the sampled design"
                    ),
                }
            )
    return output


def information_from_sensitivity(
    sensitivity: np.ndarray,
    *,
    singular_value_tolerance: float = 1e-10,
    column_names: Sequence[str] | None = None,
    rank_tolerances: Sequence[float] = (1e-6, 1e-8, 1e-10, 1e-12),
) -> dict:
    """Summarize local synthetic sensitivity information without inversion.

    ``singular_value_tolerance`` is retained as a compatibility argument, but
    follows the historical implementation and is applied to eigenvalues of
    ``S.T @ S``. No inverse or pseudoinverse is interpreted as a parameter
    covariance. The returned ``correlation`` key is a deprecated alias for the
    cosine matrix of sensitivity columns, retained only for downstream readers
    of the previous schema.
    """
    matrix = np.asarray(sensitivity, dtype=float)
    if matrix.ndim != 2:
        raise ValueError("sensitivity must be a two-dimensional matrix")
    if singular_value_tolerance <= 0.0:
        raise ValueError("singular_value_tolerance must be positive")
    if column_names is not None and len(column_names) != matrix.shape[1]:
        raise ValueError("column_names must match the sensitivity column count")
    names = (
        [str(name) for name in column_names]
        if column_names is not None
        else [f"column_{index}" for index in range(matrix.shape[1])]
    )

    _, singular_values, right_vectors = np.linalg.svd(matrix, full_matrices=True)
    fim = matrix.T @ matrix
    eigenvalues = np.linalg.eigvalsh(fim)[::-1]
    largest = max(float(eigenvalues[0]), 0.0) if eigenvalues.size else 0.0
    threshold = singular_value_tolerance * max(largest, 1.0)
    rank = int(np.sum(eigenvalues > threshold))
    positive = eigenvalues[eigenvalues > threshold]
    identifiable_condition = (
        float(positive[0] / positive[-1]) if positive.size else float("inf")
    )
    condition = (
        identifiable_condition if rank == matrix.shape[1] else float("inf")
    )

    column_norms = np.linalg.norm(matrix, axis=0)
    denominator = np.outer(column_norms, column_norms)
    column_cosines = np.divide(
        fim,
        denominator,
        out=np.zeros_like(fim),
        where=denominator > 0.0,
    )
    for index, norm in enumerate(column_norms):
        column_cosines[index, index] = 1.0 if norm > 0.0 else 0.0

    rank_profile = []
    for tolerance in rank_tolerances:
        if tolerance <= 0.0:
            raise ValueError("rank tolerances must be positive")
        profile_threshold = float(tolerance) * max(largest, 1.0)
        rank_profile.append(
            {
                "relative_fim_eigenvalue_tolerance": float(tolerance),
                "absolute_fim_eigenvalue_threshold": profile_threshold,
                "rank": int(np.sum(eigenvalues > profile_threshold)),
            }
        )

    unresolved_vectors = right_vectors[rank:] if rank < matrix.shape[1] else np.empty(
        (0, matrix.shape[1]), dtype=float
    )

    def direction_record(vector: np.ndarray, index: int | None = None) -> dict:
        coefficients = {
            name: float(value) for name, value in zip(names, vector)
        }
        dominant = sorted(
            coefficients.items(), key=lambda item: abs(item[1]), reverse=True
        )[: min(5, len(coefficients))]
        output = {
            "coefficients": coefficients,
            "dominant_components": [
                {"parameter": name, "coefficient": value}
                for name, value in dominant
            ],
        }
        if index is not None:
            output["right_singular_vector_index"] = int(index)
        return output

    least_informed = (
        direction_record(right_vectors[-1], matrix.shape[1] - 1)
        if matrix.shape[1]
        else None
    )
    return {
        "analysis_type": "local synthetic sensitivity information",
        "fim": fim.tolist(),
        "eigenvalues": eigenvalues.tolist(),
        "singular_values": singular_values.tolist(),
        "rank": rank,
        "n_parameters": int(matrix.shape[1]),
        "condition_number": condition,
        "identifiable_subspace_condition_number": identifiable_condition,
        "relative_fim_eigenvalue_tolerance": float(singular_value_tolerance),
        "absolute_fim_eigenvalue_threshold": float(threshold),
        "rank_threshold_profile": rank_profile,
        "sensitivity_column_norms": column_norms.tolist(),
        "sensitivity_column_correlation": column_cosines.tolist(),
        "right_singular_vectors": right_vectors.tolist(),
        "least_informed_direction": least_informed,
        "unresolved_directions": [
            direction_record(vector, rank + offset)
            for offset, vector in enumerate(unresolved_vectors)
        ],
        "parameter_covariance_estimated": False,
        "parameter_correlation_estimated": False,
        "pseudoinverse_used": False,
        "interpretation_limit": (
            "The column cosine matrix describes similarity of local sensitivity "
            "signatures. It is not a parameter-estimate correlation matrix. "
            "Singular directions diagnose the chosen synthetic design only; "
            "structural and practical identifiability are not claimed."
        ),
        # Compatibility only: this now points to sensitivity-column cosines,
        # never to a pseudoinverse-derived covariance correlation.
        "correlation": column_cosines.tolist(),
        "correlation_schema_status": "deprecated alias",
        "correlation_replacement": "sensitivity_column_correlation",
        "correlation_semantics": (
            "cosine similarity between scaled sensitivity columns; not "
            "parameter covariance correlation"
        ),
    }


def _information_content_summary(report: Mapping[str, object]) -> dict[str, float | int]:
    eigenvalues = np.asarray(report["eigenvalues"], dtype=float)
    positive = eigenvalues[eigenvalues > 1e-12 * max(float(eigenvalues[0]), 1.0)]
    return {
        "rank": int(report["rank"]),
        "trace": float(np.sum(np.clip(eigenvalues, 0.0, np.inf))),
        "pseudo_log_determinant": float(np.sum(np.log(positive))) if positive.size else float("-inf"),
    }


def local_fisher_diagnostics(
    parameter_names: Sequence[str],
    *,
    sigma: float = 0.0,
    regime: str = "healthy",
    observable_names: Sequence[str] = (
        "V",
        "delta_pH",
        "G",
    ),
    noise_sd: Mapping[str, float] | None = None,
    relative_step: float = 0.01,
) -> dict:
    """Compute local cycle-mean sensitivity information for scalar-proxy outputs.

    Columns are sensitivities with respect to log-parameters. Rows are cycle
    summaries divided by user-specified measurement standard deviations. This
    is not practical identifiability without actual observations, a likelihood,
    and a sampling schedule; it diagnoses local information geometry only.
    """
    base = CircuitParameters()
    if noise_sd is None:
        noise_sd = {
            "V": 5.0,
            "delta_pH": 0.05,
            "G": 0.05,
        }

    def outputs(params: CircuitParameters) -> np.ndarray:
        model = MitochondrialCircuitModel(params, sigma=sigma)
        orbit = simulate_to_periodic_cycle(model, y0=model.get_initial_conditions(regime))
        observed = observe_cycle(orbit, observable_names, realizable_only=True)
        return np.asarray(
            [orbit.time_average(observed[name]) for name in observable_names],
            dtype=float,
        )

    sensitivity = np.empty((len(observable_names), len(parameter_names)), dtype=float)
    for column, name in enumerate(parameter_names):
        value = float(getattr(base, name))
        if value == 0.0:
            raise ValueError(f"Log-parameter sensitivity is undefined for zero parameter {name}")
        plus = replace(base, **{name: value * (1.0 + relative_step)})
        minus = replace(base, **{name: value * (1.0 - relative_step)})
        derivative_log = (outputs(plus) - outputs(minus)) / (2.0 * relative_step)
        sensitivity[:, column] = derivative_log / np.asarray(
            [noise_sd[observable] for observable in observable_names], dtype=float
        )
    diagnostics = information_from_sensitivity(
        sensitivity, column_names=parameter_names
    )
    diagnostics.update(
        {
            "sigma": float(sigma),
            "regime": regime,
            "parameter_names": list(parameter_names),
            "observable_names": list(observable_names),
            "observation_operator": experimental_observation_operator(),
            "noise_sd": dict(noise_sd),
            "relative_step": relative_step,
            "scaled_sensitivity": sensitivity.tolist(),
            "interpretation_limit": (
                "Cycle means are an intentionally low-information design and may "
                "be rank deficient. This is local information geometry under "
                "assumed summary-level noise, not a data-based practical-"
                "identifiability result. rho and W are not directly observed."
            ),
        }
    )
    return diagnostics


def local_sensitivity_information_diagnostics(*args, **kwargs) -> dict:
    """Primary name for cycle-mean local synthetic information diagnostics."""
    report = local_fisher_diagnostics(*args, **kwargs)
    report["legacy_function_name"] = "local_fisher_diagnostics"
    report["legacy_function_status"] = "deprecated alias retained for compatibility"
    return report


def _ar1_correlation(size: int, coefficient: float) -> np.ndarray:
    """Return a positive-definite AR(1) temporal correlation matrix."""
    if size < 1:
        raise ValueError("size must be positive")
    if not 0.0 <= coefficient < 1.0:
        raise ValueError("AR(1) coefficient must lie in [0, 1)")
    indices = np.arange(size)
    return np.power(float(coefficient), np.abs(indices[:, None] - indices[None, :]))


def _whiten_phase_blocks(
    raw_sensitivity: np.ndarray,
    observable_names: Sequence[str],
    phase_count: int,
    noise_sd: Mapping[str, float],
    temporal_correlation: float,
) -> np.ndarray:
    """Whiten phase blocks under independent cross-output AR(1) errors."""
    raw = np.asarray(raw_sensitivity, dtype=float)
    expected_rows = len(observable_names) * phase_count
    if raw.shape[0] != expected_rows:
        raise ValueError(
            f"Expected {expected_rows} phase rows, received {raw.shape[0]}"
        )
    correlation = _ar1_correlation(phase_count, temporal_correlation)
    whitened = []
    for index, observable in enumerate(observable_names):
        block = raw[index * phase_count : (index + 1) * phase_count]
        covariance = float(noise_sd[observable]) ** 2 * correlation
        cholesky = np.linalg.cholesky(covariance)
        whitened.append(np.linalg.solve(cholesky, block))
    return np.vstack(whitened)


def _equal_budget_mean_sensitivity(
    raw_mean_sensitivity: np.ndarray,
    observable_names: Sequence[str],
    phase_count: int,
    noise_sd: Mapping[str, float],
    temporal_correlation: float,
) -> tuple[np.ndarray, dict[str, float]]:
    """Scale cycle means as averages of the same number of acquisitions."""
    raw = np.asarray(raw_mean_sensitivity, dtype=float)
    correlation = _ar1_correlation(phase_count, temporal_correlation)
    ones = np.ones(phase_count, dtype=float)
    effective_noise = {
        observable: float(noise_sd[observable])
        * float(np.sqrt(ones @ correlation @ ones))
        / phase_count
        for observable in observable_names
    }
    scaled = raw / np.asarray(
        [effective_noise[observable] for observable in observable_names],
        dtype=float,
    )[:, None]
    return scaled, effective_noise


def phase_resolved_information_diagnostics(
    parameter_names: Sequence[str],
    *,
    sigma: float = 0.0,
    regime: str = "healthy",
    observable_names: Sequence[str] = (
        "V",
        "delta_pH",
        "G",
    ),
    phase_count: int = 12,
    noise_sd: Mapping[str, float] | None = None,
    relative_step: float = 0.01,
    temporal_correlations: Sequence[float] = (0.0, 0.4, 0.8),
    rank_tolerances: Sequence[float] = (1e-6, 1e-8, 1e-10, 1e-12),
) -> dict:
    """Compare prospective phase-resolved and cycle-mean sensitivity information.

    The primary design directly observes only calibrated ``V``, physical
    ``delta_pH``, and preregistered morphology score ``G``. ``rho`` and ``W``
    are excluded. The equal-budget comparison treats a cycle mean as the
    average of the same number of acquisitions used by the phase-resolved
    trajectory. AR(1) scenarios expose the effect of temporal error correlation.
    All outputs remain local and synthetic; they are not an identifiability or
    parameter-estimation claim.
    """
    if phase_count < 2:
        raise ValueError("phase_count must be at least two")
    if relative_step <= 0.0 or relative_step >= 1.0:
        raise ValueError("relative_step must lie in (0, 1)")
    canonical = [_OBSERVABLE_ALIASES.get(name, name) for name in observable_names]
    if any(name not in {"V", "delta_pH", "G"} for name in canonical):
        raise ValueError(
            "The prospective scalar-proxy information design permits only "
            "observables V, delta_pH, and G; derived P/h add no independent "
            "channel and rho/W are latent."
        )
    base = CircuitParameters()
    if noise_sd is None:
        noise_sd = {
            "V": 5.0,  # mV
            "delta_pH": 0.05,  # physical pH unit
            "G": 0.05,
        }
    missing = [name for name in observable_names if name not in noise_sd]
    if missing:
        raise ValueError(f"Missing noise standard deviations for {missing}")

    period = float(base.cell_cycle_period)
    phase_t = np.linspace(0.0, period, phase_count + 1)
    measurement_labels = [
        f"{observable}@phase_{phase_index}/{phase_count}"
        for observable in observable_names
        for phase_index in range(phase_count)
    ]
    perturbation_diagnostics: list[dict] = []

    def outputs(
        params: CircuitParameters,
        *,
        parameter_name: str,
        direction: str,
    ) -> tuple[np.ndarray, np.ndarray]:
        model = MitochondrialCircuitModel(params, sigma=sigma)
        orbit = simulate_to_periodic_cycle(
            model,
            y0=model.get_initial_conditions(regime),
            t_eval=phase_t,
        )
        # The endpoint duplicates phase zero on a closed orbit and is excluded.
        observed = observe_cycle(orbit, observable_names, realizable_only=True)
        phase_vector = np.concatenate(
            [np.asarray(observed[name][:-1], dtype=float) for name in observable_names]
        )
        mean_vector = np.asarray(
            [orbit.time_average(observed[name]) for name in observable_names],
            dtype=float,
        )
        summary = orbit.cycle_summary()
        perturbation_diagnostics.append(
            {
                "parameter": parameter_name,
                "direction": direction,
                "cycles_to_close": int(summary["cycles_to_close"]),
                "endpoint_closure_error": float(summary["closure_error"]),
                "trajectory_closure_error": float(
                    summary["trajectory_closure_error"]
                ),
                "pump_saturation_any_fraction": float(
                    summary["pump_saturation_any_fraction"]
                ),
                "pump_saturation_high_fraction": float(
                    summary["pump_saturation_high_fraction"]
                ),
                "phase_W": float(orbit.override[0]),
                "phase_rho": float(orbit.rho[0]),
            }
        )
        return phase_vector, mean_vector

    raw_phase_sensitivity = np.empty(
        (len(measurement_labels), len(parameter_names)), dtype=float
    )
    raw_mean_sensitivity = np.empty(
        (len(observable_names), len(parameter_names)), dtype=float
    )
    for column, name in enumerate(parameter_names):
        value = float(getattr(base, name))
        if value == 0.0:
            raise ValueError(f"Log-parameter sensitivity is undefined for zero parameter {name}")
        plus = replace(base, **{name: value * (1.0 + relative_step)})
        minus = replace(base, **{name: value * (1.0 - relative_step)})
        phase_plus, mean_plus = outputs(
            plus, parameter_name=name, direction="plus"
        )
        phase_minus, mean_minus = outputs(
            minus, parameter_name=name, direction="minus"
        )
        raw_phase_sensitivity[:, column] = (
            phase_plus - phase_minus
        ) / (2.0 * relative_step)
        raw_mean_sensitivity[:, column] = (
            mean_plus - mean_minus
        ) / (2.0 * relative_step)

    phase_sensitivity = _whiten_phase_blocks(
        raw_phase_sensitivity,
        observable_names,
        phase_count,
        noise_sd,
        0.0,
    )
    single_mean_sensitivity = raw_mean_sensitivity / np.asarray(
        [noise_sd[observable] for observable in observable_names], dtype=float
    )[:, None]
    equal_budget_mean_sensitivity, equal_budget_noise = (
        _equal_budget_mean_sensitivity(
            raw_mean_sensitivity,
            observable_names,
            phase_count,
            noise_sd,
            0.0,
        )
    )

    phase_report = information_from_sensitivity(
        phase_sensitivity,
        column_names=parameter_names,
        rank_tolerances=rank_tolerances,
    )
    mean_report = information_from_sensitivity(
        single_mean_sensitivity,
        column_names=parameter_names,
        rank_tolerances=rank_tolerances,
    )
    equal_budget_mean_report = information_from_sensitivity(
        equal_budget_mean_sensitivity,
        column_names=parameter_names,
        rank_tolerances=rank_tolerances,
    )
    phase_content = _information_content_summary(phase_report)
    mean_content = _information_content_summary(mean_report)
    equal_budget_mean_content = _information_content_summary(
        equal_budget_mean_report
    )

    correlation_scenarios = {}
    for coefficient in temporal_correlations:
        whitened_phase = _whiten_phase_blocks(
            raw_phase_sensitivity,
            observable_names,
            phase_count,
            noise_sd,
            float(coefficient),
        )
        scaled_means, effective_noise = _equal_budget_mean_sensitivity(
            raw_mean_sensitivity,
            observable_names,
            phase_count,
            noise_sd,
            float(coefficient),
        )
        phase_scenario = information_from_sensitivity(
            whitened_phase,
            column_names=parameter_names,
            rank_tolerances=rank_tolerances,
        )
        mean_scenario = information_from_sensitivity(
            scaled_means,
            column_names=parameter_names,
            rank_tolerances=rank_tolerances,
        )
        key = f"ar1_{float(coefficient):.2f}"
        correlation_scenarios[key] = {
            "temporal_correlation": float(coefficient),
            "phase_resolved": {
                **phase_scenario,
                "scaled_sensitivity": whitened_phase.tolist(),
            },
            "equal_budget_cycle_means": {
                **mean_scenario,
                "scaled_sensitivity": scaled_means.tolist(),
            },
            "equal_budget_mean_noise_sd": effective_noise,
            "rank_gain_at_equal_budget": int(
                phase_scenario["rank"] - mean_scenario["rank"]
            ),
        }

    high_saturation = [
        row["pump_saturation_any_fraction"] for row in perturbation_diagnostics
    ]
    return {
        "schema_version": "local-synthetic-information-v2",
        "analysis_type": "local synthetic sensitivity information",
        "sigma": float(sigma),
        "regime": regime,
        "parameter_names": list(parameter_names),
        "observable_names": list(observable_names),
        "observation_operator": experimental_observation_operator(),
        "phase_count": phase_count,
        "phase_times_h": phase_t[:-1].tolist(),
        "noise_sd": {name: float(noise_sd[name]) for name in observable_names},
        "relative_step": relative_step,
        "phase_resolved": {
            **phase_report,
            "content": phase_content,
            "measurement_labels": measurement_labels,
            "scaled_sensitivity": phase_sensitivity.tolist(),
            "raw_log_parameter_sensitivity": raw_phase_sensitivity.tolist(),
        },
        "cycle_means": {
            **mean_report,
            "content": mean_content,
            "measurement_labels": [f"{name}_mean" for name in observable_names],
            "scaled_sensitivity": single_mean_sensitivity.tolist(),
            "raw_log_parameter_sensitivity": raw_mean_sensitivity.tolist(),
        },
        "equal_budget_cycle_means": {
            **equal_budget_mean_report,
            "content": equal_budget_mean_content,
            "measurement_budget_per_observable": int(phase_count),
            "effective_noise_sd": equal_budget_noise,
            "scaled_sensitivity": equal_budget_mean_sensitivity.tolist(),
        },
        "equal_budget_comparison": {
            "phase_resolved_acquisitions_per_observable": int(phase_count),
            "cycle_mean_acquisitions_per_observable": int(phase_count),
            "phase_resolved_rank": int(phase_report["rank"]),
            "cycle_mean_rank": int(equal_budget_mean_report["rank"]),
            "rank_gain": int(
                phase_report["rank"] - equal_budget_mean_report["rank"]
            ),
            "noise_model": "independent Gaussian errors for the primary comparison",
        },
        "temporal_error_correlation_scenarios": correlation_scenarios,
        "perturbation_diagnostics": perturbation_diagnostics,
        "perturbed_active_set_summary": {
            "minimum_pump_saturation_any_fraction": float(np.min(high_saturation)),
            "maximum_pump_saturation_any_fraction": float(np.max(high_saturation)),
            "all_perturbations_closed": bool(
                all(
                    row["endpoint_closure_error"] < 1.0
                    and row["trajectory_closure_error"] < 1.0
                    for row in perturbation_diagnostics
                )
            ),
        },
        "rank_gain": int(phase_content["rank"] - mean_content["rank"]),
        "interpretation_limit": (
            "Local synthetic comparison under declared observation and error "
            "models. It does not establish structural or practical "
            "identifiability, parameter uncertainty, or empirical validity. "
            "rho and W are excluded from direct observation; P and h are derived "
            "from V and delta_pH and add no independent channel."
        ),
    }


def phase_resolved_fisher_diagnostics(*args, **kwargs) -> dict:
    """Deprecated compatibility alias for sensitivity-information diagnostics."""
    report = phase_resolved_information_diagnostics(*args, **kwargs)
    report["legacy_function_name"] = "phase_resolved_fisher_diagnostics"
    report["legacy_function_status"] = "deprecated alias"
    return report


def finite_difference_information_sensitivity(
    parameter_names: Sequence[str],
    *,
    steps: Sequence[float] = (0.005, 0.01, 0.02),
    sigma: float = 0.0,
    regime: str = "healthy",
    observable_names: Sequence[str] = ("V", "delta_pH", "G"),
    phase_count: int = 12,
    temporal_correlations: Sequence[float] = (0.0, 0.4, 0.8),
    rank_tolerances: Sequence[float] = (1e-6, 1e-8, 1e-10, 1e-12),
) -> dict:
    """Recompute the prospective scalar-proxy design over step sizes."""
    if not steps:
        raise ValueError("At least one finite-difference step is required")
    reports = {}
    for step in steps:
        report = phase_resolved_information_diagnostics(
            parameter_names,
            sigma=sigma,
            regime=regime,
            observable_names=observable_names,
            phase_count=phase_count,
            relative_step=float(step),
            temporal_correlations=temporal_correlations,
            rank_tolerances=rank_tolerances,
        )
        reports[f"{float(step):.6g}"] = report
    reference_key = min(reports, key=lambda key: abs(float(key) - 0.01))
    reference = np.asarray(
        reports[reference_key]["phase_resolved"]["scaled_sensitivity"], dtype=float
    )
    summary = []
    for key, report in reports.items():
        sensitivity = np.asarray(
            report["phase_resolved"]["scaled_sensitivity"], dtype=float
        )
        denominator = max(float(np.linalg.norm(reference)), 1e-15)
        summary.append(
            {
                "relative_step": float(key),
                "phase_resolved_rank": int(report["phase_resolved"]["rank"]),
                "equal_budget_cycle_mean_rank": int(
                    report["equal_budget_cycle_means"]["rank"]
                ),
                "relative_sensitivity_change_from_reference": float(
                    np.linalg.norm(sensitivity - reference) / denominator
                ),
                "rank_threshold_profile": report["phase_resolved"][
                    "rank_threshold_profile"
                ],
            }
        )
    return {
        "analysis_type": "finite-difference and rank-threshold sensitivity",
        "reference_step": float(reference_key),
        "summary": summary,
        "reports": reports,
        "interpretation_limit": (
            "Numerical stability of one local synthetic observation design; not "
            "structural or practical identifiability."
        ),
    }


def _json_safe(value):
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.generic):
        return _json_safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode",
        choices=(
            "floquet",
            "continuation",
            "pseudo-arclength",
            "basin",
            "robustness",
            "information",
            "information-phase",
            "fisher",
            "fisher-phase",
        ),
    )
    parser.add_argument("--sigma", type=float, default=0.0)
    parser.add_argument("--first-sigma", type=float, default=0.40)
    parser.add_argument("--second-sigma", type=float, default=0.50)
    parser.add_argument("--regime", choices=("healthy", "high_override"), default="healthy")
    parser.add_argument("--steps", type=int, default=40)
    parser.add_argument("--with-stability", action="store_true")
    parser.add_argument("--stability-stride", type=int, default=1)
    parser.add_argument("--corrector-jacobian", choices=("2-point", "shooting"), default="2-point")
    parser.add_argument("--map-rtol", type=float, default=2e-7)
    parser.add_argument("--map-atol", type=float, default=1e-9)
    parser.add_argument("--map-max-step", type=float, default=0.25)
    parser.add_argument("--samples", type=int, default=64)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    if args.mode == "floquet":
        result = asdict(floquet_analysis(MitochondrialCircuitModel(sigma=args.sigma)))
    elif args.mode == "continuation":
        result = adaptive_bidirectional_continuation()
    elif args.mode == "pseudo-arclength":
        result = pseudo_arclength_current_model(
            args.first_sigma,
            args.second_sigma,
            regime=args.regime,
            n_steps=args.steps,
            compute_stability=args.with_stability,
            stability_stride=args.stability_stride,
            corrector_jacobian=args.corrector_jacobian,
            map_rtol=args.map_rtol,
            map_atol=args.map_atol,
            map_max_step=args.map_max_step,
        )
    elif args.mode == "basin":
        result = basin_map(args.sigma if args.sigma else 0.2)
    elif args.mode == "robustness":
        result = robustness_ensemble(sigma=args.sigma if args.sigma else 0.2, n_samples=args.samples)
    elif args.mode in {"information", "fisher"}:
        result = local_sensitivity_information_diagnostics(
            (
                "override_self_feedback",
                "override_width",
                "override_threshold",
                "override_stress_gain",
                "tau_override",
            ),
            sigma=args.sigma,
        )
    else:
        result = phase_resolved_information_diagnostics(
            (
                "override_self_feedback",
                "override_width",
                "override_threshold",
                "override_stress_gain",
                "tau_override",
            ),
            sigma=args.sigma,
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(_json_safe(result), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
