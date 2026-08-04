"""Observation equations for the reduced mitochondrial electrochemical model.

The dynamical model produces electrochemical states and normalized flux
equivalents.  This module keeps those quantities distinct from experimental
measurements.  Every conversion to fluorescence or oxygen-consumption units
therefore requires an experiment-specific calibration.

The equations are deliberately minimal.  They are suitable for synthetic
design and for declaring the observation contract, but they do not replace
the full probe-compartmentation model required for absolute TMRM/TMRE
calibration.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class OxygenObservationCalibration:
    """Calibration linking a normalized ETC source to corrected OCR.

    ``proton_flux_reference`` carries the physical proton-flux units assigned
    to one normalized model unit. ``protons_per_o2`` is an effective
    experiment-specific H+/O2 stoichiometry.  It must be reported together
    with substrate and coupling conditions.
    """

    nonmitochondrial_ocr: float
    proton_flux_reference: float
    protons_per_o2: float
    mitochondrial_mass_scale: float = 1.0

    def validate(self) -> None:
        if self.proton_flux_reference <= 0:
            raise ValueError("proton_flux_reference must be positive.")
        if self.protons_per_o2 <= 0:
            raise ValueError("protons_per_o2 must be positive.")
        if self.mitochondrial_mass_scale <= 0:
            raise ValueError("mitochondrial_mass_scale must be positive.")


@dataclass(frozen=True)
class RatiometricPHCalibration:
    """Four-parameter calibration for a ratiometric pH reporter."""

    ratio_min: float
    ratio_max: float
    pka: float
    hill_coefficient: float = 1.0

    def validate(self) -> None:
        if not self.ratio_max > self.ratio_min:
            raise ValueError("ratio_max must exceed ratio_min.")
        if self.hill_coefficient <= 0:
            raise ValueError("hill_coefficient must be positive.")


def tmrm_equilibrium_ratio(
    delta_psi_v: np.ndarray | float,
    reference_delta_psi_v: float,
    *,
    temperature_k: float = 310.0,
    gas_constant_j_per_mol_k: float = 8.314462618,
    faraday_c_per_mol: float = 96485.33212,
) -> np.ndarray | float:
    """Return the reduced Nernst equilibrium ratio relative to a reference.

    The function describes only the potential-dependent concentration ratio
    of a monovalent cation in the non-quench regime. Absolute fluorescence
    additionally depends on plasma-membrane potential, compartment volumes,
    probe binding, background, redistribution kinetics, and mitochondrial
    mass.
    """

    if temperature_k <= 0:
        raise ValueError("temperature_k must be positive.")
    exponent = (
        faraday_c_per_mol
        * (np.asarray(delta_psi_v) - reference_delta_psi_v)
        / (gas_constant_j_per_mol_k * temperature_k)
    )
    value = np.exp(exponent)
    return float(value) if np.ndim(value) == 0 else value


def dye_redistribution_derivative(
    measured_concentration: np.ndarray | float,
    equilibrium_concentration: np.ndarray | float,
    redistribution_time: float,
) -> np.ndarray | float:
    """First-order probe redistribution, separate from plant dynamics."""

    if redistribution_time <= 0:
        raise ValueError("redistribution_time must be positive.")
    value = (
        np.asarray(equilibrium_concentration)
        - np.asarray(measured_concentration)
    ) / redistribution_time
    return float(value) if np.ndim(value) == 0 else value


def ph_reporter_ratio(
    ph: np.ndarray | float,
    calibration: RatiometricPHCalibration,
) -> np.ndarray | float:
    """Map compartmental pH to a calibrated ratiometric-reporter signal."""

    calibration.validate()
    denominator = 1.0 + 10.0 ** (
        calibration.hill_coefficient * (calibration.pka - np.asarray(ph))
    )
    value = calibration.ratio_min + (
        calibration.ratio_max - calibration.ratio_min
    ) / denominator
    return float(value) if np.ndim(value) == 0 else value


def ph_from_reporter_ratio(
    ratio: np.ndarray | float,
    calibration: RatiometricPHCalibration,
) -> np.ndarray | float:
    """Invert :func:`ph_reporter_ratio` inside the calibrated signal range."""

    calibration.validate()
    ratio_array = np.asarray(ratio)
    if np.any(ratio_array <= calibration.ratio_min) or np.any(
        ratio_array >= calibration.ratio_max
    ):
        raise ValueError("ratio must lie strictly inside the calibrated range.")
    value = calibration.pka + np.log10(
        (ratio_array - calibration.ratio_min)
        / (calibration.ratio_max - ratio_array)
    ) / calibration.hill_coefficient
    return float(value) if np.ndim(value) == 0 else value


def corrected_ocr_observation(
    pump_flux_equivalent: np.ndarray | float,
    calibration: OxygenObservationCalibration,
) -> np.ndarray | float:
    """Map the modeled ETC proton-source equivalent to corrected OCR.

    The returned units are those of ``nonmitochondrial_ocr`` and
    ``proton_flux_reference / protons_per_o2``. The equation is

    ``OCR = OCR_nonmito + M_mito * J_H,0 * j_pump / nu_H/O2``.

    It is an observation equation, not an identity between respiration and
    ATP synthesis.
    """

    calibration.validate()
    pump = np.asarray(pump_flux_equivalent)
    if np.any(pump < 0):
        raise ValueError("pump_flux_equivalent must be non-negative.")
    value = calibration.nonmitochondrial_ocr + (
        calibration.mitochondrial_mass_scale
        * calibration.proton_flux_reference
        * pump
        / calibration.protons_per_o2
    )
    return float(value) if np.ndim(value) == 0 else value


def proton_motive_force_variance(
    variance_delta_psi_v2: np.ndarray | float,
    variance_delta_ph2: np.ndarray | float,
    covariance_delta_psi_ph: np.ndarray | float,
    z_t_v_per_ph: float,
) -> np.ndarray | float:
    """Propagate paired measurement uncertainty into derived PMF variance."""

    if z_t_v_per_ph <= 0:
        raise ValueError("z_t_v_per_ph must be positive.")
    variance = (
        np.asarray(variance_delta_psi_v2)
        + z_t_v_per_ph**2 * np.asarray(variance_delta_ph2)
        + 2.0 * z_t_v_per_ph * np.asarray(covariance_delta_psi_ph)
    )
    if np.any(variance < -1e-15):
        raise ValueError("The supplied covariance implies a negative variance.")
    value = np.maximum(variance, 0.0)
    return float(value) if np.ndim(value) == 0 else value
