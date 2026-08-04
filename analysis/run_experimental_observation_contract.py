"""Write the observation contract for the reduced electrochemical model.

The artifact generated here is declarative: it records how latent model
quantities could be linked to calibrated measurements without pretending that
raw fluorescence or oxygen-consumption signals are direct model states.
"""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "artifacts" / "experimental_observation_operator.json"


def build_contract() -> dict[str, object]:
    """Return the manuscript-aligned experimental observation contract."""

    return {
        "schema_version": "reduced-electrochemical-observation-contract-v1",
        "model": "minimal-electrochemical-hysteresis-v0.2",
        "provenance": {
            "generator": "analysis/run_experimental_observation_contract.py",
            "implementation": "src/experimental_observation.py",
            "status": (
                "prospective calibration contract; no primary experimental data fitted"
            ),
        },
        "model_coordinates": {
            "delta_psi_m": {
                "definition": "abs(psi_matrix - psi_IMS)",
                "units": "V",
                "status": "continuous plant state",
            },
            "delta_pH": {
                "definition": "pH_matrix - pH_IMS",
                "units": "pH unit",
                "status": "continuous plant state",
            },
            "delta_p": {
                "definition": "delta_psi_m + Z_T * delta_pH",
                "units": "V",
                "status": "derived quantity; not an independent measurement channel",
            },
            "q": {
                "definition": "binary command for the modeled ETC proton-source term",
                "units": "dimensionless",
                "status": "latent relay state; not a molecular species or direct biomarker",
            },
            "j_pump": {
                "definition": (
                    "[b0 + (1-b0)*q*(1+k_c*s_c)]"
                    "*[1-delta_p/delta_p_rev]_+"
                ),
                "units": "dimensionless",
                "status": (
                    "model flux equivalent; not calibrated current or molar proton flux"
                ),
            },
        },
        "fixed_model_constants": {
            "basal_pump_fraction": {
                "symbol": "b0",
                "value": 0.05,
                "status": (
                    "fixed structural convention; not one of the seven adjustable "
                    "fast-model parameters"
                ),
            }
        },
        "observation_equations": {
            "membrane_potential": {
                "reduced_equation": (
                    "C_m,eq/C_c = K_b * exp(F * delta_psi_m / (R*T)); "
                    "tau_dye*dC_m/dt = C_m,eq - C_m"
                ),
                "implementation": [
                    "tmrm_equilibrium_ratio",
                    "dye_redistribution_derivative",
                ],
                "required_calibration": [
                    "plasma-membrane potential",
                    "cytosolic and mitochondrial compartment volumes",
                    "probe binding/activity coefficient",
                    "mitochondrial mass or volume",
                    "optical background and bleaching",
                    "probe redistribution time",
                    "non-quench operating range",
                ],
                "scope": (
                    "The reduced Nernst term is insufficient for absolute "
                    "TMRM/TMRE calibration by itself."
                ),
                "reference_doi": "10.1113/jphysiol.2012.228387",
            },
            "compartmental_pH": {
                "reduced_equation": (
                    "R(pH)=R_min+(R_max-R_min)/"
                    "(1+10^[n_H*(pKa-pH)])"
                ),
                "implementation": [
                    "ph_reporter_ratio",
                    "ph_from_reporter_ratio",
                ],
                "required_calibration": [
                    "separate matrix and intermembrane-space reporter calibration",
                    "reporter dynamic range and pKa",
                    "bleaching and expression controls",
                    "time alignment between compartments",
                ],
                "scope": (
                    "Cytosolic pH is not automatically an intermembrane-space "
                    "measurement and requires protocol-specific justification."
                ),
                "reference_dois": [
                    "10.1074/jbc.M306766200",
                    "10.1016/j.bbrc.2004.11.105",
                ],
            },
            "corrected_ocr": {
                "reduced_equation": (
                    "OCR = OCR_nonmito + M_mito*J_H,0*j_pump/nu_H_per_O2"
                ),
                "implementation": ["corrected_ocr_observation"],
                "required_calibration": [
                    "oxygen-diffusion correction",
                    "nonmitochondrial OCR subtraction",
                    "mitochondrial mass normalization",
                    "substrate and coupling conditions",
                    "experiment-specific effective H+/O2 scale",
                ],
                "scope": (
                    "The fixed q=0 basal mitochondrial source fraction is already "
                    "inside j_pump; the observation equation adds no second basal "
                    "mitochondrial term. OCR_nonmito is the independently measured "
                    "nonmitochondrial offset. Corrected OCR is not identical to q, "
                    "ATP synthesis, or respiratory capacity."
                ),
                "reference_dois": [
                    "10.1021/ac900881z",
                    "10.1074/jbc.M116.774471",
                ],
            },
            "derived_pmf_uncertainty": {
                "equation": (
                    "Var(delta_p)=Var(delta_psi_m)+Z_T^2*Var(delta_pH)"
                    "+2*Z_T*Cov(delta_psi_m,delta_pH)"
                ),
                "implementation": ["proton_motive_force_variance"],
                "scope": (
                    "Paired calibration covariance must be propagated because "
                    "delta_p is computed from the two measured components."
                ),
            },
        },
        "imposed_scenario_inputs": {
            "s_c": {
                "status": "prescribed normalized ETC-source-gain factor",
                "experimental_requirement": (
                    "replace with an independently estimated phase-aligned "
                    "source-capacity covariate"
                ),
            },
            "D_c": {
                "status": "prescribed normalized ATP-linked proton-return-load factor",
                "experimental_requirement": (
                    "replace with an independently estimated phase-aligned load "
                    "covariate"
                ),
            },
        },
        "excluded_direct_observations": [
            "q",
            "j_pump",
            "s_c",
            "D_c",
            "delta_p",
        ],
        "claim_boundary": (
            "This artifact defines prospective observation equations and calibration "
            "requirements. It contains no empirical calibration, fitted biological "
            "parameter, or validation dataset."
        ),
    }


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        json.dumps(build_contract(), indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
