"""Biophysical mitochondrial protonic--geometry control model.

The periodically forced model has five integrated states::

    x = [V, delta_pH, G, rho, W]

``V`` is the positive magnitude of the inner-membrane electrical potential
(``V = -(psi_matrix - psi_out)``) in mV. ``delta_pH`` is the physical,
dimensionless matrix-minus-outside pH difference.  At temperature ``T`` its
voltage-equivalent chemical contribution is

    H = gamma_T * delta_pH,
    gamma_T = 1000 * 2.303 * R * T / F  [mV per pH unit].

The positive magnitude of proton-motive force is ``delta_p = V + H``.  Because
the signed quantities are ``delta_p_signed = -delta_p`` and ``DeltaPsi = -V``,
the article ratio ``h = delta_p_signed / DeltaPsi`` is implemented as the
descriptive PMF-to-voltage magnitude ratio ``delta_p / V``.  It is not physical power
or an independently measured capacity.  A separate tracking ratio
``protonic_head = delta_p / delta_p_setpoint`` is used by the controller.

V and delta_pH share one effective proton-flux balance. Geometry has explicitly separated hypothetical
links to relative inner-membrane area, matrix volume, cristae/complex density,
and leak density.  These links are seed assumptions for sensitivity analysis,
not established universal biology.  The selector state W acts directly only
on pump authority; geometry, damage and allocation changes follow through the
plant rather than through duplicated W penalties.

Fluxes are coarse-grained voltage-rate equivalents (mV h^-1), not calibrated
molecular currents.  The model enforces neither full substrate/redox balance
nor entropy production and must be described as a reduced biophysical control
model rather than a complete thermodynamic model.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Dict, Mapping, Optional, Protocol

import numpy as np


@dataclass(frozen=True)
class DisturbanceInputs:
    """Experiment-facing decomposition of the legacy composite coordinate.

    Every entry is a non-negative normalized intervention coordinate.  The
    published one-dimensional continuation is recovered exactly when all five
    entries equal ``sigma``.  Keeping the axes separate makes it possible to
    test respiratory availability, proton leak and injury independently
    without pretending that the legacy ``sigma`` is a biological dose.
    """

    respiratory_loss: float = 0.0
    proton_leak: float = 0.0
    impairment: float = 0.0
    selector_bias: float = 0.0
    gain_schedule: float = 0.0

    @classmethod
    def from_composite(cls, sigma: float) -> "DisturbanceInputs":
        value = float(np.clip(sigma, 0.0, 2.0))
        return cls(value, value, value, value, value)

    def clipped(self) -> "DisturbanceInputs":
        values = [float(np.clip(value, 0.0, 2.0)) for value in asdict(self).values()]
        return DisturbanceInputs(*values)

    def to_dict(self) -> Dict[str, float]:
        return {
            key: float(value)
            for key, value in asdict(self).items()
        }


@dataclass(frozen=True)
class CircuitParameters:
    """Parameters, units and seed values for the five-state flux model."""

    # Physical constants and readout guards.
    temperature_K: float = 310.15
    gas_constant_J_per_mol_K: float = 8.314462618
    faraday_C_per_mol: float = 96485.33212
    epsilon_mV: float = 1e-6
    epsilon_flux_rate: float = 1e-12  # mV h^-1; readout-only zero guard

    # Periodic cell-cycle program (hours).
    cell_cycle_period: float = 24.0
    cell_cycle_phase_shift: float = 0.0

    # State bounds. delta_pH is a physical pH difference, not mV-equivalent.
    psi_max: float = 220.0
    pH_max: float = 1.20
    geometry_min: float = 0.15
    geometry_max: float = 1.35
    damage_max: float = 1.50

    # Low-stress reference seeds.
    psi_0: float = 160.0
    pH_0: float = 0.3574
    geometry_0: float = 0.82
    damage_0: float = 0.0677
    override_0: float = 0.005

    # Geometry-reference and protonic controller.
    geometry_reference: float = 0.82
    delta_p_base: float = 182.0
    delta_p_min: float = 120.0
    delta_p_max: float = 210.0
    geometry_to_proton_gain: float = 52.0  # mV per geometry unit
    respiration_feedforward: float = 4.0  # mV
    pump_feedforward: float = 0.60
    pump_cycle_feedforward: float = 0.08
    proton_gain: float = 2.25
    proton_gain_stress: float = 0.28
    proton_gain_damage: float = 0.40
    override_authority_loss: float = 0.80

    # Effective proton-current-density model (mV h^-1 after scaling).
    pump_rate_max: float = 1060.0
    pump_stall_potential: float = 220.0
    atp_return_rate_max: float = 120.0
    atp_half_activation_mV: float = 60.0
    atp_hill_coefficient: float = 2.0
    atp_demand_baseline: float = 0.35
    atp_demand_cycle_gain: float = 0.50
    proton_leak_rate: float = 0.18  # h^-1
    proton_leak_damage_gain: float = 0.25
    proton_leak_stress_gain: float = 0.10
    counterion_conductance: float = 0.0716  # h^-1
    counterion_reversal_mV: float = 0.0
    chemical_partition: float = 0.20
    chemical_exchange_rate: float = 0.105  # h^-1
    chemical_environment_mV: float = 0.0
    redox_damage_gain: float = 0.32
    redox_stress_gain: float = 0.10

    # Hypothesized geometry-to-physics maps.  Each is varied through zero in
    # robustness analyses because network morphology is not cristae area.
    geometry_area_gain: float = 0.20
    geometry_volume_gain: float = 0.08
    geometry_cristae_gain: float = 0.18
    geometry_leak_gain: float = 0.28
    geometry_factor_min: float = 0.50
    geometry_factor_max: float = 2.00

    # Slow geometry target: energetic components influence morphology, while
    # phase supplies a stress-independent requested trajectory.
    tau_geometry: float = 6.0
    geometry_pmf_gain: float = 0.22
    geometry_chemical_fraction_gain: float = 0.40
    geometry_damage_loss: float = 0.12
    chemical_fraction_reference: float = 0.12

    # Slow impairment/damage state.
    tau_damage: float = 30.0
    damage_baseline: float = 0.045
    damage_stress_gain: float = 0.095
    damage_proton_deficit_gain: float = 0.18
    damage_fragmentation_gain: float = 0.05

    # Selective override. alpha_W/(4*w)>1 is only a scalar-loop screening
    # condition, not a proof of periodic-orbit bistability.
    tau_override: float = 8.0
    override_stress_gain: float = 0.70
    override_damage_gain: float = 0.55
    override_geometry_gain: float = 0.34
    override_proton_gain: float = 0.52
    override_self_feedback: float = 0.86
    override_threshold: float = 0.85
    override_width: float = 0.12

    def to_dict(self) -> Dict[str, float]:
        return asdict(self)

    @property
    def gamma_pH_mV(self) -> float:
        """Nernst pH-to-voltage factor in mV per pH unit."""
        return float(
            1000.0
            * 2.303
            * self.gas_constant_J_per_mol_K
            * self.temperature_K
            / self.faraday_C_per_mol
        )


class StateObserver(Protocol):
    """Interface separating plant states from controller estimates."""

    def estimate(
        self,
        t: float,
        state: np.ndarray,
        model: "MitochondrialCircuitModel",
    ) -> Mapping[str, float]: ...


class IdealObserver:
    """Deterministic full-state observer used for the base simulations."""

    def estimate(
        self,
        t: float,
        state: np.ndarray,
        model: "MitochondrialCircuitModel",
    ) -> Mapping[str, float]:
        del t
        p = model.params
        return {
            "delta_psi_hat": model._clip(float(state[model.IDX_PSI]), 0.0, p.psi_max),
            "delta_pH_hat": model._clip(float(state[model.IDX_DPH]), 0.0, p.pH_max),
            "geometry_hat": model._clip(
                float(state[model.IDX_G]), p.geometry_min, p.geometry_max
            ),
            "rho_hat": model._clip(float(state[model.IDX_RHO]), 0.0, p.damage_max),
        }


class MitochondrialCircuitModel:
    """Five-state nonlinear flux plant with nested feedback and override."""

    IDX_PSI = 0
    IDX_DPH = 1
    IDX_G = 2
    IDX_RHO = 3
    IDX_W = 4
    # STATE_NAMES retains the v0.x export contract; the first state is the
    # positive electrical magnitude V=-Delta psi, not the signed potential.
    STATE_NAMES = ("delta_psi", "delta_pH", "geometry", "rho", "override")
    CANONICAL_STATE_NAMES = ("V", "delta_pH", "geometry", "rho", "override")

    def __init__(
        self,
        params: Optional[CircuitParameters] = None,
        sigma: float = 0.0,
        *,
        disturbance_inputs: Optional[DisturbanceInputs] = None,
        outer_loop_enabled: bool = True,
        inner_loop_enabled: bool = True,
        gain_scheduling_enabled: bool = True,
        observer: Optional[StateObserver] = None,
    ) -> None:
        self.params = params or CircuitParameters()
        if disturbance_inputs is not None and not np.isclose(float(sigma), 0.0):
            raise ValueError(
                "Specify either a nonzero composite sigma or disturbance_inputs, "
                "not both."
            )
        self.sigma = float(np.clip(sigma, 0.0, 2.0))
        self.disturbance_inputs = (
            DisturbanceInputs.from_composite(self.sigma)
            if disturbance_inputs is None
            else disturbance_inputs.clipped()
        )
        self.input_mode = (
            "composite_diagonal" if disturbance_inputs is None else "decomposed"
        )
        self.outer_loop_enabled = bool(outer_loop_enabled)
        self.inner_loop_enabled = bool(inner_loop_enabled)
        self.gain_scheduling_enabled = bool(gain_scheduling_enabled)
        self.observer = observer or IdealObserver()

    @staticmethod
    def _clip(value: float, lower: float, upper: float) -> float:
        return float(np.clip(value, lower, upper))

    @staticmethod
    def _positive(value: float) -> float:
        return float(max(value, 0.0))

    @staticmethod
    def _sigmoid(value: float) -> float:
        value = float(np.clip(value, -60.0, 60.0))
        return float(1.0 / (1.0 + np.exp(-value)))

    def set_composite_input(self, sigma: float) -> None:
        """Select the backward-compatible diagonal input path."""
        self.sigma = float(np.clip(sigma, 0.0, 2.0))
        self.disturbance_inputs = DisturbanceInputs.from_composite(self.sigma)
        self.input_mode = "composite_diagonal"

    def set_stress(self, sigma: float) -> None:
        """Backward-compatible alias for :meth:`set_composite_input`."""
        self.set_composite_input(sigma)

    def compute_cell_cycle_profile(self, t: float) -> Dict[str, float]:
        """Return smooth, stress-independent phase drives and morphology reference."""
        p = self.params
        phase = ((float(t) + p.cell_cycle_phase_shift) % p.cell_cycle_period) / p.cell_cycle_period
        centers = np.array([0.12, 0.34, 0.62, 0.88])
        widths = np.array([0.18, 0.11, 0.18, 0.10])
        distance = np.abs(phase - centers)
        distance = np.minimum(distance, 1.0 - distance)
        raw = np.exp(-0.5 * (distance / widths) ** 2)
        weights = raw / (raw.sum() + 1e-15)
        g1, s, g2, m = (float(value) for value in weights)
        fusion = self._clip(0.72 * g1 + 1.00 * s + 0.34 * g2 + 0.12 * m, 0.0, 1.0)
        fragmentation = self._clip(
            0.12 * g1 + 0.20 * s + 0.58 * g2 + 1.00 * m, 0.0, 1.0
        )
        respiration = self._clip(0.56 * g1 + 0.92 * s + 1.00 * g2 + 0.68 * m, 0.0, 1.0)
        geometry_setpoint = self._clip(
            p.geometry_reference + 0.18 * fusion - 0.20 * fragmentation,
            p.geometry_min,
            p.geometry_max,
        )
        return {
            "phase": phase,
            "G1": g1,
            "S": s,
            "G2": g2,
            "M": m,
            "fusion_drive": fusion,
            "fragmentation_drive": fragmentation,
            "respiration_drive": respiration,
            "geometry_setpoint": geometry_setpoint,
        }

    def compute_delta_pH_equivalent(self, delta_pH: float) -> float:
        """Convert a physical pH difference to its voltage-equivalent H (mV)."""
        return float(self.params.gamma_pH_mV * delta_pH)

    def compute_physical_delta_pH(self, delta_pH_eq_mV: float) -> float:
        """Convert voltage-equivalent chemical contribution H back to pH units."""
        return float(delta_pH_eq_mV / self.params.gamma_pH_mV)

    def compute_proton_motive_force(self, delta_psi: float, delta_pH: float) -> float:
        """Return positive-magnitude proton-motive force P=V+gamma_T*delta_pH."""
        return self._positive(delta_psi + self.compute_delta_pH_equivalent(delta_pH))

    def compute_signed_proton_motive_force(self, delta_psi: float, delta_pH: float) -> float:
        """Return signed inward-proton convention: Delta p_signed=-(V+H)."""
        return -self.compute_proton_motive_force(delta_psi, delta_pH)

    def compute_pmf_to_voltage_ratio(
        self, pmf_magnitude: float, voltage_magnitude: float
    ) -> float:
        """Return the regularized PMF-to-voltage magnitude ratio h."""
        return float(
            pmf_magnitude
            / (max(voltage_magnitude, 0.0) + self.params.epsilon_mV)
        )

    def compute_protonic_head(self, delta_p: float, delta_p_setpoint: float) -> float:
        """Return controller tracking ratio eta_P=P/(P_sp+epsilon)."""
        return float(delta_p / (max(delta_p_setpoint, 0.0) + self.params.epsilon_mV))

    def compute_geometry_objective(self, t: float, sigma: Optional[float] = None) -> float:
        """Requested morphology; sigma is ignored to verify reference independence."""
        del sigma
        return self.compute_cell_cycle_profile(t)["geometry_setpoint"]

    def geometry_physical_factors(self, geometry: float) -> Dict[str, float]:
        """Map morphology to distinct uncertain physical factors.

        These maps deliberately distinguish network morphology from inner-
        membrane area, matrix volume, cristae/complex density and leak density.
        """
        p = self.params
        displacement = float(geometry - p.geometry_reference)

        def factor(exponent: float) -> float:
            return self._clip(
                float(np.exp(exponent)), p.geometry_factor_min, p.geometry_factor_max
            )

        return {
            "area_factor": factor(p.geometry_area_gain * displacement),
            "volume_factor": factor(p.geometry_volume_gain * displacement),
            "cristae_factor": factor(p.geometry_cristae_gain * displacement),
            "leak_density_factor": factor(-p.geometry_leak_gain * displacement),
        }

    def compute_control_layer(self, t: float, y: np.ndarray) -> Dict[str, float]:
        """Evaluate observer, controller, fluxes, slow targets and readouts."""
        p = self.params
        delta_psi = self._clip(float(y[self.IDX_PSI]), 0.0, p.psi_max)
        delta_pH = self._clip(float(y[self.IDX_DPH]), 0.0, p.pH_max)
        geometry = self._clip(float(y[self.IDX_G]), p.geometry_min, p.geometry_max)
        rho = self._clip(float(y[self.IDX_RHO]), 0.0, p.damage_max)
        override = self._clip(float(y[self.IDX_W]), 0.0, 1.0)
        cycle = self.compute_cell_cycle_profile(t)
        observed = self.observer.estimate(t, y, self)

        delta_psi_hat = float(observed["delta_psi_hat"])
        delta_pH_hat = float(observed["delta_pH_hat"])
        geometry_hat = float(observed["geometry_hat"])
        rho_hat = float(observed["rho_hat"])
        delta_pH_eq = self.compute_delta_pH_equivalent(delta_pH)
        delta_pH_eq_hat = self.compute_delta_pH_equivalent(delta_pH_hat)
        delta_p = self.compute_proton_motive_force(delta_psi, delta_pH)
        delta_p_hat = self.compute_proton_motive_force(delta_psi_hat, delta_pH_hat)
        h = self.compute_pmf_to_voltage_ratio(delta_p, delta_psi)
        chemical_fraction = float(delta_pH_eq / (delta_p + p.epsilon_mV))

        geometry_error = cycle["geometry_setpoint"] - geometry_hat
        outer_gain = p.geometry_to_proton_gain if self.outer_loop_enabled else 0.0
        delta_p_setpoint = self._clip(
            p.delta_p_base
            + p.respiration_feedforward * (cycle["respiration_drive"] - 0.70)
            + outer_gain * geometry_error,
            p.delta_p_min,
            p.delta_p_max,
        )
        protonic_head = self.compute_protonic_head(delta_p_hat, delta_p_setpoint)
        proton_error = (delta_p_setpoint - delta_p_hat) / p.delta_p_base
        inputs = self.disturbance_inputs
        if self.inner_loop_enabled:
            if self.gain_scheduling_enabled:
                scheduled_gain = p.proton_gain * (
                    1.0
                    + p.proton_gain_stress * inputs.gain_schedule
                    + p.proton_gain_damage * rho_hat
                )
            else:
                scheduled_gain = p.proton_gain
        else:
            scheduled_gain = 0.0
        pump_raw_unclipped = (
            p.pump_feedforward
            + p.pump_cycle_feedforward * cycle["respiration_drive"]
            + scheduled_gain * proton_error
        )
        pump_raw = self._clip(pump_raw_unclipped, 0.0, 1.0)
        pump_command = pump_raw * (1.0 - p.override_authority_loss * override)

        factors = self.geometry_physical_factors(geometry)
        redox_availability = self._clip(
            float(
                np.exp(
                    -p.redox_damage_gain * rho
                    - p.redox_stress_gain * inputs.respiratory_loss
                )
            ),
            0.0,
            1.0,
        )
        backpressure = self._clip(1.0 - delta_p / p.pump_stall_potential, 0.0, 1.0)
        pump_flux = (
            p.pump_rate_max
            * factors["cristae_factor"]
            * redox_availability
            * pump_command
            * backpressure
        )
        atp_demand = self._clip(
            p.atp_demand_baseline + p.atp_demand_cycle_gain * cycle["respiration_drive"],
            0.0,
            1.0,
        )
        hill_n = p.atp_hill_coefficient
        atp_activation = float(
            delta_p**hill_n
            / (p.atp_half_activation_mV**hill_n + delta_p**hill_n)
        )
        workload_flux = p.atp_return_rate_max * atp_demand
        # ATP-synthase proton return is limited by the prescribed workload,
        # pmf activation and the *separate* cristae/complex-density map.  The
        # respiratory-availability factor belongs to the proton pump and is
        # intentionally not reused here: doing so would count ETC impairment
        # twice and would incorrectly identify ETC redox state with ATP-
        # synthase abundance or conductance.
        atp_return_flux = workload_flux * self._clip(
            factors["cristae_factor"] * atp_activation,
            0.0,
            1.0,
        )
        leak_flux = (
            p.proton_leak_rate
            * factors["leak_density_factor"]
            * np.exp(
                p.proton_leak_damage_gain * rho
                + p.proton_leak_stress_gain * inputs.proton_leak
            )
            * delta_p
        )
        net_proton_flux = float(pump_flux - atp_return_flux - leak_flux)
        counterion_flux = p.counterion_conductance * (
            delta_psi - p.counterion_reversal_mV
        )

        proton_deficit = self._clip(1.0 - protonic_head, 0.0, 1.5)
        geometry_deficit = self._clip(geometry_error, 0.0, 1.0)
        geometry_target = self._clip(
            cycle["geometry_setpoint"]
            + p.geometry_pmf_gain * (delta_p / p.delta_p_base - 1.0)
            + p.geometry_chemical_fraction_gain
            * (chemical_fraction - p.chemical_fraction_reference)
            - p.geometry_damage_loss * rho,
            p.geometry_min,
            p.geometry_max,
        )
        damage_target = self._clip(
            p.damage_baseline
            + p.damage_stress_gain * inputs.impairment
            + p.damage_proton_deficit_gain * proton_deficit
            + p.damage_fragmentation_gain * cycle["fragmentation_drive"],
            0.0,
            p.damage_max,
        )
        selector_drive = (
            p.override_stress_gain * inputs.selector_bias
            + p.override_damage_gain * rho_hat
            + p.override_geometry_gain * geometry_deficit
            + p.override_proton_gain * proton_deficit
            + p.override_self_feedback * override
            - p.override_threshold
        )
        override_target = self._sigmoid(selector_drive / p.override_width)

        glycolytic_support = self._positive(workload_flux - atp_return_flux)
        oxidative_allocation = float(
            atp_return_flux
            / (atp_return_flux + glycolytic_support + p.epsilon_flux_rate)
        )
        electrical_storage = factors["area_factor"]
        chemical_buffer = factors["volume_factor"]
        delta_psi_rate = (
            factors["area_factor"] / electrical_storage
        ) * (net_proton_flux - counterion_flux)
        delta_pH_eq_rate = (
            p.chemical_partition
            * factors["area_factor"]
            / chemical_buffer
            * net_proton_flux
            - p.chemical_exchange_rate
            * (delta_pH_eq - p.chemical_environment_mV)
        )
        delta_pH_rate = delta_pH_eq_rate / p.gamma_pH_mV
        h_rate = float(
            (delta_psi_rate + delta_pH_eq_rate)
            / (delta_psi + p.epsilon_mV)
            - delta_p
            * delta_psi_rate
            / (delta_psi + p.epsilon_mV) ** 2
        )

        return {
            **cycle,
            **factors,
            "delta_psi_hat": delta_psi_hat,
            "delta_pH_hat": delta_pH_hat,
            "delta_pH_eq": delta_pH_eq,
            "delta_pH_eq_hat": delta_pH_eq_hat,
            "delta_p": delta_p,
            "delta_p_signed": -delta_p,
            "h": h,
            "pmf_to_voltage_ratio": h,
            "chemical_fraction": chemical_fraction,
            "h_rate": h_rate,
            "geometry_error": geometry_error,
            "delta_p_setpoint": delta_p_setpoint,
            "protonic_head": protonic_head,
            "proton_error": proton_error,
            "scheduled_gain": scheduled_gain,
            "input_u_R": inputs.respiratory_loss,
            "input_u_L": inputs.proton_leak,
            "input_u_D": inputs.impairment,
            "input_u_S": inputs.selector_bias,
            "input_u_K": inputs.gain_schedule,
            "pump_raw_unclipped": float(pump_raw_unclipped),
            "pump_raw": pump_raw,
            "pump_command": pump_command,
            "redox_availability": redox_availability,
            "backpressure": backpressure,
            "atp_demand": atp_demand,
            "workload_flux": float(workload_flux),
            "pump_flux": float(pump_flux),
            "atp_return_flux": float(atp_return_flux),
            "leak_flux": float(leak_flux),
            "net_proton_flux": net_proton_flux,
            "counterion_flux": float(counterion_flux),
            "delta_psi_rate": float(delta_psi_rate),
            "delta_pH_eq_rate": float(delta_pH_eq_rate),
            "delta_pH_rate": float(delta_pH_rate),
            "proton_deficit": proton_deficit,
            "geometry_deficit": geometry_deficit,
            "geometry_target": geometry_target,
            "damage_target": damage_target,
            "selector_drive": selector_drive,
            "override_target": override_target,
            "oxidative_support": float(atp_return_flux),
            "glycolytic_support": glycolytic_support,
            "oxidative_allocation": oxidative_allocation,
            # Compatibility aliases; manuscript uses the neutral names above.
            "coupling": redox_availability,
            "j_ox": float(atp_return_flux),
            "j_gly": glycolytic_support,
            "oxidative_fraction": oxidative_allocation,
        }

    def derivatives(self, t: float, y: np.ndarray) -> np.ndarray:
        """Return the five coupled state-evolution equations."""
        p = self.params
        geometry = self._clip(float(y[self.IDX_G]), p.geometry_min, p.geometry_max)
        rho = self._clip(float(y[self.IDX_RHO]), 0.0, p.damage_max)
        override = self._clip(float(y[self.IDX_W]), 0.0, 1.0)
        control = self.compute_control_layer(t, y)
        dydt = np.array(
            [
                control["delta_psi_rate"],
                control["delta_pH_rate"],
                (control["geometry_target"] - geometry) / p.tau_geometry,
                (control["damage_target"] - rho) / p.tau_damage,
                (control["override_target"] - override) / p.tau_override,
            ],
            dtype=float,
        )
        self._apply_state_bounds(y, dydt)
        return dydt

    def _apply_state_bounds(self, y: np.ndarray, dydt: np.ndarray) -> None:
        p = self.params
        bounds = (
            (0.0, p.psi_max),
            (0.0, p.pH_max),
            (p.geometry_min, p.geometry_max),
            (0.0, p.damage_max),
            (0.0, 1.0),
        )
        for idx, (lower, upper) in enumerate(bounds):
            if y[idx] <= lower and dydt[idx] < 0.0:
                dydt[idx] = 0.0
            if y[idx] >= upper and dydt[idx] > 0.0:
                dydt[idx] = 0.0

    def get_initial_conditions(self, regime: str = "reference") -> np.ndarray:
        """Return phase-zero seeds for low- and high-override searches."""
        p = self.params
        if regime in {"healthy", "reference", "low_override"}:
            return np.array(
                [p.psi_0, p.pH_0, p.geometry_0, p.damage_0, p.override_0], dtype=float
            )
        if regime in {"stressed", "high_override"}:
            return np.array([107.0, 0.22, 0.56, 0.30, 0.95], dtype=float)
        raise ValueError(
            "regime must be 'reference'/'low_override' or 'stressed'/'high_override'"
        )

    def compute_state_metrics(self, t: float, y: np.ndarray) -> Dict[str, float]:
        """Return state and derived quantities in one flat record."""
        control = self.compute_control_layer(t, y)
        return {
            "V": float(y[self.IDX_PSI]),
            "delta_psi": float(y[self.IDX_PSI]),
            "delta_pH": float(y[self.IDX_DPH]),
            "geometry": float(y[self.IDX_G]),
            "rho": float(y[self.IDX_RHO]),
            "override": float(y[self.IDX_W]),
            **control,
        }


__all__ = [
    "CircuitParameters",
    "DisturbanceInputs",
    "IdealObserver",
    "MitochondrialCircuitModel",
    "StateObserver",
]
