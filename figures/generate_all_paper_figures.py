"""Generate all six manuscript figures from version-locked artifacts."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from concept_model_architecture import main as build_concepts


ARTIFACTS = REPO_ROOT / "artifacts"
MANUSCRIPT_FIGURES = REPO_ROOT / "manuscript" / "figures"
BLUE = "#2F6B9A"
LIGHT_BLUE = "#87B7D7"
GREEN = "#2D7D46"
ORANGE = "#C65D18"
RED = "#A52A2A"
PURPLE = "#6F4E7C"
GRAY = "#59636E"
GOLD = "#D4A72C"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def values(rows: list[dict[str, str]], key: str) -> np.ndarray:
    return np.asarray([float(row[key]) for row in rows], dtype=float)


def parameter_label(name: str) -> str:
    labels = {
        "override_threshold": "$W$ threshold",
        "override_authority_loss": "$W$ authority loss",
        "override_self_feedback": "$W$ self-feedback",
        "override_damage_gain": "$\\rho\\to W$ gain",
        "override_stress_gain": "selector-input gain",
        "override_time_constant": "$\\tau_W$",
        "geometry_to_proton_gain": "$G\\to P_{sp}$ gain",
        "geometry_volume_gain": "$v(G)$ gain",
        "geometry_cristae_gain": "$c(G)$ gain",
        "geometry_leak_gain": "$\\ell(G)$ gain",
    }
    return labels.get(
        name,
        name.replace("geometry_", "g_").replace("override_", "W_"),
    )


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"No source-data rows supplied for {path}")
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def style_axes(ax, panel: str) -> None:
    ax.text(-0.13, 1.07, panel, transform=ax.transAxes, fontsize=13.5,
            weight="bold", va="top")
    ax.grid(True, alpha=0.20, linewidth=0.7)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, filename: str) -> Path:
    target = SCRIPT_DIR / filename
    manuscript_target = MANUSCRIPT_FIGURES / filename
    target.parent.mkdir(parents=True, exist_ok=True)
    manuscript_target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=400, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(target, manuscript_target)
    return target


def figure3() -> Path:
    rows = read_csv(ARTIFACTS / "healthy_cycle_source_data.csv")
    t = values(rows, "time_h")
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(t, values(rows, "delta_psi"), color=BLUE, lw=2.4, label="$V=|\\Delta\\Psi_m|$")
    ax.set_ylabel("Electrical magnitude $V$ (mV)", color=BLUE)
    ax.tick_params(axis="y", labelcolor=BLUE)
    ax2 = ax.twinx()
    ax2.plot(t, values(rows, "delta_pH"), color=GREEN, lw=2.2, label="physical $\\Delta pH$")
    ax2.set_ylabel("Physical $\\Delta pH$ (pH unit)", color=GREEN)
    ax2.tick_params(axis="y", labelcolor=GREEN)
    ax.set_xlabel("Cell-cycle time (h)")
    style_axes(ax, "A")

    ax = axes[0, 1]
    ax.plot(t, values(rows, "delta_p_setpoint"), color=GRAY, ls="--", lw=2.0,
            label="$P_{sp}$")
    ax.plot(t, values(rows, "delta_p"), color=PURPLE, lw=2.5, label="$P=V+H$")
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Proton-motive-force magnitude (mV)")
    ax.legend(frameon=False)
    style_axes(ax, "B")

    ax = axes[1, 0]
    ax.plot(t, values(rows, "geometry_setpoint"), color=GREEN, ls="--", lw=2.1,
            label="$G_{sp}$")
    ax.plot(t, values(rows, "geometry"), color=ORANGE, lw=2.5, label="$G$")
    ax.fill_between(t, values(rows, "geometry_setpoint"), values(rows, "geometry"),
                    color=ORANGE, alpha=0.12)
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Morphology index")
    ax.legend(frameon=False)
    style_axes(ax, "C")

    ax = axes[1, 1]
    ax.plot(t, values(rows, "pump_flux"), color=BLUE, lw=2.3, label="$j_{pump}$")
    ax.plot(t, values(rows, "atp_return_flux"), color=GREEN, lw=2.0, label="$j_{ATP}$")
    ax.plot(t, values(rows, "leak_flux"), color=RED, lw=2.0, label="$j_{leak}$")
    ax.plot(t, values(rows, "net_proton_flux"), color=PURPLE, lw=2.0,
            label="$j_H$")
    ax.plot(t, values(rows, "counterion_flux"), color=GRAY, lw=1.6, ls="--",
            label="$j_{ion}$")
    ax.axhline(0, color="black", lw=0.7)
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Effective rate equivalent (mV h$^{-1}$)")
    ax.legend(frameon=False, ncol=3, fontsize=8.4)
    mean_h = float(np.trapezoid(values(rows, "h"), t) / (t[-1] - t[0]))
    ax.text(0.98, 0.05, f"mean PMF-to-voltage ratio $h$: {mean_h:.4f}",
            transform=ax.transAxes, ha="right", fontsize=8.7, color=GRAY)
    style_axes(ax, "D")

    fig.suptitle("Low-disturbance periodic reference of the shared-flux model",
                 fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "healthy_cycle_source_data.csv", ARTIFACTS / "Fig3_source_data.csv")
    return save(fig, "fig03_reference_flux_balance.png")


def _stability_arrays(rows: list[dict[str, str]]):
    sigma = values(rows, "sigma")
    stable = np.asarray(
        [None if row["stable"] == "" else row["stable"].lower() == "true" for row in rows],
        dtype=object,
    )
    radius = np.asarray(
        [np.nan if row["spectral_radius"] == "" else float(row["spectral_radius"]) for row in rows],
        dtype=float,
    )
    return sigma, stable, radius


def figure4() -> Path:
    pseudo = read_csv(ARTIFACTS / "pseudo_arclength.csv")
    sweep = read_csv(ARTIFACTS / "stress_sweep.csv")
    formal = json.loads((ARTIFACTS / "formal_validation.json").read_text(encoding="utf-8"))
    ascending = sorted((r for r in sweep if r["direction"] == "ascending"),
                       key=lambda r: float(r["sigma"]))
    descending = sorted((r for r in sweep if r["direction"] == "descending"),
                        key=lambda r: float(r["sigma"]))
    sigma, stable, radius = _stability_arrays(pseudo)
    folds = formal["pseudo_arclength"]["fold_candidates"]
    refined_folds = []
    for label, report in formal.get("fold_refinement", {}).get("refinements", {}).items():
        for fold in report.get("fold_candidates", []):
            refined_folds.append((label, fold))

    def show_refined_folds(ax, *, with_label: bool = False) -> None:
        for index, (label, fold) in enumerate(refined_folds):
            lower, upper = sorted(map(float, fold["sigma_bracket"]))
            center = float(fold["sigma"])
            ax.axvspan(
                lower,
                upper,
                color=GOLD,
                alpha=0.16,
                lw=0,
                label=("locally refined reversal" if with_label and index == 0 else None),
            )
            ax.axvline(center, color=GOLD, lw=1.0, ls=":" if label == "lower" else "--")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.5), constrained_layout=True)
    for ax, key, ylabel, panel in (
        (axes[0, 0], "override_mean", "Mean selector $W$", "A"),
        (axes[0, 1], "delta_p_mean", "Mean $P$ (mV)", "B"),
    ):
        response = values(pseudo, key)
        ax.plot(sigma, response, color=GRAY, lw=1.5, alpha=0.8)
        for flag, color, label in ((True, BLUE, "locally attracting"),
                                   (False, RED, "saddle-type unstable")):
            mask = np.asarray([item is flag for item in stable])
            if np.any(mask):
                ax.scatter(sigma[mask], response[mask], s=34, color=color, zorder=4,
                           label=label)
        unknown = np.asarray([item is None for item in stable])
        ax.scatter(sigma[unknown], response[unknown], s=18, color="#AAB0B5", zorder=3,
                   label="stability not sampled" if panel == "A" else None)
        for fold in folds:
            idx = int(fold["point_index"])
            ax.scatter(sigma[idx], response[idx], marker="D", s=65, color=GOLD,
                       edgecolor="black", linewidth=0.5, zorder=5)
        show_refined_folds(ax, with_label=panel == "A")
        ax.set_xlabel("Composite continuation coordinate $\\sigma$")
        ax.set_ylabel(ylabel)
        if panel == "A":
            ax.legend(frameon=False, fontsize=8.5)
        style_axes(ax, panel)

    ax = axes[1, 0]
    mask = np.isfinite(radius)
    ax.plot(sigma[mask], radius[mask], "o-", color=PURPLE, lw=1.8, ms=4.5)
    ax.axhline(1.0, color=RED, ls="--", lw=1.5, label="unit multiplier modulus")
    show_refined_folds(ax)
    ax.set_xlabel("Composite continuation coordinate $\\sigma$")
    ax.set_ylabel("Floquet spectral radius")
    ax.legend(frameon=False, fontsize=8.5)
    style_axes(ax, "C")

    ax = axes[1, 1]
    ax.plot(values(ascending, "sigma"), values(ascending, "override_mean"), "o-",
            color=BLUE, lw=1.7, ms=3.2, label="ascending integration")
    ax.plot(values(descending, "sigma"), values(descending, "override_mean"), "s--",
            color=ORANGE, lw=1.7, ms=3.0, label="descending integration")
    ax.plot(sigma, values(pseudo, "override_mean"), color=GRAY, lw=2.0,
            label="shooting continuation")
    for fold in folds:
        idx = int(fold["point_index"])
        ax.scatter(sigma[idx], float(pseudo[idx]["override_mean"]), marker="D", s=65,
                   color=GOLD, edgecolor="black", linewidth=0.5, zorder=5)
    show_refined_folds(ax)
    ax.set_xlabel("Composite continuation coordinate $\\sigma$")
    ax.set_ylabel("Mean selector $W$")
    ax.legend(frameon=False, fontsize=8.2)
    style_axes(ax, "D")

    fig.suptitle("Periodic-orbit continuation and Floquet stability",
                 fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "pseudo_arclength.csv", ARTIFACTS / "Fig4_source_data.csv")
    return save(fig, "fig04_formal_bifurcation.png")


def figure5() -> Path:
    basin = read_csv(ARTIFACTS / "basin_map.csv")
    robust = read_csv(ARTIFACTS / "robustness_ensemble.csv")
    branch = read_csv(ARTIFACTS / "branch_cycle_source_data.csv")
    formal = json.loads((ARTIFACTS / "formal_validation.json").read_text(encoding="utf-8"))
    low = [row for row in branch if row["condition"] == "low_branch"]
    high = [row for row in branch if row["condition"] == "high_branch"]

    fig, axes = plt.subplots(2, 3, figsize=(15.1, 8.3), constrained_layout=True)
    ax = axes[0, 0]
    rho_values = sorted({float(row["state_3"]) for row in basin})
    w_values = sorted({float(row["state_4"]) for row in basin})
    label_code = {"low": 0, "high": 1, "ambiguous": 2, "failed": 3}
    grid = np.full((len(rho_values), len(w_values)), np.nan)
    for row in basin:
        i = rho_values.index(float(row["state_3"]))
        j = w_values.index(float(row["state_4"]))
        grid[i, j] = label_code.get(row["label"], 3)
    ax.imshow(grid, origin="lower", aspect="auto", interpolation="nearest",
              extent=[min(w_values), max(w_values), min(rho_values), max(rho_values)],
              cmap=ListedColormap([LIGHT_BLUE, "#E6A07A", "#D8C7E8", "#B9BDC1"]),
              vmin=0, vmax=3)
    ax.set_xlabel("Initial selector $W(0)$")
    ax.set_ylabel("Initial impairment $\\rho(0)$")
    ax.text(0.04, 0.94, "blue: low response\norange: high response\npurple: ambiguous",
            transform=ax.transAxes, va="top", fontsize=8.5,
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    style_axes(ax, "A")

    ax = axes[0, 1]
    ax.plot(values(low, "time_h"), values(low, "delta_p"), color=BLUE, lw=2.4,
            label="low-$W$")
    ax.plot(values(high, "time_h"), values(high, "delta_p"), color=RED, lw=2.4,
            label="high-$W$")
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("$P$ (mV)")
    ax.legend(frameon=False)
    style_axes(ax, "B")

    ax = axes[0, 2]
    successful = [row for row in robust if row["success"].lower() == "true"]
    gaps = values(successful, "delta_p_gap")
    coexist = np.asarray([row["coexistence"].lower() == "true" for row in successful])
    ax.hist(gaps[~coexist], bins=10, color="#B8BDC2", alpha=0.9, label="criterion not met")
    ax.hist(
        gaps[coexist],
        bins=10,
        color=GREEN,
        alpha=0.78,
        label="two-response criterion met",
    )
    fraction = formal["robustness"]["coexistence_fraction"]
    ax.text(0.97, 0.93, f"criterion fraction: {fraction:.2f}", transform=ax.transAxes,
            ha="right", va="top", fontsize=9.5)
    ax.set_xlabel("Same-$\\sigma$ mean $P$ separation (mV)")
    ax.set_ylabel("Latin-hypercube samples")
    ax.legend(frameon=False, fontsize=8)
    style_axes(ax, "C")

    ax = axes[1, 0]
    sensitivity = formal["robustness"]["spearman"]["delta_p_gap"]
    ranked = sorted(((name, item["rho"]) for name, item in sensitivity.items()),
                    key=lambda item: abs(item[1]), reverse=True)[:8]
    names = [parameter_label(item[0]) for item in ranked]
    coeff = [item[1] for item in ranked]
    y = np.arange(len(names))
    ax.barh(y, coeff, color=[BLUE if value >= 0 else ORANGE for value in coeff])
    ax.set_yticks(y, names, fontsize=8)
    ax.invert_yaxis()
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Spearman $\\rho$ with $P$ branch separation")
    style_axes(ax, "D")

    ax = axes[1, 1]
    local_information = formal.get("local_sensitivity_information")
    if local_information is not None:
        info = local_information["combined_two_condition_design"]
    else:
        information_path = ARTIFACTS / "local_sensitivity_information.json"
        if not information_path.exists():
            information_path = (
                ARTIFACTS / "local_sensitivity_information_reanalysis.json"
            )
        info = json.loads(information_path.read_text(encoding="utf-8"))
    mean_eig = np.asarray(info["equal_budget_cycle_means"]["eigenvalues"], dtype=float)
    phase_eig = np.asarray(info["phase_resolved"]["eigenvalues"], dtype=float)
    index = np.arange(1, len(phase_eig) + 1)
    ax.semilogy(index, np.clip(phase_eig, 1e-14, None), "o-", color=BLUE,
                label=f"phase-resolved (rank {info['phase_resolved']['rank']})")
    ax.semilogy(index, np.clip(mean_eig, 1e-14, None), "s--", color=GRAY,
                label=f"equal-budget means (rank {info['equal_budget_cycle_means']['rank']})")
    ax.set_xlabel("Ordered information direction")
    ax.set_ylabel("Scaled sensitivity-information eigenvalue")
    ax.legend(frameon=False, fontsize=8.2)
    style_axes(ax, "E")

    ax = axes[1, 2]
    correlation = np.asarray(
        info["phase_resolved"]["sensitivity_column_correlation"], dtype=float
    )
    image = ax.imshow(correlation, vmin=-1, vmax=1, cmap="coolwarm", interpolation="nearest")
    labels = [parameter_label(name) for name in info["parameter_names"]]
    ax.set_xticks(np.arange(len(labels)), labels, rotation=90, fontsize=6.8)
    ax.set_yticks(np.arange(len(labels)), labels, fontsize=6.8)
    fig.colorbar(
        image,
        ax=ax,
        fraction=0.046,
        pad=0.03,
        label="Sensitivity-column cosine",
    )
    style_axes(ax, "F")

    fig.suptitle("Accessibility, parameter sampling and prospective scalar-proxy information",
                 fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "basin_map.csv", ARTIFACTS / "Fig5_source_data.csv")
    shutil.copy2(ARTIFACTS / "branch_cycle_source_data.csv", ARTIFACTS / "Fig5B_source_data.csv")
    shutil.copy2(ARTIFACTS / "robustness_ensemble.csv", ARTIFACTS / "Fig5C-D_source_data.csv")
    write_csv(
        ARTIFACTS / "Fig5E_source_data.csv",
        [
            {
                "ordered_information_direction": int(direction),
                "phase_resolved_eigenvalue": float(phase_value),
                "equal_budget_cycle_mean_eigenvalue": float(mean_value),
            }
            for direction, phase_value, mean_value in zip(index, phase_eig, mean_eig)
        ],
    )
    write_csv(
        ARTIFACTS / "Fig5F_source_data.csv",
        [
            {
                "parameter_i": parameter_i,
                "parameter_j": parameter_j,
                "sensitivity_column_cosine": float(correlation[i, j]),
            }
            for i, parameter_i in enumerate(info["parameter_names"])
            for j, parameter_j in enumerate(info["parameter_names"])
        ],
    )
    return save(fig, "fig05_basin_robustness_identifiability.png")


def figure6() -> Path:
    geometry = read_csv(ARTIFACTS / "geometry_clamp.csv")
    loop = read_csv(ARTIFACTS / "loop_decomposition_summary.csv")
    decomposed = read_csv(
        ARTIFACTS / "decomposed_input_matched_comparisons.csv"
    )
    recovery = read_csv(ARTIFACTS / "recovery_trajectories.csv")
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 8.2), constrained_layout=True)

    styles = {
        "full_maps_plus_outer_control": (PURPLE, "-", "maps + outer correction"),
        "physical_maps_only": (GREEN, "-", "physical maps only"),
        "outer_control_only": (ORANGE, "--", "outer correction only"),
        "neither_maps_nor_outer": (GRAY, ":", "neither"),
    }

    ax = axes[0, 0]
    for configuration, (color, linestyle, label) in styles.items():
        rows = sorted(
            (
                row
                for row in geometry
                if row["configuration"] == configuration
                and np.isclose(float(row["sigma"]), 0.2)
                and row["declared_seed_branch"] == "low_W_high_P"
            ),
            key=lambda row: float(row["geometry_clamp"]),
        )
        ax.plot(
            values(rows, "geometry_clamp"),
            values(rows, "delta_p_mean"),
            color=color,
            ls=linestyle,
            lw=2.1,
            marker="o",
            ms=3.4,
            label=label,
        )
    ax.set_xlabel("Clamped morphology index $G$")
    ax.set_ylabel("Returned mean $P$ (mV)")
    ax.legend(frameon=False, fontsize=7.5)
    style_axes(ax, "A")

    ax = axes[0, 1]
    for configuration, (color, linestyle, label) in styles.items():
        rows = sorted(
            (
                row
                for row in geometry
                if row["configuration"] == configuration
                and np.isclose(float(row["sigma"]), 0.2)
                and row["declared_seed_branch"] == "high_W_low_P"
            ),
            key=lambda row: float(row["geometry_clamp"]),
        )
        ax.plot(
            values(rows, "geometry_clamp"),
            values(rows, "override_mean"),
            color=color,
            ls=linestyle,
            lw=2.1,
            marker="o",
            ms=3.4,
            label=label,
        )
    ax.axhline(0.5, color="#AAB0B5", lw=1.0, ls="--")
    ax.set_xlabel("Clamped morphology index $G$")
    ax.set_ylabel("Returned mean selector $W$")
    ax.set_ylim(0, 1.05)
    style_axes(ax, "B")

    loop_order = [
        "base_full_model",
        "geometry_to_physics_removed",
        "geometry_to_controller_removed",
        "geometry_to_selector_and_morphology_removed",
        "all_geometry_mediated_paths_removed",
        "proton_deficit_to_W_removed",
        "impairment_to_W_removed",
        "selector_self_feedback_removed",
    ]
    loop_labels = {
        "base_full_model": "full model",
        "geometry_to_physics_removed": "− geometry→physics",
        "geometry_to_controller_removed": "− geometry→controller",
        "geometry_to_selector_and_morphology_removed": "− geometry→selector/morph.",
        "all_geometry_mediated_paths_removed": "− all geometry paths",
        "proton_deficit_to_W_removed": "− proton deficit→W",
        "impairment_to_W_removed": "− $\\rho$→W",
        "selector_self_feedback_removed": "− W→W",
    }
    loop_by = {row["intervention"]: row for row in loop}
    loop_rows = [loop_by[name] for name in loop_order]
    colors = [
        BLUE,
        GREEN,
        GREEN,
        GREEN,
        GREEN,
        RED,
        RED,
        RED,
    ]
    positions = np.arange(len(loop_rows))

    ax = axes[0, 2]
    ax.barh(positions, values(loop_rows, "delta_p_mean_gap_mV"), color=colors)
    ax.set_yticks(positions, [loop_labels[name] for name in loop_order], fontsize=7.4)
    ax.invert_yaxis()
    ax.axvline(20.0, color=GRAY, lw=1.0, ls="--")
    ax.set_xlabel("Multistart response gap in mean $P$ (mV)")
    style_axes(ax, "C")

    ax = axes[1, 0]
    ax.barh(positions, values(loop_rows, "override_mean_gap"), color=colors)
    ax.set_yticks(positions, [loop_labels[name] for name in loop_order], fontsize=7.4)
    ax.invert_yaxis()
    ax.axvline(0.5, color=GRAY, lw=1.0, ls="--")
    ax.set_xlabel("Multistart response gap in mean $W$")
    style_axes(ax, "D")

    ax = axes[1, 1]
    axis_styles = {
        "u_R": (BLUE, ":", "respiratory loss $u_R$"),
        "u_L": (ORANGE, "-.", "proton leak $u_L$"),
        "u_D": (RED, "-", "impairment drive $u_D$ (candidate)"),
        "u_S": (PURPLE, "--", "selector bias $u_S$ (latent)"),
        "u_K": (GRAY, (0, (1, 1)), "gain schedule $u_K$"),
    }
    for axis, (color, linestyle, label) in axis_styles.items():
        rows = sorted(
            (row for row in decomposed if row["axis"] == axis),
            key=lambda row: float(row["axis_value"]),
        )
        ax.plot(
            values(rows, "axis_value"),
            values(rows, "P_gap_mV"),
            color=color,
            ls=linestyle,
            lw=2.0 if axis in {"u_D", "u_S"} else 1.4,
            marker="o" if axis == "u_D" else None,
            ms=3.2,
            label=label,
        )
    ax.axhline(20.0, color=GRAY, lw=1.0, ls="--")
    ax.set_xlim(0.0, 2.0)
    ax.set_xlabel("Normalized one-axis coordinate (model units)")
    ax.set_ylabel("Matched-path gap in mean $P$ (mV)")
    ax.legend(
        frameon=False,
        fontsize=6.8,
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
    )
    style_axes(ax, "E")

    ax = axes[1, 2]
    cycles = values(recovery, "cycle")
    ax.plot(cycles, values(recovery, "override_mean"), "o-", color=RED, lw=2.1,
            label="mean $W$")
    ax.plot(cycles, values(recovery, "reference_waveform_scaled_max"), "^-", color=GRAY,
            lw=1.8, label="max scaled distance to reference")
    ax.set_xlabel("Cycle after $\\sigma:1.2\\rightarrow0$")
    ax.set_ylabel("Selector / scaled distance")
    ax2 = ax.twinx()
    ax2.plot(cycles, values(recovery, "delta_p_mean"), "s--", color=PURPLE, lw=1.8,
             label="mean $P$")
    ax2.set_ylabel("Mean $P$ (mV)", color=PURPLE)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    style_axes(ax, "F")

    fig.suptitle("Geometry-path, loop-decomposition, input-axis and recovery diagnostics",
                 fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "geometry_clamp.csv", ARTIFACTS / "Fig6_source_data.csv")
    shutil.copy2(
        ARTIFACTS / "loop_decomposition_summary.csv",
        ARTIFACTS / "Fig6C-D_source_data.csv",
    )
    shutil.copy2(
        ARTIFACTS / "decomposed_input_matched_comparisons.csv",
        ARTIFACTS / "Fig6E_source_data.csv",
    )
    shutil.copy2(
        ARTIFACTS / "recovery_trajectories.csv",
        ARTIFACTS / "Fig6F_source_data.csv",
    )
    return save(fig, "fig06_geometry_control_recovery.png")


def main() -> dict[str, str]:
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    outputs = build_concepts()
    outputs.update(
        {
            "Fig3": str(figure3()),
            "Fig4": str(figure4()),
            "Fig5": str(figure5()),
            "Fig6": str(figure6()),
        }
    )
    print(json.dumps(outputs, indent=2))
    if not args.no_show:
        plt.show()
    return outputs


if __name__ == "__main__":
    main()
