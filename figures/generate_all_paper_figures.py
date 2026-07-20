"""Generate Figures 2--5 for the control-and-hysteresis manuscript."""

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

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from concept_model_architecture import main as build_concept

ARTIFACTS = REPO_ROOT / "artifacts"
MANUSCRIPT_FIGURES = REPO_ROOT / "manuscript" / "figures"
BLUE = "#2F6B9A"
GREEN = "#2D7D46"
ORANGE = "#C65D18"
RED = "#A52A2A"
PURPLE = "#6F4E7C"
GRAY = "#59636E"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def values(rows: list[dict[str, str]], key: str) -> np.ndarray:
    return np.asarray([float(row[key]) for row in rows], dtype=float)


def style_axes(ax, panel: str) -> None:
    ax.text(-0.14, 1.08, panel, transform=ax.transAxes, fontsize=14, weight="bold", va="top")
    ax.grid(True, alpha=0.22, linewidth=0.7)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, filename: str) -> Path:
    target = SCRIPT_DIR / filename
    manuscript_target = MANUSCRIPT_FIGURES / filename
    target.parent.mkdir(parents=True, exist_ok=True)
    manuscript_target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(target, manuscript_target)
    return target


def figure3() -> Path:
    rows = read_csv(ARTIFACTS / "healthy_cycle_source_data.csv")
    t = values(rows, "time_h")
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(t, values(rows, "delta_psi"), color=BLUE, linewidth=2.3, label="$\\Delta\\Psi_m$")
    ax.set_ylabel("$\\Delta\\Psi_m$ (model mV)", color=BLUE)
    ax2 = ax.twinx()
    ax2.plot(t, values(rows, "delta_pH"), color=GREEN, linewidth=2.0, label="$\\Delta pH$")
    ax2.set_ylabel("$\\Delta pH$ (mV-equivalent)", color=GREEN)
    ax.set_xlabel("Cell-cycle time (h)")
    style_axes(ax, "A")

    ax = axes[0, 1]
    ax.plot(t, values(rows, "delta_p_setpoint"), color=GRAY, linestyle="--", linewidth=2.0, label="$\\Delta p_{sp}$")
    ax.plot(t, values(rows, "delta_p"), color=PURPLE, linewidth=2.4, label="$\\Delta p$")
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Proton-motive force (model mV)")
    ax.legend(frameon=False, loc="best")
    style_axes(ax, "B")

    ax = axes[1, 0]
    ax.plot(t, values(rows, "geometry_setpoint"), color=GREEN, linestyle="--", linewidth=2.0, label="$G_{sp}$")
    ax.plot(t, values(rows, "geometry"), color=ORANGE, linewidth=2.4, label="$G$")
    ax.fill_between(t, values(rows, "geometry_setpoint"), values(rows, "geometry"), color=ORANGE, alpha=0.12)
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Geometry (normalized)")
    ax.legend(frameon=False, loc="best")
    style_axes(ax, "C")

    ax = axes[1, 1]
    ax.plot(t, values(rows, "pump_command"), color=RED, linewidth=2.3, label="pump command $u_p$")
    ax.plot(t, values(rows, "h"), color=BLUE, linewidth=2.0, label="capacity index $h$")
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Controller/readout (normalized)")
    ax.legend(frameon=False, loc="best")
    style_axes(ax, "D")

    fig.suptitle("Healthy phase-closed operation of the cascade controller", fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "healthy_cycle_source_data.csv", ARTIFACTS / "Fig3_source_data.csv")
    return save(fig, "fig03_healthy_control.png")


def figure4() -> Path:
    rows = read_csv(ARTIFACTS / "stress_sweep.csv")
    ascending = sorted((row for row in rows if row["direction"] == "ascending"), key=lambda row: float(row["sigma"]))
    descending = sorted((row for row in rows if row["direction"] == "descending"), key=lambda row: float(row["sigma"]))
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.1), constrained_layout=True)

    specs = [
        ("override_mean", "$W$ override", RED, "A"),
        ("delta_p_mean", "Mean $\\Delta p$ (model mV)", PURPLE, "B"),
        ("geometry_mean", "Mean realized geometry", ORANGE, "C"),
        ("oxidative_fraction_mean", "Mean oxidative fraction", BLUE, "D"),
    ]
    for ax, (key, ylabel, color, panel) in zip(axes.flat, specs):
        ax.plot(values(ascending, "sigma"), values(ascending, key), "o-", color=color, linewidth=2.2, markersize=5, label="ascending")
        ax.plot(values(descending, "sigma"), values(descending, key), "s--", color=GRAY, linewidth=2.0, markersize=4.5, label="descending")
        ax.axvspan(0.2, 0.7, color="#F4C95D", alpha=0.13, linewidth=0)
        ax.set_xlabel("Disturbance $\\sigma$")
        ax.set_ylabel(ylabel)
        if panel == "A":
            ax.legend(frameon=False, loc="best")
        style_axes(ax, panel)

    fig.suptitle("Stress continuation reveals a hysteresis window", fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "stress_sweep.csv", ARTIFACTS / "Fig4_source_data.csv")
    return save(fig, "fig04_hysteresis_loop.png")


def figure5() -> Path:
    branch_rows = read_csv(ARTIFACTS / "branch_cycle_source_data.csv")
    low = [row for row in branch_rows if row["condition"] == "low_branch"]
    high = [row for row in branch_rows if row["condition"] == "high_branch"]
    recovery = read_csv(ARTIFACTS / "recovery_trajectories.csv")
    results = json.loads((ARTIFACTS / "validated_results.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 3, figsize=(15.0, 8.0), constrained_layout=True)
    t = values(low, "time_h")

    ax = axes[0, 0]
    ax.plot(t, values(low, "delta_p"), color=BLUE, linewidth=2.3, label="low-$W$ branch")
    ax.plot(t, values(high, "delta_p"), color=RED, linewidth=2.3, label="high-$W$ branch")
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("$\\Delta p$ (model mV)")
    ax.legend(frameon=False)
    style_axes(ax, "A")

    ax = axes[0, 1]
    ax.plot(t, values(low, "geometry_setpoint"), color=GRAY, linestyle="--", linewidth=1.8, label="$G_{sp}$")
    ax.plot(t, values(low, "geometry"), color=GREEN, linewidth=2.2, label="low-$W$ $G$")
    ax.plot(t, values(high, "geometry"), color=ORANGE, linewidth=2.2, label="high-$W$ $G$")
    ax.set_xlabel("Cell-cycle time (h)")
    ax.set_ylabel("Geometry (normalized)")
    ax.legend(frameon=False, fontsize=9)
    style_axes(ax, "B")

    ax = axes[0, 2]
    labels = ["low-$W$", "high-$W$"]
    x = np.arange(2)
    width = 0.34
    ax.bar(x - width / 2, [np.mean(values(low, "override")), np.mean(values(high, "override"))], width, color=RED, label="$W$")
    ax.bar(x + width / 2, [np.mean(values(low, "oxidative_fraction")), np.mean(values(high, "oxidative_fraction"))], width, color=BLUE, label="oxidative fraction")
    ax.set_xticks(x, labels)
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, fontsize=9)
    style_axes(ax, "C")

    ax = axes[1, 0]
    cycles = values(recovery, "cycle")
    ax.plot(cycles, values(recovery, "override_mean"), "o-", color=RED, linewidth=2.2, label="$W$")
    ax.set_xlabel("Cycle after $\\sigma:1.2\\rightarrow0$")
    ax.set_ylabel("Mean override", color=RED)
    ax2 = ax.twinx()
    ax2.plot(cycles, values(recovery, "delta_p_mean"), "s--", color=PURPLE, linewidth=2.0, label="$\\Delta p$")
    ax2.set_ylabel("Mean $\\Delta p$", color=PURPLE)
    style_axes(ax, "D")

    ax = axes[1, 1]
    ablation = results["selector_feedback_ablation"]
    with_fb = ablation["high_seed_with_feedback"]
    without_fb = ablation["high_seed_without_feedback"]
    x = np.arange(2)
    ax.bar(x, [with_fb["override_mean"], without_fb["override_mean"]], color=[RED, GREEN])
    ax.set_xticks(x, ["self-feedback\non", "self-feedback\noff"])
    ax.set_ylabel("Mean override from high-$W$ seed")
    ax.set_ylim(0, 1.05)
    style_axes(ax, "E")

    ax = axes[1, 2]
    comparison = results["controller_comparison"]
    closed = comparison["closed_cascade"]
    fixed = comparison["feedback_disabled"]
    x = np.arange(2)
    ax.bar(x, [closed["proton_rmse"], fixed["proton_rmse"]], color=[BLUE, GRAY])
    ax.set_xticks(x, ["cascade\nfeedback", "fixed\nfeedforward"])
    ax.set_ylabel("$\\Delta p$ tracking RMSE")
    style_axes(ax, "F")

    fig.suptitle("Branch coexistence, recovery and mechanism checks", fontsize=16, weight="bold")
    shutil.copy2(ARTIFACTS / "branch_cycle_source_data.csv", ARTIFACTS / "Fig5_source_data.csv")
    return save(fig, "fig05_branches_recovery.png")


def main() -> dict[str, str]:
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    outputs = {
        "Fig2": build_concept(),
        "Fig3": str(figure3()),
        "Fig4": str(figure4()),
        "Fig5": str(figure5()),
    }
    print(json.dumps(outputs, indent=2))
    if not args.no_show:
        plt.show()
    return outputs


if __name__ == "__main__":
    main()
