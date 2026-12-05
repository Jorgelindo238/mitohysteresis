"""Render the prospective mitochondrial energetic-state reversal figure (Fig. 6)."""

from __future__ import annotations

import csv
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.energetic_state_reversal import EnergeticStateReversalParameters  # noqa: E402


ARTIFACTS = ROOT / "artifacts"
OUTPUT = ROOT / "figures" / "energetic_state_reversal"
OUTPUT.mkdir(parents=True, exist_ok=True)
PLOS_OUTPUT = ROOT / "manuscript" / "plos_figures"
SREP_OUTPUT = ROOT / "figures" / "scientific_reports"

INK = "#16212D"
GREEN = "#176B3A"
BLUE = "#1558A2"
ORANGE = "#D85A08"
RED = "#B62B20"
GREY = "#5A6570"

DPI = 300
MAX_WIDTH_PX = int(round(178.0 / 25.4 * DPI))  # <= 180 mm at 300 DPI
MAX_HEIGHT_PX = 2625


def _export_rgb_assets(
    source: Path,
    *,
    png_targets: tuple[Path, ...],
    tiff_targets: tuple[Path, ...],
) -> None:
    """Export single-frame 300-DPI RGB PNG and LZW TIFF copies within journal bounds."""

    with Image.open(source) as raw:
        rgb = raw.convert("RGB")
        if rgb.width > MAX_WIDTH_PX or rgb.height > MAX_HEIGHT_PX:
            rgb.thumbnail((MAX_WIDTH_PX, MAX_HEIGHT_PX), Image.Resampling.LANCZOS)
        for target in png_targets:
            target.parent.mkdir(parents=True, exist_ok=True)
            rgb.save(target, format="PNG", dpi=(DPI, DPI))
        for target in tiff_targets:
            target.parent.mkdir(parents=True, exist_ok=True)
            rgb.save(
                target,
                format="TIFF",
                dpi=(DPI, DPI),
                compression="tiff_lzw",
            )


def _save(fig: plt.Figure, name: str) -> Path:
    path = OUTPUT / name
    fig.savefig(path, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Wrote: {path}")
    return path


def _panel_label(axis: plt.Axes, label: str) -> None:
    axis.text(
        -0.11,
        1.03,
        label,
        transform=axis.transAxes,
        fontsize=11,
        fontweight="bold",
        ha="left",
        va="bottom",
        color=INK,
        clip_on=False,
    )


def _load_csv(name: str) -> list[dict[str, str]]:
    with (ARTIFACTS / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"No rows supplied for {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _publish_main_figure6(source: Path) -> tuple[Path, Path, Path, Path]:
    """Publish the slow-state reversal figure to Scientific Reports and PLOS paths."""

    PLOS_OUTPUT.mkdir(parents=True, exist_ok=True)
    SREP_OUTPUT.mkdir(parents=True, exist_ok=True)
    for stale_name in ("S1_Fig.png", "S1_Fig.tif"):
        stale = PLOS_OUTPUT / stale_name
        if stale.exists():
            stale.unlink()
    plos_png = PLOS_OUTPUT / "Fig6.png"
    plos_tif = PLOS_OUTPUT / "Fig6.tif"
    srep_png = SREP_OUTPUT / "Fig6.png"
    srep_tif = SREP_OUTPUT / "Fig6.tiff"
    _export_rgb_assets(
        source,
        png_targets=(plos_png, srep_png),
        tiff_targets=(plos_tif, srep_tif),
    )
    return plos_png, plos_tif, srep_png, srep_tif


def figure6_slow_state_protocol(*, write_source_data: bool = True) -> Path:
    rows = _load_csv("energetic_state_reversal_protocol.csv")
    time = np.array([float(row["time_cycles"]) for row in rows])
    u_restrict = np.array([float(row["restriction_input"]) for row in rows])
    u_recover = np.array([float(row["recovery_input"]) for row in rows])
    slow_state = np.array([float(row["slow_state_z"]) for row in rows])
    delta_psi = np.array([float(row["delta_psi_mV"]) for row in rows])
    delta_pH = np.array([float(row["delta_pH"]) for row in rows])
    delta_p = np.array([float(row["delta_p_mV"]) for row in rows])

    cycle_index = np.arange(int(np.floor(time.max())))
    span_psi = np.empty_like(cycle_index, dtype=float)
    span_pH = np.empty_like(cycle_index, dtype=float)
    span_pmf = np.empty_like(cycle_index, dtype=float)
    for index, cycle in enumerate(cycle_index):
        mask = (time >= cycle) & (time < cycle + 1)
        span_psi[index] = np.ptp(delta_psi[mask])
        span_pH[index] = np.ptp(delta_pH[mask])
        span_pmf[index] = np.ptp(delta_p[mask])
    baseline_slice = slice(1, 4)
    relative_psi = 100.0 * span_psi / np.mean(span_psi[baseline_slice])
    relative_pH = 100.0 * span_pH / np.mean(span_pH[baseline_slice])
    relative_pmf = 100.0 * span_pmf / np.mean(span_pmf[baseline_slice])
    cycle_centres = cycle_index + 0.5

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.0,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
        }
    )
    fig, axes = plt.subplots(
        2,
        2,
        figsize=(6.95, 4.75),
        constrained_layout=True,
    )

    axes[0, 0].fill_between(
        time,
        0,
        u_restrict,
        color=GREEN,
        alpha=0.78,
        label=r"$u_{\mathrm{res}}$: restriction input",
    )
    axes[0, 0].fill_between(
        time,
        0,
        u_recover,
        color=ORANGE,
        alpha=0.78,
        label=r"$u_{\mathrm{rec}}$: recovery input",
    )
    axes[0, 0].set(
        ylabel="Normalized input",
        xlim=(0, 30),
        ylim=(0, 1.38),
    )
    axes[0, 0].text(
        5.5,
        0.83,
        "Restriction",
        color=GREEN,
        ha="center",
        va="bottom",
        fontsize=7.5,
        fontweight="bold",
    )
    axes[0, 0].text(
        15.3,
        0.53,
        "Short pulse",
        color=ORANGE,
        ha="center",
        va="bottom",
        fontsize=7.3,
        fontweight="bold",
    )
    axes[0, 0].text(
        21.5,
        1.03,
        "Long pulse",
        color=ORANGE,
        ha="center",
        va="bottom",
        fontsize=7.5,
        fontweight="bold",
    )
    input_legend = axes[0, 0].legend(
        frameon=True,
        facecolor="white",
        edgecolor="#C8D0D8",
        framealpha=1.0,
        fontsize=7.0,
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.50, 0.99),
        borderpad=0.32,
        columnspacing=0.9,
        handlelength=1.4,
    )
    input_legend.get_frame().set_linewidth(0.7)

    axes[0, 1].plot(time, slow_state, color=ORANGE, lw=1.9)
    axes[0, 1].axhline(0.5, color=GREY, lw=1.0, ls="--")
    axes[0, 1].set(
        ylabel=r"Latent slow state $z$",
        ylim=(-0.04, 1.06),
        xlim=(0, 30),
    )
    axes[0, 1].text(
        29.5,
        0.53,
        r"$z = 0.5$",
        ha="right",
        va="bottom",
        color=GREY,
        fontsize=7.6,
        fontweight="bold",
    )

    axes[1, 0].plot(time, delta_p, color=INK, lw=1.6)
    axes[1, 0].axhline(155.0, color=ORANGE, lw=1.0, ls="--")
    axes[1, 0].axhline(190.0, color=RED, lw=1.0, ls="--")
    axes[1, 0].set(
        ylabel=r"Derived $\Delta p$ (mV)",
        xlabel="Model cycles",
        xlim=(0, 30),
        ylim=(148.0, 199.0),
    )
    # Place threshold annotations in the quiet mid-protocol band (cycles 13-20)
    # where delta_p stays between 173 and 186 mV, avoiding every oscillation.
    axes[1, 0].text(
        16.5,
        156.5,
        r"$p_{\mathrm{on}} = 155\ \mathrm{mV}$",
        ha="center",
        va="bottom",
        color=ORANGE,
        fontsize=7.4,
        fontweight="bold",
    )
    axes[1, 0].text(
        16.5,
        191.2,
        r"$p_{\mathrm{off}} = 190\ \mathrm{mV}$",
        ha="center",
        va="bottom",
        color=RED,
        fontsize=7.4,
        fontweight="bold",
    )

    axes[1, 1].plot(
        cycle_centres,
        relative_psi,
        color=BLUE,
        marker="o",
        ms=2.6,
        lw=1.5,
        label=r"$\Delta\Psi_m$ span",
    )
    axes[1, 1].plot(
        cycle_centres,
        relative_pH,
        color=GREEN,
        marker="s",
        ms=2.4,
        lw=1.5,
        ls="--",
        label=r"$\Delta\mathrm{pH}$ span",
    )
    axes[1, 1].plot(
        cycle_centres,
        relative_pmf,
        color=INK,
        marker="^",
        ms=2.5,
        lw=1.5,
        ls=":",
        label=r"$\Delta p$ span",
    )
    axes[1, 1].axhline(100.0, color=GREY, lw=0.9, ls="--")
    axes[1, 1].set(
        ylabel="Within-cycle span (% baseline)",
        xlabel="Model cycles",
        xlim=(0, 30),
        ylim=(-6.0, 128.0),
    )
    span_legend = axes[1, 1].legend(
        frameon=True,
        facecolor="white",
        edgecolor="#C8D0D8",
        framealpha=1.0,
        fontsize=7.1,
        loc="upper center",
        bbox_to_anchor=(0.54, 0.96),
        borderpad=0.35,
    )
    span_legend.get_frame().set_linewidth(0.7)

    for panel_index, axis in enumerate(axes.flat):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(alpha=0.22, lw=0.6)
        axis.axvspan(4.0, 7.0, color=GREEN, alpha=0.07)
        axis.axvspan(15.0, 15.6, color=ORANGE, alpha=0.09)
        axis.axvspan(20.0, 23.0, color=ORANGE, alpha=0.11)
        _panel_label(axis, chr(ord("a") + panel_index))

    if write_source_data:
        span_rows = [
            {
                "cycle": int(cycle),
                "cycle_centre": float(centre),
                "delta_psi_span_mV": float(psi_span),
                "delta_pH_span": float(ph_span),
                "delta_p_span_mV": float(pmf_span),
                "delta_psi_span_percent_baseline": float(relative_psi_value),
                "delta_pH_span_percent_baseline": float(relative_ph_value),
                "delta_p_span_percent_baseline": float(relative_pmf_value),
            }
            for (
                cycle,
                centre,
                psi_span,
                ph_span,
                pmf_span,
                relative_psi_value,
                relative_ph_value,
                relative_pmf_value,
            ) in zip(
                cycle_index,
                cycle_centres,
                span_psi,
                span_pH,
                span_pmf,
                relative_psi,
                relative_pH,
                relative_pmf,
                strict=True,
            )
        ]
        _write_rows(ARTIFACTS / "Fig6_cycle_span_source_data.csv", span_rows)
        shutil.copy2(
            ARTIFACTS / "energetic_state_reversal_protocol.csv",
            ARTIFACTS / "Fig6_slow_state_source_data.csv",
        )
        for stale_name in (
            "S1_Fig_cycle_span_source_data.csv",
            "S1_Fig_source_data.csv",
        ):
            stale = ARTIFACTS / stale_name
            if stale.exists():
                stale.unlink()
    stale_source = OUTPUT / "S1_Fig_slow_state_reversal.png"
    if stale_source.exists():
        stale_source.unlink()
    return _save(fig, "Fig6_slow_state_reversal.png")


def main(*, write_source_data: bool = True) -> dict[str, str]:
    parameters = EnergeticStateReversalParameters()
    parameters.validate()
    required = ("energetic_state_reversal_protocol.csv",)
    missing = [name for name in required if not (ARTIFACTS / name).exists()]
    if missing:
        raise FileNotFoundError(
            "Run analysis/run_energetic_state_reversal.py first; missing "
            + ", ".join(missing)
        )
    source = figure6_slow_state_protocol(write_source_data=write_source_data)
    plos_png, plos_tif, srep_png, srep_tif = _publish_main_figure6(source)
    outputs = {
        "Fig6_source": source,
        "Fig6_png": plos_png,
        "Fig6_tif": plos_tif,
        "Fig6_srep_png": srep_png,
        "Fig6_srep_tiff": srep_tif,
    }
    return {name: str(path) for name, path in outputs.items()}


if __name__ == "__main__":
    main()
