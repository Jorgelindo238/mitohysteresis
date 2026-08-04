"""Create title-free derivatives of the two canonical reference figures.

Figure 1 is deterministically cropped. Figure 2 is rendered title-free by its
source script and copied byte-for-byte so the canonical reference cannot
diverge through a second encoder.
"""

from __future__ import annotations

from pathlib import Path
import shutil

from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = ROOT / "figures" / "reference"
FIG2_RENDER = (
    ROOT
    / "figures"
    / "electrochemical_replan"
    / "Fig2_minimal_electrochemical_control_proposal.png"
)
FIG2_OUTPUTS = (
    REFERENCE_DIR / "Fig2_reference.png",
    REFERENCE_DIR / "Fig2_reference_minimal.png",
    ROOT / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "plos_figures" / "Fig2.png",
)


def crop_reference(
    source: Path,
    target: Path,
    *,
    top: int,
    bottom: int,
) -> Path:
    with Image.open(source) as image:
        cropped = image.crop((0, top, image.width, bottom))
        cropped.save(target, format="PNG", dpi=image.info.get("dpi", (300, 300)))
    print(f"Wrote: {target}")
    return target


def copy_reference(source: Path, target: Path) -> Path:
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    print(f"Wrote: {target}")
    return target


def main() -> dict[str, str]:
    outputs: dict[str, Path] = {
        "Fig1": crop_reference(
            REFERENCE_DIR / "Fig1_reference.png",
            REFERENCE_DIR / "Fig1_reference_minimal.png",
            top=65,
            bottom=765,
        ),
    }
    for target in FIG2_OUTPUTS:
        copy_reference(FIG2_RENDER, target)
    with Image.open(FIG2_RENDER) as image:
        prepared = image.convert("RGB")
        prepared.thumbnail((2250, 2625), Image.Resampling.LANCZOS)
        prepared.save(
            ROOT / "manuscript" / "plos_figures" / "Fig2.tif",
            format="TIFF",
            dpi=(300, 300),
            compression="tiff_lzw",
        )
    outputs["Fig2"] = REFERENCE_DIR / "Fig2_reference_minimal.png"
    return {name: str(path) for name, path in outputs.items()}


if __name__ == "__main__":
    main()
