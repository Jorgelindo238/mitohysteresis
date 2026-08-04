"""Create a checksummed, read-only project snapshot before a model refactor."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TAG = "2026-07-27_pre_electrochemical_refactor"
TOP_LEVEL_FILES = (
    "README.md",
    "LICENSE",
    "pyproject.toml",
    "requirements.txt",
    "requirements-lock.txt",
)
DIRECTORIES = (
    "manuscript",
    "src",
    "analysis",
    "figures",
    "tests",
    "artifacts",
    "reviews",
)
IGNORED_PARTS = {"__pycache__", ".pytest_cache"}
IGNORED_SUFFIXES = {".pyc", ".pyo"}


def _ignore(_directory: str, names: list[str]) -> set[str]:
    return {
        name
        for name in names
        if name in IGNORED_PARTS or Path(name).suffix.lower() in IGNORED_SUFFIXES
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build_snapshot(tag: str) -> tuple[Path, Path]:
    archive_root = ROOT / "archive"
    snapshot = archive_root / tag
    if snapshot.exists():
        raise FileExistsError(f"Snapshot already exists: {snapshot}")
    snapshot.mkdir(parents=True)

    for name in TOP_LEVEL_FILES:
        source = ROOT / name
        if source.exists():
            shutil.copy2(source, snapshot / name)

    for name in DIRECTORIES:
        source = ROOT / name
        if source.exists():
            shutil.copytree(source, snapshot / name, ignore=_ignore)

    files = sorted(
        path
        for path in snapshot.rglob("*")
        if path.is_file() and path.name not in {"MANIFEST_SHA256.tsv", "SNAPSHOT_METADATA.json"}
    )
    manifest_lines = [
        f"{_sha256(path)}\t{path.relative_to(snapshot).as_posix()}" for path in files
    ]
    (snapshot / "MANIFEST_SHA256.tsv").write_text(
        "\n".join(manifest_lines) + "\n", encoding="utf-8"
    )
    metadata = {
        "tag": tag,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_root": str(ROOT),
        "file_count": len(files),
        "total_bytes": sum(path.stat().st_size for path in files),
        "purpose": (
            "Frozen state before replacing the geometry-coupled model with a "
            "minimal electrochemical control model."
        ),
    }
    (snapshot / "SNAPSHOT_METADATA.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )

    zip_path = Path(
        shutil.make_archive(
            str(archive_root / tag),
            "zip",
            root_dir=archive_root,
            base_dir=tag,
        )
    )
    return snapshot, zip_path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", default=DEFAULT_TAG)
    args = parser.parse_args()
    snapshot, zip_path = build_snapshot(args.tag)
    print(f"Snapshot: {snapshot}")
    print(f"Archive: {zip_path}")


if __name__ == "__main__":
    main()
