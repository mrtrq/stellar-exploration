from __future__ import annotations

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE_DIR = ROOT / ".matplotlib-cache"
MPL_CACHE_DIR.mkdir(exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE_DIR))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from PIL import Image

from .models import BenchmarkReport, DetectionRun, ImageMetadata


def write_report(report: BenchmarkReport, output_path: Path, include_candidates: bool = True) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        json.dumps(report.to_dict(include_candidates=include_candidates), indent=2),
        encoding="utf-8",
    )
    return output_path


def save_overlay(image: Image.Image, run: DetectionRun, output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 7))
    ax.imshow(image.convert("RGB"))
    ax.set_title(f"{run.method}: {run.count} candidate stars")
    ax.set_axis_off()

    if run.candidates:
        xs = [candidate.x for candidate in run.candidates]
        ys = [candidate.y for candidate in run.candidates]
        ax.scatter(xs, ys, s=36, facecolors="none", edgecolors="#ef4444", linewidths=0.8)

    output_path = output_dir / f"{run.method}_overlay.png"
    fig.savefig(output_path, dpi=160, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    return output_path


def print_summary(metadata: ImageMetadata, runs: list[DetectionRun]) -> None:
    print(f"Image: {metadata.path}")
    print(f"Size: {metadata.width}x{metadata.height} ({metadata.mode})")
    for run in runs:
        print(f"{run.method}: {run.count} candidate stars")
