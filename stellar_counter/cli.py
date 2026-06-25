from __future__ import annotations

import argparse
from pathlib import Path

from .detectors import count_with_local_maxima, count_with_threshold_components
from .io import load_image, luminance
from .models import BenchmarkReport
from .report import print_summary, save_overlay, write_report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Count candidate stars in a night-sky image using simple benchmark baselines."
    )
    parser.add_argument("image", type=Path, help="Path to an iPhone night-sky image.")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("outputs") / "star_count",
        help="Directory for JSON reports and overlay images.",
    )
    parser.add_argument(
        "--method",
        choices=["all", "threshold", "local-maxima"],
        default="all",
        help="Detector to run.",
    )
    parser.add_argument(
        "--include-candidates",
        action="store_true",
        help="Include every candidate coordinate in the JSON report.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    image, metadata = load_image(args.image)
    gray = luminance(image)

    runs = []
    if args.method in {"all", "threshold"}:
        runs.append(count_with_threshold_components(gray))
    if args.method in {"all", "local-maxima"}:
        runs.append(count_with_local_maxima(gray))

    overlay_paths = {
        run.method: save_overlay(image, run, args.out)
        for run in runs
    }
    report = BenchmarkReport(image=metadata, runs=runs, overlay_paths=overlay_paths)
    report_path = write_report(
        report,
        args.out / "star_count_report.json",
        include_candidates=args.include_candidates,
    )

    print_summary(metadata, runs)
    print(f"Report: {report_path}")
    for method, path in overlay_paths.items():
        print(f"{method} overlay: {path}")


if __name__ == "__main__":
    main()
