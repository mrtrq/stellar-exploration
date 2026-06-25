from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ImageMetadata:
    path: str
    width: int
    height: int
    mode: str
    exif: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class StarCandidate:
    x: float
    y: float
    peak: float
    flux: float
    area: int
    signal_to_noise: float


@dataclass(frozen=True)
class DetectionRun:
    method: str
    count: int
    candidates: list[StarCandidate]
    parameters: dict[str, Any]

    def to_dict(self, include_candidates: bool = True) -> dict[str, Any]:
        result = {
            "method": self.method,
            "count": self.count,
            "parameters": self.parameters,
        }
        if include_candidates:
            result["candidates"] = [asdict(candidate) for candidate in self.candidates]
        return result


@dataclass(frozen=True)
class BenchmarkReport:
    image: ImageMetadata
    runs: list[DetectionRun]
    overlay_paths: dict[str, Path]

    def to_dict(self, include_candidates: bool = True) -> dict[str, Any]:
        return {
            "image": asdict(self.image),
            "runs": [run.to_dict(include_candidates=include_candidates) for run in self.runs],
            "overlay_paths": {
                method: str(path)
                for method, path in self.overlay_paths.items()
            },
        }
