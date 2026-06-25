from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Protocol


@dataclass(frozen=True)
class ModelObservation:
    model_name: str
    task: str
    output: str
    numeric_count: int | None = None
    confidence: float | None = None


class ImageModelAdapter(Protocol):
    """Adapter for whole-image models such as ImageNet-trained classifiers."""

    model_name: str

    def analyze(self, image_path: Path) -> ModelObservation:
        raise NotImplementedError


class VisionLanguageModelAdapter(Protocol):
    """Adapter for VLM prompts that describe or estimate stars in an image."""

    model_name: str

    def describe(self, image_path: Path, prompt: str) -> ModelObservation:
        raise NotImplementedError


class AstronomyGroundedExplainer(Protocol):
    """Adapter for turning detector or plate-solving evidence into prose."""

    model_name: str

    def explain(self, image_path: Path, evidence: dict) -> ModelObservation:
        raise NotImplementedError
