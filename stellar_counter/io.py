from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from PIL import ExifTags, Image

from .models import ImageMetadata


def load_image(path: Path) -> tuple[Image.Image, ImageMetadata]:
    image = Image.open(path)
    image.load()
    metadata = ImageMetadata(
        path=str(path),
        width=image.width,
        height=image.height,
        mode=image.mode,
        exif=_read_exif(image),
    )
    return image, metadata


def luminance(image: Image.Image) -> np.ndarray:
    rgb = np.asarray(image.convert("RGB"), dtype=np.float32) / 255.0
    return (0.2126 * rgb[:, :, 0]) + (0.7152 * rgb[:, :, 1]) + (0.0722 * rgb[:, :, 2])


def _read_exif(image: Image.Image) -> dict[str, str]:
    raw_exif: dict[int, Any] = image.getexif() or {}
    readable: dict[str, str] = {}
    for key, value in raw_exif.items():
        label = ExifTags.TAGS.get(key, str(key))
        readable[label] = str(value)
    return readable
