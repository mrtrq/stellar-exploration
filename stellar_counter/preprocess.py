from __future__ import annotations

import numpy as np
from scipy import ndimage


def subtract_background(gray: np.ndarray, filter_size: int = 31) -> np.ndarray:
    size = max(3, filter_size)
    if size % 2 == 0:
        size += 1
    background = ndimage.median_filter(gray, size=size, mode="reflect")
    corrected = gray - background
    corrected[corrected < 0] = 0
    return corrected


def robust_noise_sigma(values: np.ndarray) -> float:
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median)))
    sigma = 1.4826 * mad
    if sigma <= 1e-8:
        sigma = float(np.std(values))
    return max(sigma, 1e-8)
