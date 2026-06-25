from __future__ import annotations

import numpy as np
from scipy import ndimage

from .models import DetectionRun, StarCandidate
from .preprocess import robust_noise_sigma, subtract_background


def count_with_threshold_components(
    gray: np.ndarray,
    sigma_threshold: float = 5.0,
    min_area: int = 2,
    max_area: int = 180,
    background_filter_size: int = 31,
) -> DetectionRun:
    corrected = subtract_background(gray, filter_size=background_filter_size)
    sigma = robust_noise_sigma(corrected)
    threshold = float(np.median(corrected) + sigma_threshold * sigma)
    mask = corrected > threshold
    labels, label_count = ndimage.label(mask)
    objects = ndimage.find_objects(labels)

    candidates: list[StarCandidate] = []
    for label_id in range(1, label_count + 1):
        slc = objects[label_id - 1]
        if slc is None:
            continue
        ys, xs = np.where(labels[slc] == label_id)
        area = int(xs.size)
        if area < min_area or area > max_area:
            continue

        y_offset = slc[0].start
        x_offset = slc[1].start
        xs_full = xs + x_offset
        ys_full = ys + y_offset
        values = corrected[ys_full, xs_full]
        flux = float(values.sum())
        peak = float(values.max())
        weight_sum = max(flux, 1e-8)
        x_centroid = float((xs_full * values).sum() / weight_sum)
        y_centroid = float((ys_full * values).sum() / weight_sum)

        candidates.append(
            StarCandidate(
                x=x_centroid,
                y=y_centroid,
                peak=peak,
                flux=flux,
                area=area,
                signal_to_noise=peak / sigma,
            )
        )

    return DetectionRun(
        method="threshold_components",
        count=len(candidates),
        candidates=sorted(candidates, key=lambda candidate: candidate.peak, reverse=True),
        parameters={
            "sigma_threshold": sigma_threshold,
            "min_area": min_area,
            "max_area": max_area,
            "background_filter_size": background_filter_size,
            "estimated_noise_sigma": sigma,
            "absolute_threshold": threshold,
        },
    )


def count_with_local_maxima(
    gray: np.ndarray,
    sigma_threshold: float = 6.0,
    min_distance: int = 5,
    background_filter_size: int = 31,
) -> DetectionRun:
    corrected = subtract_background(gray, filter_size=background_filter_size)
    sigma = robust_noise_sigma(corrected)
    threshold = float(np.median(corrected) + sigma_threshold * sigma)
    neighborhood = max(3, min_distance * 2 + 1)
    local_max = corrected == ndimage.maximum_filter(corrected, size=neighborhood, mode="reflect")
    peak_mask = local_max & (corrected > threshold)
    labels, label_count = ndimage.label(peak_mask)
    objects = ndimage.find_objects(labels)

    candidates: list[StarCandidate] = []
    for label_id in range(1, label_count + 1):
        slc = objects[label_id - 1]
        if slc is None:
            continue

        ys, xs = np.where(labels[slc] == label_id)
        y_offset = slc[0].start
        x_offset = slc[1].start
        xs_full = xs + x_offset
        ys_full = ys + y_offset
        values = corrected[ys_full, xs_full]
        peak = float(values.max())
        x_center = float(xs_full.mean())
        y_center = float(ys_full.mean())
        y_int = int(round(y_center))
        x_int = int(round(x_center))

        candidates.append(
            StarCandidate(
                x=x_center,
                y=y_center,
                peak=peak,
                flux=float(corrected[max(0, y_int - 2) : y_int + 3, max(0, x_int - 2) : x_int + 3].sum()),
                area=int(xs.size),
                signal_to_noise=peak / sigma,
            )
        )

    return DetectionRun(
        method="local_maxima",
        count=len(candidates),
        candidates=sorted(candidates, key=lambda candidate: candidate.peak, reverse=True),
        parameters={
            "sigma_threshold": sigma_threshold,
            "min_distance": min_distance,
            "background_filter_size": background_filter_size,
            "estimated_noise_sigma": sigma,
            "absolute_threshold": threshold,
        },
    )
