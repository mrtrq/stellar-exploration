# Star Counting Blog Architecture

## Goal

Compare how different vision systems behave when asked to count and explain stars
in an iPhone night-sky photo, without relying on a manual human count.

The central claim to test:

> Star counting is a measurement task. General-purpose visual models can describe
> the scene, but astronomy-grounded methods should produce more defensible counts.

## Comparison Groups

| Group | Question It Answers | Output | Blog Role |
| --- | --- | --- | --- |
| ImageNet-style classifier | "What everyday category does this resemble?" | labels and confidence | weak baseline showing generic image recognition limits |
| Direct VLM | "How many stars do you see?" | prose and estimated count | tests fluent but potentially approximate reasoning |
| Classical CV detector | "How many bright blobs are present?" | candidate coordinates and count | naive measurable baseline |
| Astronomy-style detector | "How many point sources rise above background noise?" | candidate coordinates, SNR, count | stronger non-human baseline |
| Astronomy-grounded VLM | "Explain this detector evidence clearly." | prose grounded by counts and metadata | best reader-facing output |

## Initial Pipeline

```mermaid
flowchart LR
    A["iPhone star photo"] --> B["Image loader + EXIF reader"]
    B --> C["Luminance conversion"]
    C --> D["Background subtraction"]
    D --> E["Threshold components"]
    D --> F["Local maxima detector"]
    E --> G["JSON report"]
    F --> G
    E --> H["Overlay image"]
    F --> H
    G --> I["Blog analysis table"]
    G --> J["Astronomy-grounded VLM prompt"]
```

## Repository Foundation

- `stellar_counter/io.py` loads images, extracts basic EXIF, and converts RGB to luminance.
- `stellar_counter/preprocess.py` subtracts a local median background and estimates robust noise.
- `stellar_counter/detectors.py` contains the first two local baselines:
  - `threshold_components`: connected bright regions after background subtraction.
  - `local_maxima`: point-source-like peaks above a robust noise threshold.
- `stellar_counter/report.py` writes JSON and overlay PNGs.
- `stellar_counter/adapters.py` defines interfaces for future ImageNet, direct VLM, and grounded VLM integrations.
- `stellar_counter/cli.py` runs the local benchmark.

## Why No Human Count

Manual counting becomes unstable when images contain faint sources, phone noise,
hot pixels, compression artifacts, and blurred clusters. The blog should compare
machine methods against each other, then discuss uncertainty instead of pretending
there is one obvious ground-truth number.

## Suggested Blog Experiment

1. Use one original iPhone image.
2. Save a cropped version focused on the sky.
3. Run local detectors:

   ```powershell
   env\Scripts\python.exe -m stellar_counter path\to\stars.jpg --out outputs\star_count --include-candidates
   ```

4. Ask a VLM for a direct count from the same image.
5. Ask an ImageNet-trained classifier for top labels, not a count.
6. Give the detector JSON to a VLM and ask for an uncertainty-aware explanation.
7. Compare:
   - numeric count, where available
   - whether the method admits uncertainty
   - artifacts it may confuse for stars
   - usefulness for a casual astronomy reader

## Near-Term Extensions

- Add optional `photutils.DAOStarFinder` if `photutils` is installed.
- Add plate-solving metadata from astrometry.net or a local solver.
- Add crop masks to remove rooftops, trees, and phone UI.
- Add prompt templates for direct VLM and grounded VLM comparison.
- Add an ImageNet adapter using `torchvision` when model weights are available.
