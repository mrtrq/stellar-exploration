# Stellar

Small astronomy experiments and the foundation for a blog post comparing star
counting approaches on iPhone night-sky photos.

## Star Counting Quick Start

Use the repo virtualenv:

```powershell
env\Scripts\python.exe -m stellar_counter path\to\stars.jpg --out outputs\star_count --include-candidates
```

The command writes:

- `outputs\star_count\star_count_report.json`
- `outputs\star_count\threshold_components_overlay.png`
- `outputs\star_count\local_maxima_overlay.png`

The first implementation deliberately avoids human ground truth. It compares
repeatable machine baselines and records their assumptions so the blog can focus
on uncertainty, hallucination, and measurement quality.

See [docs/architecture.md](docs/architecture.md) for the experiment design.
