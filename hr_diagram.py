from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
OUTPUT_DIR = ROOT / "outputs"
MPL_CACHE_DIR = ROOT / ".matplotlib-cache"

OUTPUT_DIR.mkdir(exist_ok=True)
MPL_CACHE_DIR.mkdir(exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE_DIR))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

import astropy.units as u
from astroquery.gaia import Gaia


GAIA_QUERY = """
SELECT TOP 7000
    source_id,
    ra,
    dec,
    parallax,
    parallax_over_error,
    phot_g_mean_mag,
    bp_rp
FROM gaiadr3.gaia_source
WHERE parallax > 10
AND parallax_over_error > 10
AND phot_g_mean_mag IS NOT NULL
AND bp_rp IS NOT NULL
AND bp_rp BETWEEN -0.5 AND 4.0
"""


def temperature_to_color_index(temperature: u.Quantity) -> np.ndarray:
    """Approximate stellar color: hot blue stars have lower B-V values."""
    temp_kelvin = temperature.to_value(u.K)
    return -0.865 + 8540.0 / temp_kelvin


def luminosity_to_absolute_magnitude(luminosity: u.Quantity) -> np.ndarray:
    """Convert luminosity to absolute visual magnitude using the Sun as a reference."""
    solar_absolute_magnitude = 4.83
    luminosity_solar = luminosity.to_value(u.Lsun)
    return solar_absolute_magnitude - 2.5 * np.log10(luminosity_solar)


def fetch_nearby_gaia_stars():
    """Download nearby Gaia DR3 stars with reliable parallaxes.

    parallax is measured in milliarcseconds. A parallax of 10 mas means a
    distance of 100 parsecs, so parallax > 10 selects nearby stars.
    """
    print("Querying Gaia DR3...")
    job = Gaia.launch_job_async(GAIA_QUERY)
    return job.get_results()


def absolute_g_magnitude(apparent_g_mag, parallax_mas):
    """Convert apparent Gaia G magnitude into absolute G magnitude.

    Apparent magnitude is how bright a star looks from Earth.
    Absolute magnitude is how bright it would look from 10 parsecs away.
    """
    distance_pc = 1000.0 / np.asarray(parallax_mas, dtype=float)
    return np.asarray(apparent_g_mag, dtype=float) - 5.0 * np.log10(distance_pc / 10.0)


def make_gaia_hr_diagram(stars) -> Path:
    color_index = np.asarray(stars["bp_rp"], dtype=float)
    absolute_mag = absolute_g_magnitude(stars["phot_g_mean_mag"], stars["parallax"])

    fig, ax = plt.subplots(figsize=(9.8, 7.0))
    scatter = ax.scatter(
        color_index,
        absolute_mag,
        c=color_index,
        cmap="turbo",
        s=5,
        alpha=0.55,
        edgecolors="none",
    )

    ax.set_title("Real Gaia DR3 Hertzsprung-Russell diagram")
    ax.set_xlabel("Gaia BP-RP color  (blue stars on the left, red stars on the right)")
    ax.set_ylabel("Absolute Gaia G magnitude  (brighter stars are higher)")
    ax.set_xlim(-0.5, 4.0)
    ax.set_ylim(16, -5)
    ax.grid(True, color="#e5e7eb", linewidth=0.8)

    colorbar = fig.colorbar(scatter, ax=ax, pad=0.01)
    colorbar.set_label("BP-RP color")

    ax.text(
        0.04,
        0.95,
        "Each point is a real nearby Gaia star with a reliable parallax measurement.",
        transform=ax.transAxes,
        fontsize=10,
        color="#374151",
        va="top",
    )
    ax.text(
        0.09,
        0.76,
        "white dwarfs",
        transform=ax.transAxes,
        fontsize=10,
        color="#1f2937",
    )
    ax.text(
        0.63,
        0.22,
        "red giants",
        transform=ax.transAxes,
        fontsize=10,
        color="#1f2937",
    )
    ax.text(
        0.32,
        0.52,
        "main sequence",
        transform=ax.transAxes,
        fontsize=10,
        color="#1f2937",
        rotation=-30,
    )

    path = OUTPUT_DIR / "gaia_hr_diagram.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return path


def make_synthetic_hr_diagram() -> Path:
    rng = np.random.default_rng(7)

    # Main sequence stars are still burning hydrogen in their cores.
    # More massive stars are hotter and much brighter, but also shorter lived.
    main_mass = 10 ** rng.uniform(np.log10(0.18), np.log10(18.0), 1800) * u.Msun
    main_temperature = 5778 * main_mass.to_value(u.Msun) ** 0.52 * u.K
    main_luminosity = main_mass.to_value(u.Msun) ** 3.7 * u.Lsun

    # Add scatter so the synthetic stars look like an observed population.
    main_temperature *= 10 ** rng.normal(0.0, 0.035, main_mass.size)
    main_luminosity *= 10 ** rng.normal(0.0, 0.16, main_mass.size)

    # Red giants are cool at the surface but extremely luminous because their
    # outer layers have expanded to very large radii.
    giant_temperature = 10 ** rng.uniform(np.log10(3100), np.log10(5200), 230) * u.K
    giant_luminosity = 10 ** rng.uniform(np.log10(80), np.log10(9000), 230) * u.Lsun

    # White dwarfs are hot but faint: they are compact stellar remnants roughly
    # the size of Earth, so their total radiating area is small.
    dwarf_temperature = 10 ** rng.uniform(np.log10(7500), np.log10(32000), 260) * u.K
    dwarf_luminosity = 10 ** rng.uniform(np.log10(0.0005), np.log10(0.06), 260) * u.Lsun

    groups = [
        ("main sequence", main_temperature, main_luminosity, "#2563eb", 0.55, 10),
        ("red giants", giant_temperature, giant_luminosity, "#dc2626", 0.65, 18),
        ("white dwarfs", dwarf_temperature, dwarf_luminosity, "#6d28d9", 0.70, 14),
    ]

    fig, ax = plt.subplots(figsize=(9.8, 7.0))

    for label, temperature, luminosity, color, alpha, size in groups:
        color_index = temperature_to_color_index(temperature)
        absolute_magnitude = luminosity_to_absolute_magnitude(luminosity)
        ax.scatter(
            color_index,
            absolute_magnitude,
            s=size,
            c=color,
            alpha=alpha,
            edgecolors="none",
            label=label,
        )

    sun_color_index = temperature_to_color_index(5778 * u.K)
    sun_magnitude = luminosity_to_absolute_magnitude(1 * u.Lsun)
    ax.scatter(
        [sun_color_index],
        [sun_magnitude],
        s=130,
        c="#f59e0b",
        edgecolors="#111827",
        linewidths=1.0,
        marker="*",
        label="Sun",
        zorder=5,
    )

    ax.set_title("Synthetic Hertzsprung-Russell diagram")
    ax.set_xlabel("Color index B-V  (blue stars on the left, red stars on the right)")
    ax.set_ylabel("Absolute magnitude  (brighter stars are higher)")
    ax.set_xlim(-0.55, 2.15)
    ax.set_ylim(16, -10)
    ax.grid(True, color="#e5e7eb", linewidth=0.8)
    ax.legend(frameon=False, loc="lower left")

    ax.text(
        0.04,
        0.95,
        "The diagonal band is the main sequence: hotter stars are usually brighter.",
        transform=ax.transAxes,
        fontsize=10,
        color="#374151",
        va="top",
    )
    ax.text(
        0.63,
        0.20,
        "Red giants: cool but bright",
        transform=ax.transAxes,
        fontsize=10,
        color="#7f1d1d",
    )
    ax.text(
        0.08,
        0.76,
        "White dwarfs: hot but faint",
        transform=ax.transAxes,
        fontsize=10,
        color="#4c1d95",
    )

    path = OUTPUT_DIR / "synthetic_hr_diagram.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return path


def main() -> None:
    stars = fetch_nearby_gaia_stars()
    path = make_gaia_hr_diagram(stars)
    print(f"Created {path}")


if __name__ == "__main__":
    main()
