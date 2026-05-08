print("Hi")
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
from astropy.constants import G, c, h, k_B
from astropy.cosmology import Planck18


def save_figure(fig, filename: str) -> Path:
    path = OUTPUT_DIR / filename
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return path


def make_galaxy_rotation_curve() -> Path:
    """A toy Milky-Way-like rotation curve with bulge, disk, and dark halo."""
    r = np.linspace(0.2, 50.0, 600) * u.kpc

    # Approximate component masses. These are plausible Milky Way scale values,
    # chosen for intuition rather than as a precise fit to observations.
    m_bulge = 1.0e10 * u.Msun
    a_bulge = 0.7 * u.kpc

    m_disk = 6.0e10 * u.Msun
    r_disk = 3.0 * u.kpc

    m_vir = 1.1e12 * u.Msun
    r_vir = 220.0 * u.kpc
    concentration = 10.0
    r_scale = r_vir / concentration

    x_disk = (r / r_disk).decompose().value
    m_bulge_enclosed = m_bulge * (r / (r + a_bulge)) ** 2

    m_disk_enclosed = m_disk * (1.0 - np.exp(-x_disk) * (1.0 + x_disk))

    x_halo = (r / r_scale).decompose().value
    halo_norm = np.log(1.0 + concentration) - concentration / (1.0 + concentration)
    m_halo_enclosed = m_vir * (np.log(1.0 + x_halo) - x_halo / (1.0 + x_halo)) / halo_norm

    def circular_velocity(enclosed_mass):
        return np.sqrt(G * enclosed_mass / r).to(u.km / u.s)

    v_bulge = circular_velocity(m_bulge_enclosed)
    v_disk = circular_velocity(m_disk_enclosed)
    v_halo = circular_velocity(m_halo_enclosed)
    v_total = np.sqrt(v_bulge**2 + v_disk**2 + v_halo**2)

    fig, ax = plt.subplots(figsize=(9.5, 5.7))
    ax.plot(r.value, v_total.value, color="#111827", linewidth=2.6, label="total")
    ax.plot(r.value, v_bulge.value, color="#c2410c", linewidth=1.8, label="bulge")
    ax.plot(r.value, v_disk.value, color="#2563eb", linewidth=1.8, label="stellar disk")
    ax.plot(r.value, v_halo.value, color="#047857", linewidth=1.8, label="dark matter halo")

    ax.set_title("Toy galaxy rotation curve")
    ax.set_xlabel("Distance from galactic center [kpc]")
    ax.set_ylabel("Circular velocity [km/s]")
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 270)
    ax.grid(True, color="#e5e7eb")
    ax.legend(frameon=False, ncols=4, loc="upper center", bbox_to_anchor=(0.5, -0.16))
    ax.text(
        0.02,
        0.94,
        "The outer curve stays nearly flat because the halo mass keeps growing with radius.",
        transform=ax.transAxes,
        color="#374151",
        fontsize=10,
        va="top",
    )
    fig.tight_layout()
    return save_figure(fig, "galaxy_rotation_curve.png")


def make_cosmology_redshift_plot() -> Path:
    """Distances and lookback time for galaxies at different redshifts."""
    z = np.linspace(0.001, 10.0, 500)
    lookback_time = Planck18.lookback_time(z).to(u.Gyr)
    comoving_distance = Planck18.comoving_distance(z).to(u.Gpc)
    angular_diameter_distance = Planck18.angular_diameter_distance(z).to(u.Gpc)

    fig, ax_left = plt.subplots(figsize=(9.5, 5.7))
    ax_right = ax_left.twinx()

    line_lookback = ax_left.plot(
        z,
        lookback_time.value,
        color="#7c2d12",
        linewidth=2.5,
        label="lookback time",
    )[0]
    line_comoving = ax_right.plot(
        z,
        comoving_distance.value,
        color="#1d4ed8",
        linewidth=2.0,
        label="comoving distance",
    )[0]
    line_angular = ax_right.plot(
        z,
        angular_diameter_distance.value,
        color="#047857",
        linewidth=2.0,
        linestyle="--",
        label="angular diameter distance",
    )[0]

    ax_left.set_title("Redshift as a distance and time machine")
    ax_left.set_xlabel("Redshift z")
    ax_left.set_ylabel("Lookback time [Gyr]", color="#7c2d12")
    ax_right.set_ylabel("Distance [Gpc]", color="#1f2937")
    ax_left.set_xlim(0, 10)
    ax_left.set_ylim(0, 14)
    ax_left.grid(True, color="#e5e7eb")

    handles = [line_lookback, line_comoving, line_angular]
    ax_left.legend(handles=handles, frameon=False, loc="lower right")
    ax_left.text(
        0.03,
        0.93,
        "High-redshift galaxies are seen as they were billions of years ago.",
        transform=ax_left.transAxes,
        color="#374151",
        fontsize=10,
        va="top",
    )
    fig.tight_layout()
    return save_figure(fig, "cosmology_redshift.png")


def make_stellar_spectra_plot() -> Path:
    """Blackbody spectra for cool, Sun-like, and hot stars."""
    wavelength = np.linspace(100, 2500, 1000) * u.nm
    temperatures = [3500, 5778, 10000] * u.K
    colors = ["#dc2626", "#f59e0b", "#2563eb"]
    labels = ["cool red star, 3500 K", "Sun-like star, 5778 K", "hot blue star, 10000 K"]

    fig, ax = plt.subplots(figsize=(9.5, 5.7))

    for temperature, color, label in zip(temperatures, colors, labels):
        exponent = (h * c / (wavelength * k_B * temperature)).decompose().value
        spectral_radiance = (2 * h * c**2 / wavelength**5) / np.expm1(exponent)
        normalized = spectral_radiance / spectral_radiance.max()
        peak = wavelength[np.argmax(normalized)]

        ax.plot(wavelength.value, normalized.value, color=color, linewidth=2.4, label=label)
        ax.axvline(peak.value, color=color, linewidth=1.0, alpha=0.25)

    ax.axvspan(380, 700, color="#fef3c7", alpha=0.45, label="visible light")
    ax.set_title("Why star color traces temperature")
    ax.set_xlabel("Wavelength [nm]")
    ax.set_ylabel("Normalized spectral radiance")
    ax.set_xlim(100, 2500)
    ax.set_ylim(0, 1.05)
    ax.grid(True, color="#e5e7eb")
    ax.legend(frameon=False)
    ax.text(
        0.54,
        0.86,
        "Hotter stars peak at shorter wavelengths, shifting from red toward blue.",
        transform=ax.transAxes,
        color="#374151",
        fontsize=10,
        va="top",
    )
    fig.tight_layout()
    return save_figure(fig, "stellar_blackbody_spectra.png")


def main() -> None:
    figures = [
        make_galaxy_rotation_curve(),
        make_cosmology_redshift_plot(),
        make_stellar_spectra_plot(),
    ]

    print("Created figures:")
    for path in figures:
        print(f"  {path}")


if __name__ == "__main__":
    main()
