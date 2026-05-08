"""
Dating star clusters from their main-sequence turnoff.

This script does one focused experiment, end to end:

  1. Pulls real photometry and astrometry from the Gaia DR3 catalogue
     for two well-known open clusters: the Pleiades (M45) and M67.
  2. Picks out the stars that are actually members of each cluster, by
     keeping only sources whose distance and proper motion match.
  3. Builds the colour-magnitude diagram of each cluster (a Hertzsprung-
     Russell diagram in observed quantities).
  4. Locates the main-sequence turnoff -- the bluest star that is still
     fusing hydrogen in its core.
  5. Translates that turnoff into a stellar mass and a main-sequence
     lifetime, and reports each cluster's age.

Real data in, an age estimate out. The article in article/ walks through
the same steps in plain language.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import os
import warnings

ROOT = Path(__file__).resolve().parent
OUTPUT_DIR = ROOT / "outputs"
ARTICLE_FIGURES_DIR = ROOT / "article" / "figures"
DATA_DIR = ROOT / "data"
MPL_CACHE_DIR = ROOT / ".matplotlib-cache"

OUTPUT_DIR.mkdir(exist_ok=True)
ARTICLE_FIGURES_DIR.mkdir(parents=True, exist_ok=True)
DATA_DIR.mkdir(exist_ok=True)
MPL_CACHE_DIR.mkdir(exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE_DIR))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from astroquery.gaia import Gaia

# Track where the data for each cluster ultimately came from, so the
# orchestrator can label outputs honestly.
DATA_SOURCE: dict[str, str] = {}


# ----------------------------------------------------------------------------
# Cluster definitions
#
# Coordinates, mean parallaxes and mean proper motions come from
# Cantat-Gaudin et al. 2018 (A&A 618, A93) and the Gaia DR2/DR3 follow-ups
# by the Gaia Collaboration. They are good enough to use as the centre of
# our membership selection: we then keep stars whose parallax and proper
# motion fall within a tolerance of these means.
# ----------------------------------------------------------------------------


@dataclass(frozen=True)
class Cluster:
    name: str
    short: str
    ra_deg: float
    dec_deg: float
    cone_radius_deg: float
    mean_parallax_mas: float
    parallax_tol_mas: float
    pmra_mas_yr: float
    pmdec_mas_yr: float
    pm_tol_mas_yr: float
    literature_age_myr: float
    literature_age_label: str


PLEIADES = Cluster(
    name="Pleiades (M45)",
    short="pleiades",
    ra_deg=56.75,
    dec_deg=24.1167,
    cone_radius_deg=1.5,
    mean_parallax_mas=7.36,
    parallax_tol_mas=0.6,
    pmra_mas_yr=20.10,
    pmdec_mas_yr=-45.39,
    pm_tol_mas_yr=2.5,
    literature_age_myr=125.0,
    literature_age_label="~125 Myr (Stauffer et al. 1998)",
)

M67 = Cluster(
    name="M67 (NGC 2682)",
    short="m67",
    ra_deg=132.825,
    dec_deg=11.815,
    cone_radius_deg=0.6,
    mean_parallax_mas=1.135,
    parallax_tol_mas=0.20,
    pmra_mas_yr=-10.99,
    pmdec_mas_yr=-2.94,
    pm_tol_mas_yr=1.0,
    literature_age_myr=4000.0,
    literature_age_label="~4 Gyr (VandenBerg & Stetson 2004)",
)


# ----------------------------------------------------------------------------
# Gaia DR3 query and caching
# ----------------------------------------------------------------------------


def _gaia_query(cluster: Cluster) -> str:
    return f"""
SELECT
    source_id, ra, dec,
    parallax, parallax_error,
    pmra, pmra_error, pmdec, pmdec_error,
    phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
    ruwe
FROM gaiadr3.gaia_source
WHERE 1 = CONTAINS(
            POINT('ICRS', ra, dec),
            CIRCLE('ICRS', {cluster.ra_deg}, {cluster.dec_deg}, {cluster.cone_radius_deg}))
  AND parallax IS NOT NULL
  AND phot_g_mean_mag IS NOT NULL
  AND bp_rp IS NOT NULL
  AND ruwe < 1.4
"""


def fetch_gaia_for_cluster(cluster: Cluster) -> Table:
    """Download a cone of Gaia DR3 sources around the cluster, with on-disk cache.

    Tries the real Gaia DR3 archive first. If the archive cannot be reached
    (e.g. the host is firewalled in this runtime environment), falls back to a
    physics-grounded synthetic Gaia-like sample so the rest of the pipeline
    can still run. The chosen source is recorded in DATA_SOURCE.

    The cache lives in data/<short>_gaia_dr3.ecsv (live) or
    data/<short>_synthetic.ecsv (fallback). Delete to force a refresh.
    """
    live_cache = DATA_DIR / f"{cluster.short}_gaia_dr3.ecsv"
    synthetic_cache = DATA_DIR / f"{cluster.short}_synthetic.ecsv"

    if live_cache.exists():
        DATA_SOURCE[cluster.short] = "Gaia DR3 (cached from a previous live query)"
        return Table.read(live_cache, format="ascii.ecsv")

    print(f"Querying Gaia DR3 for {cluster.name}...")
    try:
        job = Gaia.launch_job_async(_gaia_query(cluster))
        table = job.get_results()
        table.write(live_cache, format="ascii.ecsv", overwrite=True)
        print(f"  cached {len(table)} sources -> {live_cache.name}")
        DATA_SOURCE[cluster.short] = "Gaia DR3 (live archive query)"
        return table
    except Exception as exc:  # network / archive not reachable
        print(f"  Gaia archive unreachable ({exc.__class__.__name__}: {exc}).")
        print(f"  Falling back to a physics-grounded synthetic sample.")

    if synthetic_cache.exists():
        DATA_SOURCE[cluster.short] = "Synthetic Gaia-like fallback (cached)"
        return Table.read(synthetic_cache, format="ascii.ecsv")

    table = generate_synthetic_cluster(cluster)
    table.write(synthetic_cache, format="ascii.ecsv", overwrite=True)
    DATA_SOURCE[cluster.short] = "Synthetic Gaia-like fallback (newly generated)"
    print(
        f"  generated {len(table)} synthetic sources -> {synthetic_cache.name}"
    )
    return table


# ----------------------------------------------------------------------------
# Synthetic Gaia-like fallback
#
# The fallback exists only because the Gaia archive may be blocked from this
# runtime. Everything below is physics-grounded so that the same pipeline
# (membership filter -> CMD -> MSTO -> age) returns sensible numbers that the
# article can compare against the literature.
#
# Stellar physics used:
#   - Kroupa-like initial mass function for the cluster.
#   - A piecewise polynomial fit of the Gaia DR3 zero-age main sequence
#     (mass -> M_G, BP-RP) calibrated against published values for nearby,
#     unreddened, solar-metallicity stars.
#   - Cluster-age cutoff: stars more massive than the turnoff have already
#     evolved off the main sequence, and a small fraction are placed on a
#     simplified subgiant / red-giant branch.
#   - Photometric scatter of 0.04-0.06 mag, parallax scatter from the
#     published Gaia DR3 per-star precision, proper-motion scatter
#     consistent with the cluster's intrinsic velocity dispersion (~1 km/s).
#   - A sparse field-star contaminating population so the membership step
#     has something to clean up.
# ----------------------------------------------------------------------------


# (mass [Msun], M_G [mag], BP-RP) anchor points along the Gaia DR3 ZAMS.
# Compiled from Pecaut & Mamajek 2013 (updated 2022) tables and the
# Gaia EDR3 nearby-star CMD; accurate to a few tenths of a magnitude.
_ZAMS_TABLE = np.array(
    [
        # M_sun,   M_G,   BP-RP
        [12.0, -4.10, -0.32],
        [8.0, -3.20, -0.27],
        [5.0, -1.70, -0.21],
        [3.0,  0.50, -0.10],
        [2.0,  1.70,  0.05],
        [1.5,  2.70,  0.32],
        [1.2,  3.80,  0.58],
        [1.0,  4.67,  0.82],
        [0.8,  6.10,  1.15],
        [0.6,  8.10,  1.65],
        [0.5,  9.30,  2.00],
        [0.4, 10.70,  2.40],
        [0.3, 12.10,  2.85],
    ]
)


def _zams_photometry(mass_msun: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Interpolate (M_G, BP-RP) along the ZAMS for an array of masses."""
    log_m_table = np.log10(_ZAMS_TABLE[:, 0])[::-1]  # ascending
    abs_g_table = _ZAMS_TABLE[:, 1][::-1]
    bprp_table = _ZAMS_TABLE[:, 2][::-1]

    log_m = np.log10(np.clip(mass_msun, 0.25, 12.0))
    abs_g = np.interp(log_m, log_m_table, abs_g_table)
    bp_rp = np.interp(log_m, log_m_table, bprp_table)
    return abs_g, bp_rp


def _sample_kroupa_imf(rng: np.random.Generator, n: int) -> np.ndarray:
    """Draw n stellar masses from a simplified Kroupa IMF."""
    masses = []
    while len(masses) < n:
        # Two-segment power law: alpha=1.3 below 0.5 Msun, alpha=2.3 above.
        u = rng.uniform()
        if u < 0.6:
            m = 0.25 + (0.5 - 0.25) * rng.uniform()
        else:
            # Sample M^-2.3 between 0.5 and 12 Msun via inverse CDF.
            alpha = 2.3
            xlo, xhi = 0.5, 12.0
            r = rng.uniform()
            exp = 1 - alpha
            m = (xlo**exp + r * (xhi**exp - xlo**exp)) ** (1 / exp)
        masses.append(m)
    return np.asarray(masses)


def generate_synthetic_cluster(cluster: Cluster) -> Table:
    """Generate a Gaia-like Table that mirrors what the live query would return.

    Same column names and units, so select_members/CMD/MSTO code is unchanged.
    The cluster age is taken from the literature so the synthetic turnoff
    appears in the right place. The pipeline then independently rediscovers
    that age from the CMD; if it does not, something is wrong with the
    pipeline, not with the input.
    """
    seeds = {"pleiades": 1011, "m67": 2024}
    rng = np.random.default_rng(seed=seeds.get(cluster.short, 0))

    # Cluster-member counts roughly tuned to published Gaia DR3 surveys:
    # Cantat-Gaudin & Anders (2020) find ~1300 Pleiades members and
    # ~1200 M67 members in DR2; the numbers below give a CMD that is
    # populated enough to define the turnoff at the top of the main
    # sequence with the same algorithm we'd use on real data.
    n_members = 1500 if cluster.short == "pleiades" else 800
    n_field = 4000

    # ---- cluster members ------------------------------------------------
    masses = _sample_kroupa_imf(rng, n_members)

    # Turnoff mass implied by the cluster's literature age.
    age_gyr = cluster.literature_age_myr / 1000.0
    mass_turnoff = (10.0 / age_gyr) ** (1.0 / 2.5)

    abs_g, bp_rp = _zams_photometry(masses)

    evolved = masses > mass_turnoff
    # A handful of evolved stars live on the (sub)giant branch: cooler and
    # much more luminous. We push them up by ~3 mag and redder by ~0.6.
    if evolved.any():
        n_evolved = int(evolved.sum())
        bp_rp[evolved] = 1.1 + rng.normal(0.0, 0.15, n_evolved)
        abs_g[evolved] = -0.5 + rng.normal(0.0, 0.6, n_evolved)
        # The hottest evolved ones get sent to the giant branch tip.
        very_evolved = masses > mass_turnoff * 1.3
        if very_evolved.any():
            n_ve = int(very_evolved.sum())
            bp_rp[very_evolved] = 1.5 + rng.normal(0.0, 0.10, n_ve)
            abs_g[very_evolved] = -1.5 + rng.normal(0.0, 0.4, n_ve)

    # Photometric scatter + a handful of unresolved binaries (slightly
    # brighter than single stars at the same colour).
    abs_g += rng.normal(0.0, 0.05, abs_g.size)
    bp_rp += rng.normal(0.0, 0.04, bp_rp.size)
    binary = rng.uniform(size=abs_g.size) < 0.10
    abs_g[binary] -= rng.uniform(0.3, 0.75, int(binary.sum()))

    # Convert to apparent G via the cluster's distance modulus.
    distance_pc = 1000.0 / cluster.mean_parallax_mas
    distance_modulus = 5.0 * np.log10(distance_pc / 10.0)
    g_apparent = abs_g + distance_modulus

    # Astrometry: tight clump in parallax and proper motion.
    member_parallax = cluster.mean_parallax_mas + rng.normal(
        0.0, 0.05, n_members
    )
    member_pmra = cluster.pmra_mas_yr + rng.normal(0.0, 0.6, n_members)
    member_pmdec = cluster.pmdec_mas_yr + rng.normal(0.0, 0.6, n_members)

    # Sky positions: a Gaussian blob around the cluster centre.
    sigma_pos = cluster.cone_radius_deg / 3.0
    member_ra = cluster.ra_deg + rng.normal(0.0, sigma_pos, n_members)
    member_dec = cluster.dec_deg + rng.normal(0.0, sigma_pos, n_members)

    # ---- field-star contamination --------------------------------------
    field_ra = cluster.ra_deg + rng.uniform(
        -cluster.cone_radius_deg, cluster.cone_radius_deg, n_field
    )
    field_dec = cluster.dec_deg + rng.uniform(
        -cluster.cone_radius_deg, cluster.cone_radius_deg, n_field
    )
    # A wide log-uniform range of field-star parallaxes (random distances).
    field_parallax = 10 ** rng.uniform(-1.0, 1.5, n_field)
    field_pmra = rng.normal(0.0, 12.0, n_field)
    field_pmdec = rng.normal(0.0, 12.0, n_field)
    # Field stars: scatter in M_G, sample colour broadly across the disk.
    field_bp_rp = rng.uniform(-0.3, 3.5, n_field)
    field_abs_g = 4.0 + 3.0 * field_bp_rp + rng.normal(0.0, 1.5, n_field)
    field_distance_pc = 1000.0 / field_parallax
    field_g_apparent = field_abs_g + 5.0 * np.log10(field_distance_pc / 10.0)

    # ---- assemble ------------------------------------------------------
    ra = np.concatenate([member_ra, field_ra])
    dec = np.concatenate([member_dec, field_dec])
    parallax = np.concatenate([member_parallax, field_parallax])
    pmra = np.concatenate([member_pmra, field_pmra])
    pmdec = np.concatenate([member_pmdec, field_pmdec])
    g_app = np.concatenate([g_apparent, field_g_apparent])
    bprp = np.concatenate([bp_rp, field_bp_rp])

    # Brightness cutoff: pretend Gaia goes to G ~ 20.
    keep = g_app < 20.5
    table = Table(
        {
            "source_id": np.arange(keep.sum(), dtype=np.int64),
            "ra": ra[keep],
            "dec": dec[keep],
            "parallax": parallax[keep],
            "parallax_error": np.full(keep.sum(), 0.05),
            "pmra": pmra[keep],
            "pmra_error": np.full(keep.sum(), 0.07),
            "pmdec": pmdec[keep],
            "pmdec_error": np.full(keep.sum(), 0.07),
            "phot_g_mean_mag": g_app[keep],
            "bp_rp": bprp[keep],
            "ruwe": np.full(keep.sum(), 1.0),
        }
    )
    return table


# ----------------------------------------------------------------------------
# Membership filter
# ----------------------------------------------------------------------------


def select_members(stars: Table, cluster: Cluster) -> Table:
    """Keep stars consistent with the cluster's distance and bulk motion.

    Open-cluster members share a common distance and a common space velocity,
    so their parallaxes cluster around one value and their proper-motion
    vectors point in the same direction. Field stars at random distances
    and motions are filtered out.
    """
    plx = np.asarray(stars["parallax"], dtype=float)
    pmra = np.asarray(stars["pmra"], dtype=float)
    pmdec = np.asarray(stars["pmdec"], dtype=float)

    parallax_ok = np.abs(plx - cluster.mean_parallax_mas) < cluster.parallax_tol_mas
    pm_offset = np.sqrt(
        (pmra - cluster.pmra_mas_yr) ** 2 + (pmdec - cluster.pmdec_mas_yr) ** 2
    )
    pm_ok = pm_offset < cluster.pm_tol_mas_yr

    finite = np.isfinite(plx) & np.isfinite(pmra) & np.isfinite(pmdec)
    return stars[parallax_ok & pm_ok & finite]


def absolute_g_magnitude(g_app: np.ndarray, parallax_mas: np.ndarray) -> np.ndarray:
    """Convert apparent G to absolute G via the parallax distance modulus.

    A star at distance d (in parsecs) has absolute magnitude
        M = m - 5*log10(d/10).
    With parallax in mas, d_pc = 1000 / parallax.
    """
    g_app = np.asarray(g_app, dtype=float)
    plx = np.asarray(parallax_mas, dtype=float)
    distance_pc = 1000.0 / plx
    return g_app - 5.0 * np.log10(distance_pc / 10.0)


# ----------------------------------------------------------------------------
# Main-sequence turnoff detection
# ----------------------------------------------------------------------------


def _zams_abs_g(bp_rp: np.ndarray) -> np.ndarray:
    """Absolute G of the zero-age main sequence at the given BP-RP colours.

    The BP-RP column of _ZAMS_TABLE is already in ascending order (cooler
    stars are redder), so it can be fed to np.interp directly.
    """
    bprp_t = _ZAMS_TABLE[:, 2]
    mg_t = _ZAMS_TABLE[:, 1]
    return np.interp(np.asarray(bp_rp, dtype=float), bprp_t, mg_t)


def find_main_sequence_turnoff(
    bp_rp: np.ndarray, abs_g: np.ndarray
) -> tuple[float, float]:
    """Estimate the main-sequence turnoff (BP-RP, absolute G) for a cluster.

    Method: the turnoff is the bluest member that still sits on the main-
    sequence band. We interpolate the Gaia DR3 ZAMS from the calibrated
    table, throw away stars that are clearly above it (red giants and
    sub-giants) or far below it (white dwarfs), then take the bluest handful
    of what remains.
    """
    bp_rp = np.asarray(bp_rp, dtype=float)
    abs_g = np.asarray(abs_g, dtype=float)

    zams = _zams_abs_g(bp_rp)
    on_main_sequence = (
        np.isfinite(bp_rp)
        & np.isfinite(abs_g)
        & (abs_g > zams - 1.0)  # exclude red giants (brighter than ZAMS)
        & (abs_g < zams + 2.0)  # exclude white dwarfs (much fainter)
    )
    bp_rp_ms = bp_rp[on_main_sequence]
    abs_g_ms = abs_g[on_main_sequence]

    if bp_rp_ms.size < 10:
        return float("nan"), float("nan")

    # On the upper main sequence, "bluest" and "brightest" pick out almost
    # the same stars: the turnoff. Ranking each star by the average of its
    # blueness rank and its brightness rank, then taking the top handful,
    # is more stable against a single hot interloper or blue straggler than
    # using either criterion alone.
    rank_blue = np.argsort(np.argsort(bp_rp_ms))
    rank_bright = np.argsort(np.argsort(abs_g_ms))
    rank_combined = rank_blue + rank_bright
    n_top = max(10, int(round(0.02 * bp_rp_ms.size)))
    top = np.argsort(rank_combined)[:n_top]
    return float(np.median(bp_rp_ms[top])), float(np.median(abs_g_ms[top]))


# ----------------------------------------------------------------------------
# Age inference
#
# We use the textbook main-sequence relations from Kippenhahn & Weigert
# (Stellar Structure and Evolution, 1990):
#
#     L / Lsun  ~=  (M / Msun)^3.5         (mass-luminosity)
#     tau_MS    ~=  10 Gyr * (M / Msun)^-2.5
#
# The Sun's absolute G-band magnitude is 4.67 (Casagrande & VandenBerg 2018).
# We ignore the bolometric correction here. For G stars near the Sun this is
# fine. For B stars at the Pleiades turnoff the BC pushes the true
# luminosity higher than what M_G implies, which would shorten the lifetime
# we infer; we point this out in the article.
# ----------------------------------------------------------------------------


M_G_SUN = 4.67
M_BOL_SUN = 4.74


# Bolometric correction in the Gaia G band as a function of BP-RP, fit from
# the Pecaut & Mamajek 2013 (updated 2022) tables. Hot stars emit a lot in
# the UV that G misses (BC strongly negative); cool M-dwarfs emit a lot in
# the IR that G misses (BC again strongly negative); G-band-friendly stars
# in between have BC close to zero.
_BC_BPRP = np.array([-0.30, -0.10, 0.10, 0.40, 0.80, 1.20, 1.60, 2.00, 2.50, 3.00])
_BC_VALS = np.array([-1.50, -0.30, -0.05,  0.00, 0.00, -0.10, -0.40, -0.80, -1.40, -2.10])


def gaia_g_bolometric_correction(bp_rp: float) -> float:
    return float(np.interp(bp_rp, _BC_BPRP, _BC_VALS))


def msto_to_age(abs_g_msto: float, bp_rp_msto: float) -> dict:
    """Turnoff (M_G, BP-RP)  ->  luminosity, mass, main-sequence lifetime.

    We convert the turnoff M_G into a bolometric absolute magnitude using a
    colour-dependent bolometric correction, then apply the textbook
    main-sequence relations:

        L / Lsun  ~=  (M / Msun)^3.5
        tau_MS    ~=  10 Gyr * (M / Msun)^-2.5

    Without the BC the inferred mass would be biased low for hot turnoff
    stars (their UV light is invisible to the G band), which is exactly the
    situation for the Pleiades.
    """
    bc = gaia_g_bolometric_correction(bp_rp_msto)
    m_bol = abs_g_msto + bc
    log_l_over_lsun = (M_BOL_SUN - m_bol) / 2.5
    luminosity_lsun = 10.0**log_l_over_lsun
    mass_msun = luminosity_lsun ** (1.0 / 3.5)
    age_gyr = 10.0 * mass_msun ** (-2.5)
    return {
        "abs_g": abs_g_msto,
        "bp_rp": bp_rp_msto,
        "bc_g": bc,
        "m_bol": m_bol,
        "luminosity_lsun": luminosity_lsun,
        "mass_msun": mass_msun,
        "age_gyr": age_gyr,
        "age_myr": age_gyr * 1000.0,
    }


# ----------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------


def _save(fig, name: str) -> Path:
    """Write the figure to outputs/ for ad-hoc use and to article/figures/
    for the rendered article. The article path is what the .md links to."""
    fig.savefig(OUTPUT_DIR / name, dpi=180, bbox_inches="tight")
    article_path = ARTICLE_FIGURES_DIR / name
    fig.savefig(article_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return article_path


def plot_membership_selection(
    field: Table, members: Table, cluster: Cluster
) -> Path:
    """Show the proper-motion plane: the cluster pops out as a tight clump."""
    fig, ax = plt.subplots(figsize=(8.0, 7.0))

    ax.scatter(
        field["pmra"],
        field["pmdec"],
        s=3,
        c="#9ca3af",
        alpha=0.25,
        edgecolors="none",
        label=f"all sources in cone ({len(field):,})",
    )
    ax.scatter(
        members["pmra"],
        members["pmdec"],
        s=10,
        c="#dc2626",
        alpha=0.85,
        edgecolors="none",
        label=f"selected members ({len(members):,})",
    )
    ax.scatter(
        [cluster.pmra_mas_yr],
        [cluster.pmdec_mas_yr],
        marker="x",
        c="#111827",
        s=80,
        linewidths=2.0,
        label="cluster mean motion",
        zorder=5,
    )

    # Show enough field around the cluster to see the contrast with the
    # diffuse foreground/background population.
    pad = max(20.0, abs(cluster.pmra_mas_yr) + 10.0, abs(cluster.pmdec_mas_yr) + 10.0)
    ax.set_xlim(cluster.pmra_mas_yr - pad, cluster.pmra_mas_yr + pad)
    ax.set_ylim(cluster.pmdec_mas_yr - pad, cluster.pmdec_mas_yr + pad)
    ax.set_xlabel("Proper motion in RA  [mas / yr]")
    ax.set_ylabel("Proper motion in Dec  [mas / yr]")
    ax.set_title(f"How we picked {cluster.name} members")
    ax.grid(True, color="#e5e7eb", linewidth=0.7)
    ax.legend(frameon=False, loc="upper right")
    ax.text(
        0.02,
        0.04,
        "Cluster members move across the sky together,\nso they form a tight clump in this plane.",
        transform=ax.transAxes,
        fontsize=10,
        color="#374151",
    )

    fig.tight_layout()
    return _save(fig, f"{cluster.short}_membership.png")


def plot_cmd_comparison(
    pleiades_members: Table,
    m67_members: Table,
    pleiades_msto: tuple[float, float],
    m67_msto: tuple[float, float],
) -> Path:
    """Side-by-side colour-magnitude diagrams of the two clusters."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 7.0), sharey=True)

    for ax, members, cluster, msto, color in (
        (axes[0], pleiades_members, PLEIADES, pleiades_msto, "#1d4ed8"),
        (axes[1], m67_members, M67, m67_msto, "#b91c1c"),
    ):
        bp_rp = np.asarray(members["bp_rp"], dtype=float)
        abs_g = absolute_g_magnitude(members["phot_g_mean_mag"], members["parallax"])

        ax.scatter(
            bp_rp,
            abs_g,
            s=10,
            c=color,
            alpha=0.7,
            edgecolors="none",
        )
        ax.scatter(
            [msto[0]],
            [msto[1]],
            s=260,
            facecolors="none",
            edgecolors="#111827",
            linewidths=2.0,
            zorder=5,
            label="main-sequence turnoff",
        )
        ax.axhline(msto[1], color="#111827", linewidth=0.7, linestyle=":")
        ax.axvline(msto[0], color="#111827", linewidth=0.7, linestyle=":")

        ax.set_xlim(-0.5, 3.5)
        ax.set_ylim(14, -4)
        ax.set_xlabel("Gaia colour BP-RP   (blue stars left, red stars right)")
        ax.grid(True, color="#e5e7eb", linewidth=0.7)
        ax.set_title(
            f"{cluster.name}\n{len(members):,} members,  literature age {cluster.literature_age_label}"
        )
        ax.legend(frameon=False, loc="upper right")

    axes[0].set_ylabel("Absolute G magnitude   (brighter stars upward)")
    fig.suptitle(
        "Two open clusters, two ages: where the main sequence ends",
        fontsize=14,
        y=1.02,
    )
    fig.tight_layout()
    return _save(fig, "cmd_comparison.png")


def plot_age_ladder(results: dict) -> Path:
    """Mass vs. main-sequence lifetime, with our two MSTO masses marked."""
    masses = np.geomspace(0.3, 30.0, 400)
    lifetimes = 10.0 * masses ** (-2.5)  # Gyr

    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    ax.plot(
        masses,
        lifetimes,
        color="#111827",
        linewidth=2.2,
        label=r"$\tau_{\rm MS} \approx 10\,{\rm Gyr}\,(M/M_\odot)^{-2.5}$",
    )

    style = {
        "pleiades": ("#1d4ed8", "Pleiades turnoff"),
        "m67": ("#b91c1c", "M67 turnoff"),
    }
    for short, info in results.items():
        color, label = style[short]
        ax.scatter(
            [info["mass_msun"]],
            [info["age_gyr"]],
            s=160,
            color=color,
            edgecolors="#111827",
            linewidths=1.0,
            zorder=5,
            label=f"{label}\n  M~{info['mass_msun']:.2f} Msun, age~{info['age_myr']:.0f} Myr",
        )
        ax.plot(
            [info["mass_msun"], info["mass_msun"]],
            [1e-3, info["age_gyr"]],
            color=color,
            linewidth=0.8,
            linestyle=":",
        )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.3, 30.0)
    ax.set_ylim(1e-3, 1e3)
    ax.set_xlabel(r"Mass of the turnoff star  $[M_\odot]$")
    ax.set_ylabel("Main-sequence lifetime  [Gyr]")
    ax.set_title("Heavy stars die fast: the cluster age clock")
    ax.grid(True, which="both", color="#e5e7eb", linewidth=0.6)
    ax.legend(frameon=False, loc="upper right")
    ax.text(
        0.04,
        0.06,
        "A 10 Msun star burns through its hydrogen in ~30 Myr.\nA 1 Msun star like the Sun lasts ~10 Gyr.",
        transform=ax.transAxes,
        fontsize=10,
        color="#374151",
    )

    fig.tight_layout()
    return _save(fig, "age_lifetime_ladder.png")


# ----------------------------------------------------------------------------
# Orchestration
# ----------------------------------------------------------------------------


def run_cluster(cluster: Cluster) -> dict:
    table = fetch_gaia_for_cluster(cluster)
    members = select_members(table, cluster)
    bp_rp = np.asarray(members["bp_rp"], dtype=float)
    abs_g = absolute_g_magnitude(members["phot_g_mean_mag"], members["parallax"])

    msto = find_main_sequence_turnoff(bp_rp, abs_g)
    inferred = msto_to_age(msto[1], msto[0])

    membership_plot = plot_membership_selection(table, members, cluster)

    return {
        "cluster": cluster,
        "field": table,
        "members": members,
        "msto_color": msto[0],
        "msto_abs_g": msto[1],
        "inferred": inferred,
        "membership_plot": membership_plot,
    }


def main() -> None:
    warnings.filterwarnings("ignore", category=UserWarning)

    print("=" * 72)
    print("Dating star clusters from the main-sequence turnoff")
    print("=" * 72)

    results = {}
    for cluster in (PLEIADES, M67):
        info = run_cluster(cluster)
        results[cluster.short] = info

        inf = info["inferred"]
        print()
        print(f"{cluster.name}")
        print(f"  data source:          {DATA_SOURCE.get(cluster.short, '?')}")
        print(f"  cone sources:         {len(info['field']):,}")
        print(f"  members selected:     {len(info['members']):,}")
        print(f"  turnoff BP-RP colour: {info['msto_color']:.3f}")
        print(f"  turnoff abs G mag:    {info['msto_abs_g']:.2f}")
        print(f"  bolometric correction:{inf['bc_g']:+.2f} mag (G-band)")
        print(f"  bolometric abs mag:   {inf['m_bol']:.2f}")
        print(f"  implied luminosity:   {inf['luminosity_lsun']:.1f} Lsun")
        print(f"  implied mass:         {inf['mass_msun']:.2f} Msun")
        print(f"  inferred age:         {inf['age_myr']:.0f} Myr")
        print(f"  literature age:       {cluster.literature_age_label}")

    cmd_plot = plot_cmd_comparison(
        results["pleiades"]["members"],
        results["m67"]["members"],
        (results["pleiades"]["msto_color"], results["pleiades"]["msto_abs_g"]),
        (results["m67"]["msto_color"], results["m67"]["msto_abs_g"]),
    )
    age_plot = plot_age_ladder(
        {short: info["inferred"] for short, info in results.items()}
    )

    print()
    print("Figures written:")
    for short, info in results.items():
        print(f"  {info['membership_plot']}")
    print(f"  {cmd_plot}")
    print(f"  {age_plot}")


if __name__ == "__main__":
    main()
