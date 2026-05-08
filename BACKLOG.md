# Backlog: future stellar / cosmology projects

A running list of well-scoped follow-ups, each one a focused question with
real data and a single headline number falling out at the end. Same shape
as the cluster-age project in `article/star_cluster_ages.md`.

---

## 1. How fast is the universe expanding? (Hubble's Law, 2020s edition)

**The question.** Edwin Hubble's 1929 paper started modern cosmology with
one figure: the further away a galaxy is, the faster it is moving away
from us. The slope of that line -- the **Hubble constant H<sub>0</sub>** --
sets the size, age, and expansion rate of the universe. Hubble's
original number was ~500 km/s/Mpc, off by a factor of seven from today's
value (~70 km/s/Mpc). Can we redo the measurement properly?

**The data.**
- Galaxy distances and redshifts from a curated low-redshift sample.
  Possible sources:
  - `astropy`-friendly subsets of the **NED-D** distance database.
  - **NASA-Sloan Atlas** (NSA): nearby galaxies with redshifts from SDSS.
  - **CosmicFlows-3 / CF-4** catalogues (Tully et al.) -- distances out
    to ~150 Mpc derived from Tully-Fisher and surface-brightness
    fluctuations.
  - **Pantheon+** Type Ia supernova compilation (Brout et al. 2022) for
    higher-z anchors if we want to extend the Hubble diagram.

**The plot.** Recession velocity v = c &middot; z on the y-axis,
distance d on the x-axis, log-log if we go to high z. The slope is H<sub>0</sub>.

**The answer to chase.** A clean H<sub>0</sub> in the 65-75 km/s/Mpc range,
plus a comment on the 5-sigma "Hubble tension" between local and CMB
measurements (Riess vs. Planck) -- one of the live debates in cosmology.

**Why it pairs well with the cluster project.** Cluster ages bound the
*minimum* age of the universe (a 13-Gyr globular cluster cannot live in
a 10-Gyr universe). The Hubble constant gives an *expansion-rate* age.
The two have to be consistent.

---

## 2. Why don't spinning galaxies fly apart? (Dark matter from rotation curves)

**The question.** Predict a galaxy's outer rotation speed from the stars
and gas you can see, then measure what it actually is. The discrepancy
is dark matter, in one figure.

**The data.** The **SPARC** database (Lelli, McGaugh & Schombert 2016)
publishes high-quality rotation curves and decomposed mass models for 175
disc galaxies, in plain CSV. Pick three or four galaxies of different
size and decompose: visible-only prediction vs. observed v(r).

**The answer to chase.** A factor-of-2 to factor-of-5 deficit at the
outer radii, growing with galaxy mass.

---

## 3. The cosmic distance ladder, end-to-end

**The question.** How far away is the Andromeda galaxy, measured from
our laptop?

**The data.** A three-rung ladder using only public catalogues:
1. Parallax distances to nearby Cepheid variables (Gaia DR3).
2. Period-luminosity relation (the "Leavitt law") calibrated on those.
3. Cepheids in M31 from the HST PHAT survey (Riess et al.) -- read off
   their periods and apparent magnitudes and step out to Andromeda.

**The answer to chase.** ~780 kpc, with a clear trail of how each rung's
uncertainty propagates to the next. This is the actual structure of
the Hubble-constant measurement at high precision (SH0ES collaboration).

---

## 4. The colour-magnitude diagram of the Galaxy

**The question.** What does the Milky Way's stellar population look like
when you plot every nearby star at once?

**The data.** Gaia DR3 within 200 pc of the Sun: ~10<sup>5</sup> stars
with reliable parallax. We already did a 7000-star toy version in
`hr_diagram.py`. The next step is to decompose the population (thin
disc, thick disc, halo) using kinematics from the same Gaia query.

**The answer to chase.** A density CMD, clear main sequence, white dwarf
strip, sub-giant branch; an estimate of the local stellar mass density.

---

## 5. The Milky Way rotation curve, from real data

**The question.** Replace the toy bulge + disc + halo curve in `main.py`
with a real Galactic rotation curve, derived from Gaia DR3 line-of-sight
velocities of red giants and OB stars.

**The data.** Gaia DR3 radial velocities + proper motions, transformed
into Galactocentric cylindrical coordinates.

**The answer to chase.** The familiar flat rotation curve out to ~20
kpc, plus a measurement of the local circular velocity at the Sun
(~230 km/s). Once you have v<sub>c</sub>(R), you can derive the dark
matter halo profile.

---

## Notes on tooling

- All five projects can use the same scaffolding as `cluster_ages.py`:
  cache a query in `data/`, compute, plot to `outputs/`, write up in
  `article/`.
- For projects 1-3, the network needs to reach the relevant archive
  (NED, SPARC, MAST, ESA Gaia). The cluster project's fallback
  pattern -- try live, then fall back to a clearly labelled
  physics-grounded synthetic sample -- is a reasonable template.
