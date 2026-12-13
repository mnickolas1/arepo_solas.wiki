# Code

`arepo_solas` is the version of the moving-mesh code AREPO used by the SOLAS project. On top of the
public release (Weinberger et al. 2020) it adds a stellar evolution and feedback model in which
winds, supernovae (SNe), and radiation are all drawn from one set of stellar evolutionary tracks, an
on-the-fly ray-tracing radiative transfer (RT) module that runs on the Delaunay connectivity of the
Voronoi mesh, a non-equilibrium chemistry and cooling coupling through a modified
[GRACKLE](https://github.com/mnickolas1/grackle), feedback-aware timestep limiters, and a domain
decomposition that balances the extra work channels.

This page describes what each module does and where it lives. Every runtime parameter is listed on
the [Parameters](https://github.com/solas-sims/arepo_solas/wiki/Parameters) page.

**Contents**

- [At a glance](#at-a-glance)
- [Building and running](#building-and-running)
- [One timestep](#one-timestep)
- [Data structures](#data-structures)
- [Chemistry and cooling](#chemistry-and-cooling)
- [Stellar evolution tables](#stellar-evolution-tables)
- [Star particle representations](#star-particle-representations)
- [Table interpolation](#table-interpolation)
- [Wind and supernova coupling](#wind-and-supernova-coupling)
- [Radiative transfer](#radiative-transfer)
- [Star formation](#star-formation)
- [Timesteps](#timesteps)
- [Domain decomposition](#domain-decomposition)
- [Validation](#validation)
- [Prescriptions and sources](#prescriptions-and-sources)

---

## At a glance

| Component | Main flags | Source |
|---|---|---|
| Star particle framework | `STARS`, `STAR_PARTICLES=0\|1\|2`, `STAR_BINS_BITS` | `src/stars/star.c`, `star_particle.c` |
| Feedback tables and interpolation | `STAR_FEEDBACK_ACTIVE` (derived) | `src/stars/star_tables.c`, `star_interpolation.c` |
| Host cell / mesh-neighbour search | `STAR_IN_CELL`, `STAR_HOST_REFINEMENT` | `src/stars/star_density.c` |
| Winds and SNe | `WIND`, `SUPERNOVAE` (or `STAR_FEEDBACK`) | `src/stars/star_feedback.c` |
| Radiative transfer | `RADIATION`, or `RADIATION_PRESSURE`, `PHOTOELECTRIC_HEATING`, `DISSOCIATION`, `PHOTOIONIZATION` individually | `src/stars/star_radiation*.c` |
| Chemistry and cooling | `COOLING`, `USE_GRACKLE`, `GRACKLE_CHEMISTRY`, `METALS` | `src/cooling/` |
| Star formation | `USE_SFR`, `AGORA_SF`, `JEANS_SF`, `INDIVIDUAL_STAR_BY_STAR_FORMATION` | `src/star_formation/` |
| Timestep limiters | `TIMESTEP_LIMITER`, `RT_TIMESTEP`, `RT_LONG_TIMESTEP`, `TREE_BASED_TIMESTEPS` | `src/time_integration/timestep.c`, `src/stars/star_update.c` |
| Domain work channels | `DOMAIN_MEASURED_WEIGHTS` | `src/domain/` |
| Black holes | `BLACKHOLES`, `BONDI_ACCRETION`, `BH_THERMAL_FEEDBACK`, … | `src/blackholes/` |

`STAR_FEEDBACK` expands to `WIND RADIATION SUPERNOVAE`, and `RADIATION` to the four radiation
channels. The Makefile then defines the derived macros `STAR_FEEDBACK_ACTIVE` and
`STAR_RADIATION_ACTIVE` if any of their constituent channels is active, and enforces the
dependencies between options:

| Option | Requires |
|---|---|
| `STAR_FEEDBACK_ACTIVE` | `STAR_PARTICLES` |
| `STAR_PARTICLES`, `STAR_FEEDBACK_ACTIVE` | `STARS` |
| `STAR_PARTICLES` | `USE_SFR` or `STAR_FEEDBACK_ACTIVE` |
| `STAR_IN_CELL`, `STAR_HOST_REFINEMENT`, `STAR_OLD_AGE` | `STAR_FEEDBACK_ACTIVE` |
| `STAR_RADIATION_ACTIVE` | `GRACKLE_CHEMISTRY >= 2` |
| `RT_TIMESTEP` | `DISSOCIATION` or `PHOTOIONIZATION` |
| `RT_LONG_TIMESTEP`, `RT_STATISTICS` | `STAR_RADIATION_ACTIVE` |
| `IR_MOMENTUM_BOOST` | `RADIATION_PRESSURE` |
| `INDIVIDUAL_STAR_BY_STAR_FORMATION` | `USE_SFR`, `STAR_PARTICLES=2` |

`SUPERNOVAE` without `TREE_BASED_TIMESTEPS` compiles, but the SN timestep limiter then does
nothing, and a warning is issued.

```mermaid
graph TD
    STARS --> SP["STAR_PARTICLES = 0 | 1 | 2"]
    COOLING --> SFR["USE_SFR"]
    COOLING --> GRK["USE_GRACKLE"]
    GRK --> CHEM["GRACKLE_CHEMISTRY &ge; 2"]
    SFR --> SFMOD["exactly one of<br/>EEOS_SF / AGORA_SF / JEANS_SF"]
    SFR -. or .-> SP
    SP --> ISBS["INDIVIDUAL_STAR_BY_STAR_FORMATION<br/>needs USE_SFR<br/>and STAR_PARTICLES = 2"]

    subgraph CH["radiation channels"]
        RP["RADIATION_PRESSURE"] --> IRB["IR_MOMENTUM_BOOST"]
        DS["DISSOCIATION"] --> RTT["RT_TIMESTEP"]
        PI["PHOTOIONIZATION"] --> RTT
        %% invisible link, only to keep PHOTOELECTRIC_HEATING on the channel row
        PE["PHOTOELECTRIC_HEATING"] ~~~ IRB
    end

    CHEM --> SRA[["STAR_RADIATION_ACTIVE"]]
    RP ==> SRA
    PE ==> SRA
    DS ==> SRA
    PI ==> SRA

    subgraph MC["mechanical channels"]
        WIND["WIND"]
        SN["SUPERNOVAE"]
    end

    SP --> SFA[["STAR_FEEDBACK_ACTIVE"]]
    WIND ==> SFA
    SN ==> SFA
    SRA ==> SFA

    SRA --> RTOPT["RT_LONG_TIMESTEP<br/>RT_STATISTICS<br/>RT_COMM_SYNC"]
    SFA --> FBOPT["STAR_IN_CELL<br/>STAR_HOST_REFINEMENT<br/>STAR_OLD_AGE"]
```

There are two kinds of edge. A **plain arrow** is a requirement: the node it points at cannot be
used unless the node it comes from is also on. A **thick arrow** is the opposite relation — the
source switches the target on by itself, with nothing for you to set, since the Makefile defines
`STAR_FEEDBACK_ACTIVE` and `STAR_RADIATION_ACTIVE` (the double-bordered nodes) as soon as any one
of the channels feeding them is enabled. `STAR_FEEDBACK_ACTIVE` therefore arrives on its own once
you set `WIND`, but it still *requires* `STAR_PARTICLES` — which is why one arrow into it is thick
and the other plain. The dashed `or` edge is an alternative rather than a requirement:
`STAR_PARTICLES` needs either `USE_SFR` or `STAR_FEEDBACK_ACTIVE`, and the feedback chain satisfies
the second on its own, so a feedback-only run needs no star formation.

The two boxes group the feedback channels with the options that hang off a single channel; they are
not flags themselves. The umbrella flags are left out to keep the graph readable: setting
`STAR_FEEDBACK` is the same as setting `WIND`, `RADIATION` and `SUPERNOVAE`, and `RADIATION` the
same as setting the four radiation channels.

A few rules the graph cannot carry:

- Exactly one cooling model, `PRIMORDIAL_COOLING` or `USE_GRACKLE`, and each requires `COOLING`.
- Exactly one star formation model, and `EEOS_SF` requires `PRIMORDIAL_COOLING` — so it cannot be
  combined with GRACKLE, and `INDIVIDUAL_STAR_BY_STAR_FORMATION` still needs one of the three set
  even though it replaces the spawning routine.
- `LOW_TEMP_COOLING` requires `PRIMORDIAL_COOLING`.
- `RT_TIMESTEP` needs `DISSOCIATION` **or** `PHOTOIONIZATION`, not both, even though the graph
  draws an arrow from each.
- `SUPERNOVAE` without `TREE_BASED_TIMESTEPS` compiles, but the SN timestep limiter then does
  nothing, and a warning is issued.
- `RT_LONG_TIMESTEP` with `CREATE_FULL_MESH` warns, since the mesh is then rebuilt every step
  anyway and no cost is saved.
- `STARS` and `BLACKHOLES` are rejected together with `GENERATE_GAS_IN_ICS`, `READ_DM_AS_GAS`,
  `COMBINETYPES` or `TILE_ICS`.
---

## Building and running

**Build.** Copy `Template-Config.sh` to `Config.sh` and `Template-Makefile.systype` to
`Makefile.systype`, select a `SYSTYPE`, then `make`. `check.py` runs over the sources to catch
options that are used but not declared; options deliberately absent from `Template-Config.sh` are
listed in `defines_extra`.

**Input files.** Beyond the usual initial conditions, a feedback run needs

| Parameter | File |
|---|---|
| `StarTablesFile` | HDF5 stellar feedback tables, produced by [stellar_feedback_support](https://github.com/mnickolas1/stellar_feedback_support) |
| `GrackleDataFile` | CLOUDY metal cooling tables shipped with GRACKLE |
| `TreecoolFile` | UV background table, only with `PRIMORDIAL_COOLING` |

`AGORA/Config.sh` and `AGORA/param.txt` are a complete worked example: an isolated Milky Way-mass
disc with `STAR_PARTICLES=1`, winds, SNe, all four radiation channels, `RT_LONG_TIMESTEP` and
measured domain weights.

---

## One timestep

The feedback modules are called from `src/main/run.c` through the two public AREPO hooks. The order
matters: hosts and neighbours must be known before anything is deposited, mechanical feedback goes in
before the fluxes are computed, and the thermochemistry closes the step.

```
calculate_non_standard_physics_prior_mesh_construction()
    sfr_create_star_particles()        spawn star particles (or individual_starbystar_formation)
    star_in()                          open the stars module for this step
    star_update_timesteps()            stellar timesteps and time bins
    star_prep()                        interpolate the tables; fill the feedback buffers
    star_density()                     host cell, mesh neighbours, Hsml, neighbour mass/volume
    bh_*()                             black hole accretion and thermal feedback

  create_mesh(); exchange_primitive_variables_and_gradients()

    star_feedback()                    wind and SN deposition on the mesh  (WIND | SUPERNOVAE)

  compute_interface_fluxes(); update_primitive_variables()

calculate_non_standard_physics_end_of_step()
    star_radiation()                   ray tracing, absorption, per-cell rates
    star_perform_end_of_step_physics() apply the accumulated feedback buffers to the cells
    star_exit()                        close the stars module
    cooling_and_starformation()        GRACKLE: chemistry and cooling with the RT rates
```

Feedback is never written straight into the conserved variables. Each event adds its mass, metals,
momentum and total energy to per-cell buffers (`SphP[i].StarMassFeed`, `StarChemFeed[]`,
`StarMetalsFeed`, `StarMomentumFeed[3]`, `StarEnergyFeed`), and the buffers are folded into the
conserved variables when the cell closes its own step. 

Every event evaluates the cell state as conserved variables *plus* current buffers, so it sees the deposits of all events processed before
it: the result is the same as applying the events one after another directly to the cell, with the
update deferred to the cell's own timestep.

A host cell may contain several stars, in which case their contributions are summed. This neglects
momentum cancellation and the non-linear interaction of nearby sources, but keeps the routines
simple and fast.

---

## Data structures

**`Star_Particle_Data` (`SP`, `src/stars/star.h`)** — one entry per star particle, indexed by
`P[i].StarID`; use the `SPP(i)` and `PPS(i)` macros to move between `P` and `SP`. Holds `InitMass`,
`FormTime`, `Metallicity`, `Age`/`PreAge` in years, the activity flags `Active` and `WithFeedback`,
the host bookkeeping (`Hsml`, `NgbsMass`, `NgbsVolume`, `HostHydroBin`, `TimeBinStar`), the
per-step `MechanicalFeedback`, and, in the population modes, the bin occupation numbers
`NumOfStarsInBins[NBINS]`.

**`Star_Interpolate` / `Star_Feedback` / `Mechanical_Feedback`** — the three stages of a star's
output in a step: raw interpolated table values, the per-star budget over `dt` with its evolutionary
`Stage`, and the budget as handed to the deposition routines together with the star's position and
velocity. `Mechanical_Feedback_Events` is the per-rank event list consumed by `star_feedback()` and
`star_radiation()`.

**Per-cell fields (`SphP`, `src/main/allvars.h`)** — `Host` counts the stars hosted by the cell; the
`Star*Feed` buffers above receive the deposits; `RTCost` records ray–cell crossings for the domain
decomposition; `OpacityScaling[CHANNELS]`, `H2ShieldAlpha` and `H2ShieldB5` cache the per-cell
opacities; `AbsorbedPE`, `AbsorbedH2Line` and `AbsorbedIonizing[]` accumulate absorbed energy and
photons, which are converted into `PE_VolHeatingRate`, `H2_DissociationRate`, `IonizationRate[]` and
`IonHeatingRate[]`; `RT_Timestep` carries the radiation timestep constraint.

**`RayPacket` (`src/stars/star_radiation.h`)** — a ray is fully described by the cell it occupies
plus its entry point into that cell, because a Voronoi cell is exactly the intersection of the
half-spaces defined by its face neighbours. The packet carries the source ID, the current cell, the
position relative to that cell's generator, the unit direction, the accumulated path length `t` and
its cap `t_maximum`, the HEALPix `nside` and pixel, the `active_bands` bitmask, `Radiated[WAVEBANDS]`
(energy and photons), and the accumulated H<sub>2</sub> column `N_H2` with the LW line-absorbed
fraction `A_H2`. It is kept deliberately small, since it is what crosses MPI ranks.

**Snapshot output.** `StarIDs`, `StarInitMass`, `StarFormTime` and `StarMetallicity` for star
particles; chemical abundances are written as passive scalars.

---

## Chemistry and cooling

Non-equilibrium primordial chemistry and radiative cooling come from GRACKLE (Smith et al. 2017).
`GRACKLE_CHEMISTRY` maps directly onto GRACKLE's `primordial_chemistry`: 0 for equilibrium cooling,
1 for atomic H and He, 2 adding H<sub>2</sub> and its formation channels, 3 adding deuterium. The RT
module acts on H<sub>2</sub> as well as on H and He and therefore requires at least 2. Tabulated
metal cooling (CLOUDY), a UV background with optional self-shielding (`UV_BACKGROUND`), and
dust-related heating and cooling are available as in the public library.

Each cell stores the mass fractions of the tracked species plus the total metal mass fraction, and
these are advected conservatively with the mass fluxes across faces as passive scalars. The electron
abundance is *not* advected independently — it is recovered from the other species by charge
conservation, which avoids large advection errors. Feedback changes the composition locally on top of
the advection: winds and SNe return H, He and metals, and the radiation field updates the ionisation
and molecular state.

**Dust** is not followed explicitly. `src/cooling/dust.c` implements the Rémy-Ruyer et al. (2014)
broken power law for the dust-to-gas mass ratio, assuming O/H $\propto Z$:

$$
\mathcal{D}^{-1}(Z) =
\begin{cases}
162\,(Z/Z_\odot)^{-1.00}, & Z/Z_\odot \ge 0.257,\\
9.12\,(Z/Z_\odot)^{-3.10}, & Z/Z_\odot < 0.257.
\end{cases}
$$

The same function supplies the RT dust opacities and the dust density passed to the chemical network,
so the radiation field and H<sub>2</sub> formation on grains cannot disagree about how much dust a
cell holds.

### Changes in the GRACKLE fork

| Change | Why |
|---|---|
| Metal-free hydrogen mass fraction and D/H read per cell from the advected abundances, instead of being global constants | the end-of-cycle renormalisation otherwise drags the composition back towards the constants; it now enforces the mass budget only |
| H<sub>2</sub> pumping heat deposited from the RT module | the dissociating and non-dissociating decay branches are accounted for separately (see [Deposition](#deposition)) |
| Wolcott-Green & Haiman (2019) shielding applied to the UV background only | rates from the RT module arrive pre-shielded and must not be attenuated twice |
| H<sub>2</sub> photoionisation (H<sub>2</sub> + $\gamma \rightarrow$ H<sub>2</sub><sup>+</sup> + e<sup>-</sup>) added | puts it on the same footing as He I and He II |
| Independent photoheating rates for every ionising species | brings the heating rates into consistency with the ionisation rates |

---

## Stellar evolution tables

All feedback channels are interpolated from one table set on a $(Z, m, a)$ grid, so that the mass,
momentum, energy and photons a star returns stay mutually consistent over its life. The tables are
generated by [stellar_feedback_support](https://github.com/mnickolas1/stellar_feedback_support) and
read once at start-up by `load_star_tables()`.

**Tracks.** PARSEC v2.0 (Nguyen et al. 2022; Costa et al. 2025): 13 initial metallicities from
$Z = 10^{-11}$ to $0.03$ and 32 initial masses over $2 \le M_i/M_\odot \le 120$. Evolution starts on
the main sequence, taken as the first age at which nuclear burning is active and the central hydrogen
abundance has dropped below 99 % of its initial value, so the pre-main-sequence phase is skipped.
Tabulated per track and age: stellar radius, effective temperature, wind mass-loss rate, and surface
H, He and metal mass fractions.

**Wind velocity** is assigned along each track by spectral class and evolutionary stage, with smooth
transitions between regimes so that the predicted wind momentum has no discontinuities:

| Regime | $v_w$ |
|---|---|
| $2 \le M_i/M_\odot \le 10$ | 100 km s<sup>-1</sup> on the main sequence, falling smoothly to 10 km s<sup>-1</sup> on the giant branch |
| $M_i > 10\,M_\odot$, cool supergiants | 20 km s<sup>-1</sup> |
| $M_i > 10\,M_\odot$, hot main sequence, $\log_{10}(T_{\rm eff}/{\rm K}) \simeq 4.0$ | 1000 km s<sup>-1</sup> |
| Wolf–Rayet, surface $X_s < 0.3$ | up to 2000 km s<sup>-1</sup> |

**SN yields** are tabulated above $14\,M_\odot$ and classified by final fate: core-collapse (CCSN),
pulsational pair-instability (PPISN) and pair-instability (PISN) events produce ejecta; failed SNe
(FSN) and direct collapse to a black hole (DBH) produce nothing. Stars above `LOWEST_MASS_SN`
$= 8\,M_\odot$ may explode, and for $8 \le M_i/M_\odot < 14$ the ejecta are scaled linearly in mass
from the lowest tabulated model,

$$
m_{{\rm ej},k}(M_i) = \frac{M_i}{14\,M_\odot}\, m_{{\rm ej},k}(14\,M_\odot), \qquad
k \in \{{\rm tot},\,{\rm H},\,{\rm He},\,Z\}.
$$

Every event carries the canonical `SN_ENERGY` $= 10^{51}$ erg; a per-event energy that varies with
progenitor mass would be a drop-in replacement.

**Atmospheres.** Band fluxes come from OSTAR2002 and BSTAR2006 (non-LTE, TLUSTY; Lanz & Hubeny 2003,
2007) over $15\,000 \le T_{\rm eff}/{\rm K} \le 55\,000$, $1.75 \le \log g \le 4.75$, and from ATLAS9
(LTE; Castelli & Kurucz 2003) over $3\,500 \le T_{\rm eff}/{\rm K} \le 15\,000$. At every age the
grids are interpolated in $(\log Z, \log T_{\rm eff}, \log g)$, with $\log g$ from the tabulated mass
and radius. The two families are interpolated separately so that LTE and non-LTE models are never
mixed, points outside a grid take the nearest model rather than an extrapolation, and TLUSTY takes
priority inside its range, handing over to ATLAS9 across a window from $15\,000$ K to $\simeq 9\,900$
K. Each spectrum is integrated over the eight [band edges](#frequency-bands) and stored as both an
energy flux and a photon flux.

**File layout.** `StarTablesFile` is an HDF5 file with top-level `LOGZ_VALUES` and `LOGM_VALUES`, and
one group per track, `Z=<z>/M=<m>`, holding:

| Dataset | Content |
|---|---|
| `Age`, `FractionalAge` | age along the track, in years and as $a/\tau$ |
| `logRadius`, `logTemperature` | stellar radius and $T_{\rm eff}$ |
| `logMassLossRate`, `logWindVelocity` | wind budget |
| `X`, `Y`, `Z` | surface mass fractions |
| `logEnergy`, `logPhotons` | `[N][WAVEBANDS]` emergent fluxes |
| `SN_MassLoss`, `SN_X`, `SN_Y`, `SN_Z` | ejecta mass and composition, per $(Z, m)$ |

Everything except the mass fractions spans many orders of magnitude and is stored as a base-10
logarithm. `check_waveband_dataset()` validates the shape of the band datasets on read.

The table set is a choice, not a requirement of the model: the feedback machinery reaches the stellar
physics only through quantities tabulated on the $(Z, m, a)$ grid, so other tracks or atmosphere
grids can be substituted with the hydrodynamics and the coupling held fixed. The ionising output and
the SN progenitor mass range are the quantities most sensitive to that choice.

---

## Star particle representations

`STAR_PARTICLES` selects how a particle maps onto the tables.

| Mode | Particle represents | Sampling | Intended for |
|---|---|---|---|
| `0` | an unresolved stellar population | each mass bin drawn as an independent Poisson deviate with mean $M\int_{\rm bin}\xi\,{\rm d}m \big/ \int m\,\xi\,{\rm d}m$ | populations where only the expectation matters |
| `1` | an unresolved stellar population | masses drawn from the IMF until the particle mass is reached, the last draw accepted or rejected by stop-nearest | $M \sim 10^3$–$10^4\,M_\odot$ |
| `2` | a single star | none | star-by-star runs |

`IMF` selects Kroupa (2001) `0`, Chabrier (2003) `1` — both in the piecewise continuous form of
Maschberger (2013) — or Salpeter (1955) `2`. `imf()` in `src/stars/star_particle.c` is the single
dispatch point, so another IMF (a top-heavy Population III one, say) is a few lines.

In both population modes the particle is discretised onto `NBINS` $= 265$ fixed mass bins spanning
$0.1 \le m/M_\odot \le 120$. The binning is non-uniform by design: coarse below $8\,M_\odot$ and
refined across 8–25 $M_\odot$, where SN progenitors are most numerous. Bins are populated once —
at start-up for stars in the initial conditions, or immediately after a particle forms — and the
occupation numbers $N_i$ are then carried for the rest of the run. `STAR_BINS_BITS` stores them in 8,
16 or 32 bits; `store_bin_counts()` terminates with a message naming the offending bin if a counter
would overflow a feedback-producing bin.

Mode `1` conserves mass particle by particle to within the mass of the last star drawn. Noise is
negligible in the well-populated low-mass bins, while the sparsely populated high-mass bins keep the
stochasticity of a real population. Each bin is represented by its IMF-weighted mean mass,

$$
\langle m \rangle_i = \frac{\int_{m_i}^{m_{i+1}} m\,\xi(m)\,{\rm d}m}{\int_{m_i}^{m_{i+1}} \xi(m)\,{\rm d}m},
$$

computed once at start-up. `star_particle_feedback()` then assembles the particle budget bin by bin:
each occupied bin evaluates the tables at its mean mass and at the metallicity and age shared by the
whole particle, and the single-star result is weighted by the occupation number and summed,

$$
Q = \sum_i N_i\, q\!\left(Z, \langle m \rangle_i, a\right),
$$

for any extensive quantity $q$ (wind mass and momentum, ejecta mass, SN energy, band energies and
photons). At $M \sim 10^2\,M_\odot$ the particle mass becomes comparable to the most massive stars
and the population modes misrepresent the top of the IMF; that is the regime for mode `2`, where
`star_feedback_compute()` is called once with the star's own mass and no sum is needed.

---

## Table interpolation

`star_feedback_compute()` (`src/stars/star_interpolation.c`) turns $(Z, m, a, \Delta t)$ into a
`Star_Feedback` budget. The lifetime $\tau(Z,m)$ is the final age of the track, interpolated linearly
in log-log space against $m$ and then $Z$, and comparing it with the age and the step assigns a stage:

| `Stage` | Condition | Produces |
|---|---|---|
| `STAR_MS` | $a + \Delta t \le \tau$ | wind and radiation |
| `STAR_SN` | $a \le \tau < a + \Delta t$ | SN ejecta and energy, if the fate is an explosion |
| `STAR_POST_SN` | $a > \tau$ | nothing; the star leaves the feedback loop |

`STAR_MS` is a loose label: it covers the whole tabulated track, post-main-sequence phases included.
Stars below `LOWEST_MASS_SN` and those whose tabulated fate is FSN or DBH pass through `STAR_SN`
silently.

Tracks are evaluated at a common **fractional age** $f = a/\tau$ rather than a common absolute age.
Stars of different mass and metallicity evolve on very different timescales, so interpolating at
fixed absolute age would mix bracketing tracks caught at different evolutionary phases; at fixed
fractional age both members of a bracketing pair sit at a comparable phase.

- Mass-loss rate, wind velocity, radius and band fluxes: interpolated in their logarithms, linearly
  in $f$, then log-log against $m$ and $Z$. If one bracketing value is zero its logarithm is
  undefined, and the nearer value is taken instead.
- Wind H, He and metal fractions: interpolated linearly in the fractions themselves, against $f$,
  $\log_{10} m$ and $\log_{10} Z$. Each step applies the same weights to all three, so they keep
  summing to unity and the species losses add up to the total mass loss by construction.
- Outside the tabulated range in $Z$, $m$ or $f$: all properties clamp to the end value.
- SN yields: interpolated linearly in value against $\log_{10} m$ then $\log_{10} Z$, and only when
  both bracketing entries have non-zero ejecta; otherwise the nearer entry is taken. The explosion
  energy is never interpolated.

The yield rule puts the boundary between exploding and non-exploding progenitors at the midpoint of
the bracketing interval in $\log_{10} m$ or $\log_{10} Z$: a star either explodes with its full ejecta
and energy, or not at all.

The step budget then follows as $m_w = \dot{M}\Delta t$, $m_{w,{\rm H}} = X_s m_w$ and likewise for
He and metals, $p_w = m_w v_w$, and per band
$E_w = 4\pi R^2 F^E_w \Delta t$, $N_w = 4\pi R^2 F^N_w \Delta t$. `units_for_feedback()` converts to
code units. In `STAR_MS` the yields are still evaluated, but only to tell the
[SN timestep limiter](#timesteps) whether an explosion is coming.

---

## Wind and supernova coupling

`star_density()` finds, for each active star, the nearest mesh-generating point — the **host cell** —
and the cells sharing a Voronoi face with it, the **mesh neighbours** (typically $\sim 20$). That set
differs in general from the one a smoothing-length neighbour search returns (Smith et al. 2018).
`STAR_HOST_REFINEMENT` additionally refines host cells towards `StarsPerCellRefinement` stars per
cell.

With `STAR_IN_CELL` the source sits at the generating point of the host and all stars in that cell
are superposed into one source; without it, each star injects and radiates from its own position.
`STAR_IN_CELL` is the cheaper and better-conditioned path, for the reasons in the next section.

### Geometric coupling

In a quasi-Lagrangian code the resolution elements trace the local density, so they surround a source
anisotropically. Weighting by mass or by a kernel then biases deposition towards dense gas, where
energy is overcooled and radiated away, under-couples the diffuse channels through which energy and
momentum actually escape, and does not in general give zero net momentum. The scheme of Hopkins et
al. (2018a), implemented on the Voronoi mesh by Smith et al. (2018) and followed here, fixes both by
weighting neighbours by solid angle and normalising the vectors hemisphere by hemisphere.

`compute_face_weights()` assigns each mesh neighbour $j$ a normalised vector weight

$$
\bar{w}_j = \frac{w_j}{\sum_k |w_k|}, \qquad
w_j^a = \omega_j \sum_{\pm} (\hat{x}^{\pm}_j)^a f^{\pm}_a,
$$

with $a = x,y,z$; $\omega_j$ the solid angle of the shared face as seen from the source;
$\hat{x}^{\pm}_j$ the positive and negative projections of the unit vector from the source to
neighbour $j$'s generating point; and $f^{\pm}_a$ factors that rescale each hemisphere to carry the
same total axial weight, whatever the actual distribution of solid angle between them. The net weight
along each axis then cancels identically, so the scheme is momentum-conserving by construction. It
needs both hemispheres of every axis populated, which holds whenever the generating points of the
mesh neighbours form a convex hull containing the source.

$\omega_j$ is the exact solid angle of a disc of area $A_j\cos\theta_j$ viewed face-on from $|d_j|$,
with $A_j$ the face area and $d_j$ the source-to-face-centroid vector. Since the source lies inside
the host, whose faces form a closed surface, the faces together cover $4\pi$. Putting the source on
the host generator buys two things: each Voronoi face perpendicularly bisects the segment joining the
two generators it separates, so $\cos\theta_j = |x_j|/(2|d_j|)$ and $\hat{x}_j = \hat{n}_j$ exactly
and the face normal is never formed; and the weights then depend only on the mesh, so they are
computed once per host cell and reused by every star in it. Convexity is automatic, because a
generator always lies inside the convex hull of its face neighbours'.

The weights satisfy

$$
\sum_j |\bar{w}_j| = 1, \qquad \sum_j \bar{w}_j = 0,
$$

so the scalar shares $|\bar{w}_j|$ distribute mass, metals and energy without loss, and kicks along
$\bar{w}_j$ add no net linear momentum.

### Winds

Winds are deposited directly, with no subgrid treatment of the wind bubble: over a step the star
loses $m_w$ carrying radial momentum $p_w$ in its rest frame, and in the population modes both are
summed over the stars of the particle, so the effective $v_w \equiv p_w/m_w$ need not match the
tabulated velocity of any one star. H, He and metals follow the mass with the same weights and are
deposited neutral.

Each neighbour takes a share $|\bar{w}_j|$ of the wind mass, moving with the star's velocity plus a
radial component $v_w$ along $\bar{w}_j$:

$$
m_{f,j} = m_j + |\bar{w}_j| m_w, \qquad
\mathbf{p}_{f,j} = m_j \mathbf{V}_j + |\bar{w}_j| m_w \mathbf{V}_* + p_w \bar{w}_j, \qquad
E_{f,j} = E_j + \tfrac{1}{2} |\bar{w}_j| m_w \left( \mathbf{V}_* + v_w \frac{\bar{w}_j}{|\bar{w}_j|} \right)^2 .
$$

The host itself is untouched. The kinetic energy dissipated as the wind merges inelastically with
each neighbour's gas is thermalised directly into internal energy. Summed over neighbours this
deposits exactly $m_w$, $m_w\mathbf{V}_*$ and $\tfrac{1}{2}m_w(V_*^2 + v_w^2)$; the cross terms
cancel. At galaxy-scale resolution this channel is weak and acts mainly as metal enrichment —
properly resolving fast winds is left for future work (Pittard et al. 2021).

### Supernovae

`star_feedback()` first tests whether the remnant is resolved, and injects in the host alone if it
is:

$$
r_h \le \frac{r_{\rm sh}}{10}, \qquad r_{\rm sh} = 22.6\ {\rm pc}\ E_{51}^{0.29}\, n^{-0.42},
$$

with $r_{\rm sh}$ the shell radius at the end of the Sedov–Taylor (ST) phase (Kim & Ostriker 2015)
and $r_h = (3V_h/4\pi)^{1/3}$ the host radius from its volume. When the test passes, the remnant
spans several cells, so the hydrodynamic solver captures the energy-conserving expansion and its
conversion of thermal into kinetic energy itself: mass, metals and the full $E_{\rm SN}$ go into the
host as thermal energy with no directed momentum, and the rest of the routine runs for the wind
channel only.

Otherwise the remnant is unresolved and the SN couples to the mesh neighbours as a radial momentum
kick, each taking $|\bar{w}_j|$ of the ejecta plus $p_{\rm SN}\bar{w}_j$. A fraction of the host mass
is swept up with the ejecta and redistributed to the neighbours (Kimm & Cen 2014), standing in for
the gas the unresolved blast wave would sweep:

$$
\Delta m_h = f_{\rm sh} \min\left(M_{\rm sh}, m_h\right), \qquad
M_{\rm sh} = 1680\,M_\odot\, E_{51}^{0.87} n^{-0.26},
$$

with $M_{\rm sh}$ the ST shell mass and $f_{\rm sh} = $ `SN_HostShellSweepFrac` $\le 0.9$ (0.1 in the
AGORA example). Two guards keep a host from being emptied: the cap on $f_{\rm sh}$ stops one event
removing more than 90 % of it, and a host processing several events in one step must still retain
10 % of the mass it started that step with. The swept mass leaves the host with the host's velocity
and specific internal energy, so the host–neighbour exchange is itself conservative. The host
receives nothing else on this path.

The kick magnitude is fixed by requiring that the coupling conserve total energy given $E_{\rm SN}$,
of which the thermal partition $\Delta U_{\rm SN,th} = f_{\rm th}E_{\rm SN}$ with $f_{\rm th} = 0.72$
is set to the analytic value. The third neighbour loop solves the resulting quadratic
$\alpha p_e^2 + \beta p_e + \gamma = 0$:

$$
p_e = \frac{-\beta + \sqrt{\beta^2 - 4\alpha\gamma}}{2\alpha}, \qquad
\alpha = \sum_j \frac{|\bar{w}_j|^2}{2 m_{f,j}}, \qquad
\beta = \sum_j \frac{\bar{w}_j \cdot \tilde{\mathbf{p}}_j}{m_{f,j}}, \qquad
\gamma = \Delta U_{\rm SN,th} - E_{\rm SN},
$$

where $\tilde{\mathbf{p}}_j$ is the momentum neighbour $j$ would hold after absorbing its share of
the ejecta and swept mass with no kick. With $\alpha > 0$ and $\gamma < 0$ for $f_{\rm th} < 1$ the
discriminant is positive and exactly one root is positive.

Energy conservation holds only while radiative losses are negligible. Past the cooling radius the
remnant radiates most of its thermal energy on a cooling time short compared with its dynamical time,
the expansion becomes momentum-conserving, and the radial momentum saturates. The kick is therefore
capped at the terminal momentum of Kimm & Cen (2014),

$$
p_{\rm SN} = \min\left(p_e,\, p_t\right), \qquad
p_t = 3\times 10^5\,M_\odot\,{\rm km\,s^{-1}}\ E_{51}^{16/17}
\left(\frac{n_{\rm H}}{{\rm cm^{-3}}}\right)^{-2/17} Z_{\rm sol}^{-0.14},
$$

with $Z_{\rm sol} = \max(Z/Z_\odot, 0.01)$, and $n_{\rm H}$ and $Z$ averaged over the mesh neighbours
with the same $|\bar{w}_j|$ that distribute the ejecta, so the cap reflects the medium the remnant
actually expands into. When the cap bites, $\Delta U_{\rm SN,th}$ is still deposited in full while
the kinetic part falls short of $E_{\rm SN} - \Delta U_{\rm SN,th}$; the shortfall is the energy
radiated during the unresolved cooling phase. What happens to the thermal energy afterwards is left
to the hydro and cooling solvers: where the expansion is resolved it drives further expansion and
converts to kinetic energy self-consistently, and where it is not it is radiated away promptly, with
the correct asymptotic impulse already delivered.

Deposition runs as up to four loops over the mesh neighbours: two to build and normalise the face
weights, a third to solve for the capped kick, and a fourth to deposit mass, metals, momentum and
energy, with MPI communication updating cells owned by other ranks.

---

## Radiative transfer

`star_radiation()` propagates radiation along discrete rays traced through the Voronoi tessellation,
using the Delaunay connectivity to step from cell to cell. It follows Abel & Wandelt (2002) and Wise
& Abel (2011), with the chemistry coupling of Baczynski et al. (2015) and the unstructured-mesh
traversal of Camps et al. (2013).

```
update_opac()                       per-cell opacities: dust, H2 lines, H I / H2 / He I / He II
init_rays(), ray_comms_init()       sources -> 12 HEALPix rays each, onto the work stack
  take the next ray from the stack <------------------------------+
    enter cell: split if undersampled                             |
    find the exit face, next cell, path length from the bisectors  |
    attenuate; deposit radiation pressure, photoelectric heating,  |
      H2 dissociation, photoionisation and photoheating           |
    bands depleted? escaped? max distance? ----------------- no ---+
                        | yes
    ray ends; buffer for MPI if the next cell is remote
  stack empty -> exchange buffered rays, repeat until none remain
rt_rates_consume()                  absorbed energy/photons -> volumetric and per-ion rates
```

Rays start from the generating points of the host cells. The mesh is rebuilt every ray-tracing step.
Each ray carries energy *and* photon number because the two drive different processes — grain heating
and momentum from the energy absorbed, dissociation and ionisation from the photons — and are
attenuated by different optical depths. Photon numbers are tracked only in the Lyman–Werner (LW) and
ionising bands.

### Frequency bands

Dust absorbs and scatters in every band; H<sub>2</sub> lines absorb only in LW; an ionising channel
absorbs in every band whose lower edge lies above its threshold. `BandChannels[]` in
`star_radiation.h` is the authoritative table.

| Band | $E_{\rm min}$ (eV) | $E_{\rm max}$ (eV) | Channels |
|---|---|---|---|
| `INFRARED` | — | 1.0 | dust |
| `OPTICAL` | 1.0 | 6.0 | dust |
| `ULTRAVIOLET` | 6.0 | 11.2 | dust |
| `LYMAN_WERNER` | 11.2 | 13.6 | dust, H<sub>2</sub> lines |
| `IONIZING_HI` | 13.6 | 15.4 | dust, H I |
| `IONIZING_H2` | 15.4 | 24.6 | dust, H I, H<sub>2</sub> |
| `IONIZING_HeI` | 24.6 | 54.4 | dust, H I, H<sub>2</sub>, He I |
| `IONIZING_HeII` | 54.4 | — | dust, H I, H<sub>2</sub>, He I, He II |

`ALL_BANDS_ACTIVE`, `NO_IR_ACTIVE`, `NO_IONIZING_ACTIVE` and `ONLY_IONIZING_ACTIVE` are the
ready-made masks set in `init_rays()`; dropping the infrared band is the usual choice, since young
populations emit little of it directly and the significant infrared comes from dust reprocessing,
which this scheme does not follow.

### Traversal

A point lies in the cell of generator $s_i$ if no other generator is closer, so the face shared by
cells $i$ and $j$ lies on the bisector plane of $s_i$ and $s_j$. With $d_{ij} = s_j - s_i$ and a ray
$x(t) = x_0 + t\hat{n}$ currently at $x$ in cell $i$, the bisector of neighbour $j$ is reached after

$$
\Delta t_j = \frac{\tfrac{1}{2}|d_{ij}|^2 - \tilde{x}\cdot d_{ij}}{\hat{n}\cdot d_{ij}},
\qquad \hat{n}\cdot d_{ij} > 0,
$$

evaluated in the generator-relative frame $\tilde{x} = x - s_i$ to limit round-off, and restricted to
forward-facing faces. `raytrace_voronoi()` takes the minimum over the face neighbours: that neighbour
is the next cell, and $\Delta\ell = \min_j \Delta t_j$ is the path length through the current cell
that sets attenuation and deposition. Coincident bisectors at edges and vertices are broken with
`RAY_TOL` $=10^{-10}$ in units of the host radius, and `RAY_MAX_CELL_STEPS` caps the crossings a
single ray may make in one call, which only trips on degenerate geometry.

### Adaptive ray splitting

Each source emits `NRays` $= 12$ rays along the HEALPix directions at `NSIDE_MIN` $= 1$ (Górski et
al. 2005), each with 1/12 of its budget in every band. A fixed angular resolution cannot sample cells
far from the source, so a ray entering a cell splits when

$$
\frac{\pi r_{\rm cell}^2}{t^2} < f\, \frac{4\pi}{12 N_{\rm side}^2},
$$

that is when the cell subtends less than $f = $ `RaySplitFactor` times the solid angle of one HEALPix
pixel at the current level. `split_ray()` replaces it with its four children at $2N_{\rm side}$, each
inheriting the origin and distance and a quarter of the energy and photons, up to `NSIDE_MAX`
$= 128$.

Children leave the split point along slightly different directions, so their endpoints need not lie
in the cell where the parent split. Such rays are relocated first (`locate_head`): the ray moves to
whichever mesh neighbour has the closest generator, repeating until no neighbour is closer than the
current one.

Splitting preserves angular resolution but leaves ray directions pinned to HEALPix pixel centres.
Reusing the same directions every step would accumulate the errors of that discrete sampling along
the same paths and imprint the HEALPix pattern and the mesh on the radiation field, so the HEALPix
sphere is rotated every step, independently per source, with a random rotation matrix generated as in
Shoemake (1992).

### Opacities

`update_opac()` fills the per-cell opacities once per RT step. Absorption in band $w$ is split into
channels $c$ — dust, LW lines, and photoionisation of H I, H<sub>2</sub>, He I, He II — each described
by a band-averaged opacity weighted by a $4\times10^4$ K blackbody, separately in energy and in photon
number. A cell of path length $\Delta\ell$ then has

$$
\Delta\tau_w = \sum_c \Delta\tau^c_w, \qquad
\Delta\tau^c_w = \kappa^c_w \rho_c \Delta\ell = \sigma^c_w n_c \Delta\ell .
$$

Dust uses the mass-opacity form, photoionisation the cross-section form; LW lines fit neither and get
an effective optical depth.

**Dust** — opacities from the Draine (2003) renormalisation of the Weingartner & Draine (2001) Milky
Way $R_V = 3.1$ grain model, combined into the transport opacity

$$
\kappa_{\rm tr} = \kappa_{\rm abs} + (1 - \langle g \rangle)\kappa_{\rm sca}
= \kappa_{\rm ext}\left(1 - \varpi \langle g \rangle\right),
$$

with albedo $\varpi$ and mean scattering cosine $\langle g \rangle$, so that both true absorption and
scattering out of the beam remove photons. Backward scattering ($\langle g \rangle < 0$) is handled by
using $\max(\langle g \rangle, 0)$ in the optical depth and rescaling the momentum delivered per unit
attenuated energy by the ratio of the two opacities; for this grain model the correction is negligible
in every band. Scattering delivers momentum but does not heat grains, so the true-absorption fraction
$f_{{\rm abs},w} = (1-\varpi)/(1-\varpi\langle g \rangle)$ is tabulated with the same weights and
multiplies the dust-attenuated energy before it heats the gas. Tabulated opacities carry the grain
model's own dust-to-gas ratio, $\mathcal{D}_{\rm ref} = 6.05\times10^{-3}$, and are rescaled to the
local dust abundance with [`dust_to_gas_ratio()`](#chemistry-and-cooling).

**Lyman–Werner lines** — H<sub>2</sub> dissociation runs through the two-step Solomon process: an LW
photon is absorbed in one of a discrete set of lines, exciting the molecule; the decay then either
lands in the vibrational continuum and dissociates, with probability `F_DISS` $= 0.15$, or lands in a
bound vibrationally excited level and cascades down radiatively, or collisionally in dense gas. The
cross section is calibrated through the dissociation rate, the quantity that actually sets the
H<sub>2</sub> abundance: `SIGMA_DISS` $= 2.47\times10^{-18}$ cm<sup>2</sup> is the ratio of the
dissociation rate (Röllig et al. 2007) to the Draine field (Draine & Bertoldi 1996), and the total
absorption cross section is $\sigma_{\rm pump} = \sigma_{\rm diss}/f_{\rm diss}$.

Photons near line frequencies are removed as the column grows, so deeper layers see a reduced
dissociating flux and the molecules self-shield. The shielding factor is

$$
f_{\rm sh}(N) = \frac{0.965}{(1+x/b_5)^{\alpha}} + \frac{0.035}{\sqrt{1+x}}
\exp\left(-8.5\times10^{-4}\sqrt{1+x}\right), \qquad x = \frac{N}{5\times10^{14}\ {\rm cm^{-2}}},
$$

with the density- and temperature-dependent exponent $\alpha(n,T)$ of Wolcott-Green & Haiman (2019),
clamped to its fit range (`H2_SHIELD_TMIN`…`H2_SHIELD_NMAX`), and the thermal Doppler parameter
$b_5 = (2kT/m_{\rm H_2})^{1/2}/{\rm km\,s^{-1}}$; both are cached per cell as `H2ShieldAlpha` and
`H2ShieldB5`. $\alpha = 2$ with fixed $b_5$ recovers Draine & Bertoldi (1996). To reproduce the
correct cell-averaged rate, `h2shield_dtau()` assigns the line channel the effective optical depth

$$
\Delta\tau^{\rm H_2}_w = -\ln\left(1 - \frac{\Delta A}{1-A}\right), \qquad
A(N) = \sigma_{\rm pump}\int_0^{N} f_{\rm sh}(N')\,{\rm d}N',
$$

with $\Delta A$ the increment over the column crossed; this is why the ray carries both `N_H2` and
`A_H2`. Once H<sub>2</sub> has absorbed the whole band the depth saturates at `RAD_TAU_SAT` $= 50$.

**Photoionisation** — cross sections from Verner et al. (1996) for H I, He I and He II and from Yan
et al. (1998, 2001) for H<sub>2</sub>, band-averaged independently with energy and photon-number
weights to give $\Delta\tau^s_w = \sigma^s_w n_s \Delta\ell$. They vanish below threshold, so each
band couples only to species it can ionise. Photoionisation is pure absorption; radiation from
recombinations is not followed.

### Attenuation

Three simplifications reduce the transfer equation to pure attenuation along a ray:

| Simplification | Justification |
|---|---|
| Infinite speed of light | the light-crossing time of the domain is short compared with the dynamical, chemical and stellar evolutionary timescales, so radiation is propagated instantaneously each step |
| No gas emission | stars are the only sources; ionising photons from recombinations to the ground state are assumed absorbed locally, and case-B coefficients apply |
| No scattering | non-forward scattered photons leave the beam and are not followed |

With the extinction coefficient constant inside a cell, everything proportional to the intensity
attenuates by the same factor, so it is applied directly to the energy and photons the ray carries.
For $X_w \in \{E_w, N_w\}$,

$$
\Delta X_w = X_w\left[1 - \exp(-\Delta\tau_w)\right], \qquad
\Delta X^c_w = \Delta X_w \frac{\Delta\tau^c_w}{\Delta\tau_w},
$$

after which $X_w \rightarrow X_w - \Delta X_w$. In the LW band this is what splits the absorption
between the line channel, which dissociates, and dust. Below `RAD_TAU_THIN` $= 10^{-3}$ the absorbed
fraction is evaluated from its third-order expansion to avoid cancellation error.

A band is deactivated on entering a cell once its remaining energy — and its photon number, where
tracked — falls below `RAD_TRUNC_FRAC` $= 0.01$ of its initial value; the residual is discarded, and
the ray ends when no band is left. `RAD_TOTAL_TRUNCATION` tests against the initial total over all
bands instead of band by band. Rays also end at `RayMaxDistance`, which stops them propagating
through empty parts of the box.

### Deposition

A cell may be crossed by many rays in its step, so absorbed energy and photons are accumulated per
cell and converted to rates once, in `rt_rates_consume()`. The four channels compile independently.

**`RADIATION_PRESSURE`** — absorbed energy imparts momentum along the ray direction,

$$
\Delta \mathbf{p}_w = \frac{\Delta E_w}{c}\left(1 + f_{{\rm IR},w}\Delta\tau_{\rm IR}\right)\hat{n},
$$

where the bracket is the extra momentum from infrared radiation reprocessed by dust, which can be
reabsorbed repeatedly in optically thick gas. $\Delta\tau_{\rm IR} = \kappa_{\rm IR}\rho\Delta\ell$
with $\kappa_{\rm IR} = 1\ {\rm cm^2\,g^{-1}}$, and $f_{{\rm IR},w}$ is the fraction of absorbed
energy re-emitted in the infrared, so the boost applies to the dust channel only — energy absorbed in
LW lines or by photoionisation does not contribute. It is enabled by `IR_MOMENTUM_BOOST` and scaled
by `IRDtauMomentumBoostCoeff`, which absorbs the uncertainty in the reprocessing.

Because each kick changes the cell's kinetic energy, the kinetic/internal split is made explicitly.
Kicks are applied sequentially and each changes the kinetic energy by

$$
\Delta K = \frac{|\Delta \mathbf{p}|^2 + 2\,\mathbf{p}\cdot\Delta\mathbf{p}}{2m},
$$

with $\mathbf{p}$ and $m$ including all feedback already assigned to the cell this step. The work
done on the gas is removed from the energy available to the thermochemistry and handed to the hydro
solver explicitly, so the total energy taken from the ray is split exactly.

**`PHOTOELECTRIC_HEATING`** — dust absorption in the non-ionising UV and LW bands heats the gas at a
constant efficiency $\epsilon_{\rm pe} = 0.05$,

$$
\Gamma_{\rm pe} = \frac{\epsilon_{\rm pe}}{V\Delta t}
\sum_{w\in\{{\rm UV, LW}\}} f_{{\rm abs},w}\,\Delta E^d_w,
$$

with $f_{{\rm abs},w}$ excluding light scattered out of the beam. More detailed efficiencies depend
on grain properties the code does not track.

**`DISSOCIATION`** — every absorbed LW photon leaves the beam, and the two decay paths are then
treated separately: the fraction $f_{\rm diss}$ goes to the chemical network as H<sub>2</sub>
photodissociation with its heating, while the remaining $1 - f_{\rm diss}$ can heat dense gas by
collisional de-excitation. A dissociation releases $\sim 0.4$ eV to the H atoms, and the cascade
contributes $\sim 2\,{\rm eV}\times n/(n + n_{\rm crit})$. The photons absorbed in the line channel
set both rates:

$$
k_{\rm diss} = f_{\rm diss}\frac{\Delta N_{\rm LW,H_2}}{n_{\rm H_2} V \Delta t}, \qquad
\Gamma_{\rm diss} = n_{\rm H_2} k_{\rm diss}
\left[0.4\ {\rm eV} + 2\ {\rm eV}\,\frac{1-f_{\rm diss}}{f_{\rm diss}}\frac{n}{n+n_{\rm crit}}\right],
$$

with $n_{\rm crit}$ the density above which collisional de-excitation of the vibrationally excited
levels beats radiative decay, taken from the Omukai (2000) fit GRACKLE already uses for
H<sub>2</sub> formation heating. `F_DISS` must match the value in the GRACKLE fork.

**`PHOTOIONIZATION`** — absorbed energy and photons are summed over all ionising bands per species,
so He I- and He II-ionising photons also ionise H I. The rates are

$$
k_{{\rm ion},s} = \frac{\Delta N_s}{n_s V \Delta t}, \qquad
\Gamma_s = \frac{\Delta E_s - \Delta N_s E_{{\rm th},s}}{n_s V \Delta t},
$$

the photoheating rate being the excess of absorbed energy over the ionisation potential. Both are
handed to GRACKLE when the cell's thermochemical state is updated.

### Parallelisation

A packet is traced locally until it terminates, splits, or crosses a face whose neighbouring
generator belongs to another rank, at which point it is handed over and the remote rank resumes the
traversal. A ray may cross many domain boundaries, so the communication pattern is irregular and not
known in advance. Two back ends sit behind one interface and share the ray tracer and the topology;
`ray_neighbours_init()` builds that topology by looping over the mesh neighbours of local cells and
flagging the ranks that own them, replacing all-to-all exchanges with targeted messages — in a
1000-rank run a given rank typically talks to $\sim 100$ others (Hoefler et al. 2010).

| Back end | Flag | Behaviour |
|---|---|---|
| Synchronous | `RT_COMM_SYNC` (`star_radiation_comms.c`) | rounds: trace the local stack to exhaustion, buffer outgoing packets with their destinations, exchange with non-blocking calls, reduce the global ray count with `MPI_Iallreduce`, repeat until none remain. Simple and deterministic, but one global synchronisation per round, and each round costs as much as the slowest rank. |
| Asynchronous | default (`star_radiation_async.c`) | no rounds, no barrier, no per-round collective. |

The asynchronous back end is used for production runs. Exports accumulate in one buffer per
neighbour of up to `RAY_MSG_MAX` $= 256$ packets, posted with `MPI_Isend` when the buffer fills, when
local work runs out, or after `RAY_FLUSH_INTERVAL` progress calls. A pool of `MPI_ANY_SOURCE`
receives, each sized for a full message, is kept posted so that bursts land directly in user memory;
completed receives are copied onto the work stack and re-posted. Progress is made between chunks of
`RAY_PROGRESS_CHUNK` $= 64$ rays and, inside long traversals, every `RAY_STEPS_PROGRESS_MASK` cell
crossings, so one expensive ray cannot starve the network. Termination uses the counting method of
Mattern (1987): an idle rank contributes its cumulative send and receive counts plus an activity flag
to a non-blocking `MPI_Iallreduce`, and because counters are sampled at different times on different
ranks, the walk ends only after two consecutive snapshots agree with no activity. The decision rests
on reduced quantities alone, so every rank leaves on the same snapshot.

Both back ends give identical results on the R-type Strömgren test.

### Diagnostics

`RT_STATISTICS` reports a rank-reduced account of where the emitted luminosity went. Per band,
emitted energy leaves a ray through exactly one of

| Outcome | Meaning |
|---|---|
| `absorbed` | deposited into a cell |
| `dropped` | residual discarded when a band fell below the truncation threshold |
| `abandoned` | still live when the ray ended, split by cause: `RAY_END_TRUNCATE`, `RAY_END_ESCAPE`, `RAY_END_RELOCATE`, `RAY_END_STEPCAP`, `RAY_END_TMAX` |

so emitted $-$ absorbed $-$ dropped $-$ abandoned is a closure check that should return at round-off,
and dropped plus abandoned measures the error the truncation scheme introduces. The report also
carries ray counts, split counts and crossing counts, and the path length and cells crossed at each
band drop. `RT_COMM_STATISTICS` adds communication timings.

---

## Star formation

All prescriptions spawn star particles stochastically as in public AREPO: over a step, a cell of mass
$M_{\rm cell}$ spawns a particle of mass $m_\star$ with probability

$$
p = \frac{M_{\rm cell}}{m_\star}\left[1 - \exp\left(-\frac{\dot{M}_\star \Delta t}{M_{\rm cell}}\right)\right].
$$

Setting $m_\star$ to the refinement target mass gives star particles a well defined mass. The stellar
content of a new particle is drawn from the IMF immediately, as
[above](#star-particle-representations).

| Flag | Criterion | Rate |
|---|---|---|
| `AGORA_SF` | $n > $ `NumberDensThreshold` and $T < $ `TemperatureThreshold`, with $\mu$ from the chemical network | $\dot{M}_\star = \epsilon_\star M_{\rm cell}/t_{\rm ff}$, $t_{\rm ff} = \sqrt{3\pi/32G\rho}$, $\epsilon_\star = $ `StarFormationEfficiency` |
| `AGORA_SF_VIRIAL` | local virial parameter (Hopkins, Narayanan & Murray 2013) in place of the thresholds | as above |
| `JEANS_SF` | Jeans length, or Jeans mass with `JEANS_MASS_BASED` | as above |
| `INDIVIDUAL_STAR_BY_STAR_FORMATION` | density and temperature thresholds, with a mass drain | forms individual resolved stars; needs `STAR_PARTICLES=2` |
| `EEOS_SF` | public AREPO effective equation of state | retained for reference |

`ENFORCE_JEANS_STABILITY_OF_CELLS` adds a non-thermal pressure floor, which stops gas whose Jeans
length falls below the local resolution from fragmenting artificially:

$$
P \ge P_{\rm floor} = \frac{G\rho^2\lambda^2}{\pi\gamma_{\rm ad}} .
$$

Each cell takes the larger of its thermal pressure and $P_{\rm floor}$. $\lambda$ is twice the
gravitational softening of the cell, and since gas softening is adaptive it scales as
$f_{\rm soft}r_{\rm cell}$, so the floor resolves the Jeans length with a fixed number of cell radii,
subject to the minimum and maximum gas softening. `Njeans` sets the number of cells per Jeans length;
a negative value disables the floor.

---

## Timesteps

### Gas cells

Cells sit on the standard AREPO power-of-two hierarchy, constrained by the local Courant condition
and by the non-local tree-based criterion of Springel (2010), which bounds an active cell by the
earliest arrival time of signals from elsewhere and so stops a cell taking a long step while a shock
approaches. Three further limiters sharpen the feedback coupling.

**`TIMESTEP_LIMITER` — mesh neighbours.** Large time-bin contrasts between neighbouring cells produce
significant energy errors during sudden energy injections (Saitoh & Makino 2009; Durier & Dalla
Vecchia 2012). Every active cell loops over its mesh neighbours and is restricted to within
`TimestepLimiterMaxNgbBinDiff` bins of the shortest. This shortens the step of cells that are already
active; it does not wake inactive neighbours mid-step, which would be problematic in AREPO given a
time integration scheme that needs two flux calculations per step (Pakmor et al. 2016).

**`SUPERNOVAE` + `TREE_BASED_TIMESTEPS` — imminent SNe.** Cells around a progenitor are brought onto
short steps before it explodes. Each progenitor records $t_{\rm SN} = \tau - a$ and gives its host an
effective signal speed

$$
c_{\rm SN} = f_{\rm ramp}\sqrt{\frac{\gamma_{\rm ad}(\gamma_{\rm ad}-1)E_{\rm SN}}{m_h}},
\qquad f_{\rm ramp} = \max\left[0,\ 1 - \frac{t_{\rm SN}}{t_{\rm lead}}\right],
$$

the square root being the sound speed the host would reach if the SN energy were deposited into it
thermally, ramped linearly from zero at $t_{\rm SN} = $ `SN_LeadTime` to full value at the explosion.
Where several stars share a host the maximum is kept, and progenitors whose fate is FSN or DBH
contribute nothing. Feeding this into the tree-based criterion progressively shortens the steps of
all cells in the neighbourhood.

**`RT_TIMESTEP` — fronts.** A dissociation or ionisation front can cross a cell in far less than a
hydrodynamic step. GRACKLE subcycles internally, but the photodissociation and photoionisation rates
are held fixed for the whole call, so the subcycling cannot track a front sweeping through. The step
is therefore limited by the fractional change in each radiation-destroyed species, taking the most
restrictive:

$$
\Delta t_{\rm rad} = \frac{\epsilon_{\rm ion}}{\max_s \left(k_{{\rm dest},s}\, x_s\right)},
\qquad \epsilon_{\rm ion} = \texttt{RTIonizationTimestepFraction}.
$$

For H I, He I and He II the destruction rate is photoionisation alone; H<sub>2</sub> is destroyed by
dissociation and ionisation together. Each rate is renormalised by the fractional abundance
$x_s = m_s/m_X$ of the species within its parent element, because $k_{{\rm dest},s}$ is normalised by
the density of species $s$ alone — without this, gas already depleted in a species would be driven to
a vanishing step over an absolute abundance change that is negligible. `RTMinTimestep` floors the
constraint; without a floor, cells beside a bright source are driven to prohibitively short steps and
the run stalls.

### Long radiation timestep

Ray tracing dominates the cost of the feedback model: every pass builds a full mesh, and the cost
scales linearly with the number of rays. `RT_LONG_TIMESTEP` updates the radiation field only once per
`RTLongTimestep`, holding the radiation pressure and the heating, dissociation and ionisation rates
fixed in between, and flushing each star's `RadiatedBuffer[]` into the sources at the next pass so no
photons are lost.

The approximation suits coarser runs that do not resolve the formation and early expansion of H II
regions. There the initial Strömgren sphere can fit inside its host cell and the recombination time
can be much shorter than the hydrodynamic step, so the fast R-type phase completes within one cell
and one step; the subsequent D-type expansion proceeds at roughly the ionised sound speed,
$c_i \approx 10$ km s<sup>-1</sup>, and the ionisation balance then only tracks the slower evolution
of the gas and the sources. Whether that holds is problem-dependent, so convergence in
`RTLongTimestep` has to be demonstrated case by case.

To guarantee that every cell samples the field at least once per long step, each pass caps the
hydrodynamic step of every active cell receiving radiation at
$\Delta t_{\rm rad} \le \Delta t_{\rm RT}$. The cap is self-sustaining: the cell's bin then lies at or
below the bin matching $\Delta t_{\rm RT}$, so it is active at every later pass.

### Stars

A star's step sets how finely its track is sampled. On each active step the particle ages, the tables
are interpolated, and the mass loss, radiated energy and any SN budget are computed for injection:

$$
\Delta t_\star = \min\left[\Delta t_g,\ \Delta t_h,\ \Delta t_{\rm max}\right].
$$

$\Delta t_g$ is the usual acceleration criterion for a collisionless particle. $\Delta t_h$ is the
host cell's step, which couples stellar evolution to the local hydrodynamics and propagates the cell
limiters to the star — in particular, the SN limiter shortens the host's step and with it the
progenitor's, so the final stages of its evolution are sampled finely. $\Delta t_{\rm max} = $
`StarTimestep` is a constant ceiling, which keeps the tabulated budgets integrated over intervals
short compared with the evolutionary timescales they encode. With `RT_LONG_TIMESTEP` the ceiling is
additionally held at or below `RTLongTimestep`, so every star is active on ray-tracing steps.

`STAR_OLD_AGE` retires feedback from stars older than `StarOldAge` (Myr); the value chooses what is
retired: `0` the whole star, `1` wind, `2` SNe, `3` wind and SNe, `4` radiation.

---

## Domain decomposition

Work is distributed with the standard AREPO scheme: a top-level tree whose leaves are split until
none carries more than a small fixed fraction of the total work, combined into contiguous segments
and assigned to ranks. The public code weights the particle (memory) load, gravity and hydrodynamics
equally, each normalised by its global total.

Work is divided into channels, each covering a part of the calculation on a distinct particle set and
summed with each particle weighted by $n_i$, the number of times it is active between successive
decompositions. This version adds two channels, stellar feedback on star particles and RT on gas
cells:

$$
W_{\rm grav} = \sum_{i\in{\rm all}} n_i N^{\rm tree}_i, \quad
W_{\rm hydro} = \sum_{i\in{\rm gas}} n_i, \quad
W_{\rm star} = \sum_{i\in{\rm stars}} n_i, \quad
W_{\rm RT} = \sum_{i\in{\rm gas}} N^{\rm cross}_i,
$$

with $N^{\rm tree}_i$ the tree interactions of the particle's last force calculation and
$N^{\rm cross}_i$ the ray–cell crossings recorded in `SphP[i].RTCost`. A leaf or segment then carries

$$
W = w_0 \frac{N}{N_{\rm tot}} + \sum_c w_c \frac{W_c}{W_{\rm tot}^c},
$$

with the shares summing to unity. The particle load keeps a fixed share $w_0 = 1/(N_{\rm ch}+1)$ for
$N_{\rm ch}$ active channels. With `DOMAIN_MEASURED_WEIGHTS` the rest is divided by measured cost:
each rank accumulates the wall-clock time spent per channel between decompositions, and
$w_c = (1-w_0)\,T_c/\sum_{c'}T_{c'}$. New shares are averaged with the previous ones at each
decomposition, and reset whenever the set of active channels changes, so the decomposition follows
real shifts in the balance of work without chasing single-interval noise.

`RT_LONG_TIMESTEP` needs one more change. Rays are traced only once per `RTLongTimestep`, and a
partition balanced for ray tracing is wanted only at those synchronisation points, so a decomposition
is forced immediately before every pass in addition to the standard trigger, and the radiation
channel enters the budget only at those decompositions — with its cell costs and timings accumulated
over the previous pass rather than since the last decomposition.

---

## Validation

The RT–chemistry–hydrodynamics coupling is checked against standard hydrogen-only ionisation-front
benchmarks (Iliev et al. 2006, 2009; Wise & Abel 2011; Rosdahl et al. 2013; Baczynski et al. 2015;
Jaura et al. 2018):

| Test | Exercises |
|---|---|
| R-type front in a uniform medium | Strömgren radius and approach to it; resolution and timestep convergence; agreement of the two MPI back ends |
| Front expanding into an $r^{-2}$ envelope | front propagation in a stratified medium |
| D-type front and swept-up shell | coupling of ionisation to the hydrodynamics |
| Dense clump illuminated by two sources | shadowing and photo-evaporation, i.e. sharp shadows under multiple sources |

All channels together are exercised by a star-by-star GMC run. The inherited hydrodynamics and
gravity are covered by the public AREPO example suite driven by `test.sh`.

---

## Prescriptions and sources

| Prescription | Source |
|---|---|
| Moving-mesh hydrodynamics, tree gravity | Springel (2010); Weinberger et al. (2020); Vogelsberger et al. (2012); Barnes & Hut (1986); Springel et al. (2021) |
| Non-equilibrium chemistry and cooling | Smith et al. (2017) |
| Stellar evolutionary tracks | Nguyen et al. (2022); Costa et al. (2025) |
| Model atmospheres | Lanz & Hubeny (2003, 2007); Castelli & Kurucz (2003) |
| IMFs | Kroupa (2001); Chabrier (2003); Salpeter (1955); Maschberger (2013) |
| IMF sampling | Haas & Anders (2010); da Silva et al. (2012); Applebaum et al. (2020) |
| Solid-angle feedback coupling | Hopkins et al. (2018a); Smith et al. (2018) |
| ST shell radius and mass | Kim & Ostriker (2015) |
| Terminal momentum, host mass sweeping | Kimm & Cen (2014); Kimm et al. (2015) |
| Ray tracing and adaptive splitting | Abel & Wandelt (2002); Wise & Abel (2011); Camps et al. (2013); Górski et al. (2005) |
| Chemistry-coupled RT, HEALPix rotation | Baczynski et al. (2015); Shoemake (1992) |
| Dust opacities | Draine (2003); Weingartner & Draine (2001) |
| Dust-to-gas ratio | Rémy-Ruyer et al. (2014) |
| H<sub>2</sub> self-shielding | Draine & Bertoldi (1996); Wolcott-Green & Haiman (2019) |
| H<sub>2</sub> dissociation rate and heating | Röllig et al. (2007); Black & Dalgarno (1977); Hollenbach & McKee (1979); Burton et al. (1990); Omukai (2000) |
| Photoionisation cross sections | Verner et al. (1996); Yan et al. (1998, 2001) |
| IR momentum boost | Hopkins et al. (2011); Krumholz & Thompson (2012); Agertz et al. (2013) |
| Timestep limiters | Saitoh & Makino (2009); Durier & Dalla Vecchia (2012); Gutcke et al. (2021) |
| Neighbourhood collectives, termination detection | Hoefler et al. (2010); Mattern (1987) |
| Jeans pressure floor | Truelove et al. (1997); Whitworth (1998) |
| Star formation thresholds | Kim et al. (2014, 2016); Hopkins, Narayanan & Murray (2013) |
| RT benchmarks | Iliev et al. (2006, 2009); Rosdahl et al. (2013); Jaura et al. (2018) |