# CSDA transport of protons and light ions in OpenMC: design (phase 1)

Status: draft for review. No code has been written yet.

Reference: K. Zieb, H.G. Hughes, M.R. James, X.G. Xu, "Review of heavy charged
particle transport in MCNP6.2", *Nucl. Instrum. Methods A* 886 (2018) 77–87,
doi:10.1016/j.nima.2018.01.002 (open copy: LA-UR-17-23488).

## 1. Scope

**In scope for phase 1**

* Particles: proton, deuteron, triton, helion (He-3), alpha.
* Physics: pure CSDA.
  * Deterministic, continuous electronic energy loss.
  * Straight-line flight.
  * No straggling, no angular deflection, no nuclear interactions, no
    delta rays.
  * Energy loss is deposited locally along the track.
  * When the particle falls below its cutoff, the remaining energy is
    deposited at that point.
* Stopping powers are computed in C++ at initialization, for any material.
  No new nuclear-data files are needed.
* Both history-based and event-based transport, with MPI and OpenMP.

**Deferred to later phases** (§9)

* Energy straggling (Vavilov / Rotondi–Montagna).
* Multiple Coulomb scattering (Rossi Gaussian, then FNAL-type).
* Delta-ray production.
* Proton nonelastic nuclear interactions.
* CSDA for e±.
* Banking charged products from neutron reactions.

**How phase 1 maps to the paper**

* §3 (continuous energy loss and the EFAC energy grid with substep logic) is
  implemented.
* §4 (straggling) and §5 (angular scattering) are deferred.
* The low-energy model is deliberately different from MCNP's SPAR/Lindhard
  model (§3.2).

## 2. Current state of the code (what this design builds on)

| Area | Location | Current behaviour |
|---|---|---|
| Particle identity | `include/openmc/particle_type.h:35-166` | PDG-based `ParticleType`. `transport_index()` returns 0–3 for n, γ, e⁻, e⁺ and `C_NONE` for everything else. |
| Per-type arrays | `settings.h:129-131`, `nuclide.h:172-173` | `energy_cutoff`, `time_cutoff`, `data::energy_min/max` are `array<double,4>`. |
| Source check | `src/source.cpp:51-59, 324-330` | Rejects non-transportable types, so a proton source is a fatal error today. |
| Secondaries | `src/particle.cpp:86-94` | `create_secondary` silently drops non-transportable types. Neutron reactions only ever bank n and γ, so enabling protons does **not** change neutron problems. |
| Transport loop | `src/simulation.cpp:948-965`, `src/event.cpp:111-169` | `calculate_xs → advance → (cross_surface \| collide)`. |
| e± "transport" | `src/particle.cpp:283-285`, `src/physics.cpp:499-530` | Collision distance = 0. The particle dies at birth (TTB/LED). |
| Stopping power | `src/material.cpp:526-621` | e± Bethe on `ttb_e_grid`, used only to build TTB tables. Needs photon data (`I_` and shell oscillators from the photon HDF5 files). |
| Particle mass/speed | `src/particle.cpp:47-84` | Already general: `type().mass()*AMU_EV` for ions. |
| Heating tally | `src/tallies/tally_scoring.cpp:346-378`, `src/tallies/tally.cpp:634-652` | Non-neutron heating is an energy balance at collisions. With photon transport the estimator is forced to COLLISION. |

## 3. Physics model

### 3.1 Electronic stopping power, high energy (Bethe)

Use the Bethe formula for E/A ≥ T_hi (proposed T_hi = 2 MeV/u). This is
paper Eqs. (1)–(2) in the standard ICRU 49 / PDG form:

```
S/ρ = K z² (Z/A) β⁻² [ ½ ln(2 mₑc² β²γ² T_max / I²) − β² − δ/2 − C/Z + L_Bloch ]
K = 4π N_A rₑ² mₑc² = 0.307075 MeV cm²/mol
T_max = 2 mₑc² β²γ² / (1 + 2γ mₑ/M + (mₑ/M)²)
```

**Compound (Bragg additivity, mass fractions wᵢ)**

* Z/A = Σ wᵢ Zᵢ/Aᵢ
* ln I = Σ wᵢ (Zᵢ/Aᵢ) ln Iᵢ / (Z/A)
* The C/Z term is mixed the same way.

**Correction terms**

* **I values.** An embedded table of elemental I values (ICRU 37/49), with
  the ICRU 37 condensed-phase values for H, C, N, O in compounds. A new
  optional per-material override is added (`Material.mean_excitation_energy`).
  For example, water needs I = 75 eV to match PSTAR.
* **Density effect δ.** Sternheimer–Peierls (1971) general parametrization,
  as in the paper. It needs only I, the plasma energy
  ħω_p = 28.816·√(ρ Z/A) eV, and the phase (condensed or gas). It is small
  below about 1 GeV for protons, but cheap to include.
* **Shell correction C.** Barkas–Berger empirical formula in η = βγ (as used
  in ICRU 49 and Geant4), valid for η ≥ 0.13. This replaces MCNP's
  per-shell Walske/Bichsel tables (paper Table 2). It is good to about 1% in
  the Bethe region, and the low-energy model takes over below that.
* **Bloch term.** L_Bloch = −y² Σₙ 1/(n(n²+y²)), with y = zα/β. This matters
  for z = 2.
* **Barkas (z³) term.** Deferred to phase 1b.

### 3.2 Electronic stopping power, low energy

For E/A < T_hi, use the ICRU 49 parametrization:

* Andersen–Ziegler elemental proton coefficients, Z = 1–92.
* Ziegler He coefficients for helion and alpha.
* Bragg additivity for compounds.

These are the same coefficient sets used by NIST PSTAR/ASTAR and by
Geant4's `G4BraggModel` and `G4BraggIonModel`. They are embedded as `constexpr`
tables, about 1–2 kB.

**Ion scaling**

* Deuteron and triton use the proton tables at the same velocity:
  E_eq = E·M_p/M (paper Eq. 4).
* Helion uses the alpha tables at the same velocity.

**Continuity at T_hi.** S_low is scaled by
`1 + (S_Bethe(T_hi)/S_low(T_hi) − 1)·T_hi/T` (the Geant4 approach). This
avoids the step that a hard switch would cause. MCNP instead
log-interpolates across 1.31–5.24 MeV.

**Why not SPAR/Lindhard as in the paper.** The paper names the model but
doesn't give it in a reproducible form. The ICRU 49 data are what PSTAR
uses, and PSTAR is the validation target (§8). Nuclear stopping is
neglected in phase 1; it is below 1% of the total above about 100 keV for
protons.

### 3.3 Tables and energy grid

At initialization, for each (material, CSDA species) pair actually needed:

* Build a log grid in kinetic energy from E_min to E_max. Defaults are
  1 keV/u to 1 GeV/u (paper validity: 1 MeV–1 GeV), at 200 points per
  decade.
* Store ln S(E) and the CSDA range R(E) = ∫ dE'/S(E'), with
  R(E_min) = E_min/S(E_min). Integrate with a log-log trapezoid on the fine
  grid.
* `data::energy_min/max[idx]` for each species is set from the grid bounds,
  so the existing source-energy checks work.

The set of needed species is collected from the sources. For phase 1 that
is enough: there are no charged secondaries.

### 3.4 Stepping (paper Fig. 1, adapted)

The paper uses an EFAC energy grid: Eₙ₊₁ = EFAC·Eₙ, with default
EFAC = 0.917 for PHYS:H. A substep must not lose more than a fraction
(1 − EFAC) of its energy. This design uses the range table, so energy loss
along a substep is exact under CSDA rather than S·Δs:

```
s_max(E)  = R(E) − R(EFAC·E)              // EFAC limit
s_stop(E) = R(E) − R(E_cut)               // distance to cutoff
s         = min(d_boundary_remaining, s_max, s_stop, d_time_cutoff)
E'        = R⁻¹(R(E) − s)                 // bisection + log-log interp
ΔE        = E − E'
```

In phase 1, EFAC only controls tally resolution (energy and mesh filters see
the substep-start energy). It becomes a real accuracy parameter once
straggling and MCS are added in phases 2–3.

## 4. Transport-loop integration

**Key decision: substep inside `Particle::event_advance()`.** CSDA species
never produce a "collision" event in phase 1.

The obvious alternative was to set `collision_distance = s` and let substep
ends go through `event_collide()`. It was rejected for three reasons:

1. Collision-estimator scoring divides by Σₜ, which is 0 for CSDA particles.
2. Collision and analog tallies would see fake events.
3. Energy lost on a segment that ends at a surface would never reach a
   collision-estimator heating tally.

**New branch in `event_advance()` for CSDA species**

```
boundary() = distance_to_boundary(*this)
d_left = boundary().distance()
loop:
  if material is void: move d_left, score tracklength tallies, break
  pick s per §3.4 (with d_left)
  set r_last, E_last, u_last, time_last to the current state
  move_distance(s); advance time with average speed over the substep
  ΔE = E − E'     (if E' ≤ E_cut: ΔE = E, i.e. deposit all of it)
  score tracklength tallies (E = substep-start energy) and CSDA deposition (§5)
  E = E'; d_left −= s
  if particle stopped:        wgt = 0, event = ABSORB, break
  if time cutoff reached:     wgt = 0, break
  if d_left ≤ 0 (boundary):   break
collision_distance() = INFINITY   // loop picks event_cross_surface()
```

**Consequences**

* `transport_history_based_single_particle` and `process_advance_particle_events`
  are unchanged. The existing "set `wgt = 0` in advance" pattern (time cutoff,
  `particle.cpp:328`) already makes the loop skip the crossing.
* In phase 3 (MCS), the direction changes per substep. The loop then
  recomputes `distance_to_boundary` after each deflection, inside the same
  cell. The structure carries over unchanged.
* Particle tracks are written once per `event_calculate_xs`. Substep-level
  track points can be added later if needed.

**Other changes**

* `ParticleType`:
  * add `PDG_HELION = 1000020030` and `helion()`;
  * extend `transport_index()` to proton = 4, deuteron = 5, triton = 6,
    helion = 7, alpha = 8;
  * add `constexpr int N_TRANSPORT_TYPES = 9`;
  * add `is_csda()`.
* Replace `array<double,4>` with `array<double,N_TRANSPORT_TYPES>` for
  `energy_cutoff`, `time_cutoff` and `data::energy_min/max`. Audit every
  `[0..3]` literal (`settings.cpp:755-786`, `finalize.cpp`, and the
  `openmc/lib` ctypes bindings if any expose these arrays).
* `IndependentSource` turns on a new `settings::csda_transport` flag when its
  particle is a CSDA species (mirrors `source.cpp:324-327` for photons).
* `Material::finalize()` calls `init_csda()` when
  `settings::csda_transport` is set.
* New `include/openmc/csda.h` and `src/csda.cpp`, holding:
  * the stopping-power models;
  * `CsdaTable { tensor log_E, log_S, R; }`, owned by `Material` per species
    (`vector<CsdaTable> csda_` indexed by `transport_index() − 4`);
  * `range(E)`, `energy_after(E, s)` and `max_step(E)`.

## 5. Energy deposition and tallies

**New function.** `score_csda_deposition(Particle&, double distance, double dE)`
in `tally_scoring.cpp` is called once per substep.

* It loops over active tallies with a `HEATING` score, **regardless of
  estimator**.
* Filters are evaluated with track-length semantics. A mesh filter therefore
  splits the deposit by the fraction of the segment in each element, and
  cell, material and energy filters see the substep state.
* Each heating bin gets `wgt · dE · filter_weight`.
* Per-nuclide heating bins split the deposit by electron density, as in the
  existing code (`tally_scoring.cpp:367-374`).

**Avoiding double counting.** `score_particle_heating` returns 0 for CSDA
species. The collision and analog paths are never reached for them anyway in
phase 1, so this is a safety guard.

**Flux.** Flux, `events` and other track-length scores work unchanged.
`flux = wgt·s` per substep.

**Why this is needed.** A user tallying heating for a mixed γ + p problem
gets a COLLISION estimator (`tally.cpp:634-652`). Without this routine the
proton energy would be lost silently.

**Pulse-height tallies.** Not supported for CSDA species in phase 1; this is
documented.

## 6. Input / API

**`settings.xml` (C++ `read_settings_xml`)**

```xml
<cutoff>
  <energy_proton>1.0e3</energy_proton>   <!-- eV; also deuteron/triton/helion/alpha -->
  <time_proton>...</time_proton>
</cutoff>
<csda>
  <energy_fraction>0.917</energy_fraction>          <!-- EFAC -->
  <energy_bounds>1.0e3 1.0e9</energy_bounds>         <!-- eV per nucleon, table range -->
</csda>
```

**Python**

* `openmc.Settings.cutoff` accepts the new `energy_*` and `time_*` keys.
* `openmc.Settings.csda` is a dict with `energy_fraction` and
  `energy_bounds`. It needs validation and XML round-trip in both
  directions, following the `electron_treatment` pattern
  (`settings.py:691-698, 1711-1714, 2238-2241`).
* `openmc.Material.mean_excitation_energy` (eV) and `openmc.Material.gas`
  (bool) are new. The Sternheimer–Peierls density effect needs to know gas
  vs condensed; MCNP uses a `GAS` keyword. If `gas` is unset, it is inferred
  from ρ < 0.01 g/cm³.
* `IndependentSource(particle='proton')` already parses
  (`openmc/particle_type.py`). Check `ParticleFilter` and
  `openmc/tracks.py:230` for allowed names.

**Docs**

* `docs/source/methods/charged_particles_physics.rst`: new section on HCP
  CSDA.
* `docs/source/io_formats/settings.rst` and `materials.rst`.
* `docs/source/usersguide/settings.rst`.

**Requirement.** Materials are still defined by nuclides, so a
`cross_sections.xml` is still required for atomic weights and Z. Photon data
is **not** required.

## 7. Files touched (estimate)

| File | Change |
|---|---|
| `include/openmc/particle_type.h`, `src/particle_type.cpp`, `openmc/particle_type.py` | helion, new transport indices, `is_csda()` |
| `include/openmc/constants.h` | `N_TRANSPORT_TYPES`, EFAC default |
| `include/openmc/settings.h`, `src/settings.cpp`, `src/finalize.cpp` | cutoff arrays, `<csda>` parsing, reset |
| `include/openmc/nuclide.h`, `src/nuclide.cpp`, `src/simulation.cpp` | energy_min/max arrays, bounds init |
| **new** `include/openmc/csda.h`, `src/csda.cpp`, `CMakeLists.txt` | stopping power models, tables, range inversion |
| `include/openmc/material.h`, `src/material.cpp` | `init_csda()`, I override, gas flag, XML read |
| `src/particle.cpp` | CSDA substep loop in `event_advance` |
| `src/source.cpp` | enable CSDA transport for HCP sources |
| `src/tallies/tally_scoring.cpp`, `include/openmc/tallies/tally_scoring.h` | `score_csda_deposition`, heating guard |
| `openmc/settings.py`, `openmc/material.py` | API + XML |
| docs (see §6) | |
| tests (see §8) | |

## 8. Testing and validation

**C++ unit tests (Catch2, `tests/cpp_unit_tests/test_csda.cpp`)**

* Proton S/ρ vs PSTAR for water (I = 75 eV), Al and Pb at 0.1, 1, 10, 100
  and 1000 MeV. Tolerance is about 2% above 1 MeV and about 5% below.
* Alpha S/ρ vs ASTAR, with the same structure.
* R(E) is monotonic, and `energy_after(E, R(E)−R(E₂)) == E₂`.
* `max_step` honours EFAC.

**Python unit tests**

* Settings and material XML round-trip.
* Validation errors for bad EFAC (must be in (0, 1)).

**Regression test (`tests/regression_tests/csda_proton/`)**

* Model: 100 MeV proton pencil beam into a water slab.
* Tallies:
  * mesh heating (depth–dose, Bragg peak);
  * cell heating;
  * total deposited energy, which must equal source energy minus leakage;
* Harness: `PyAPITestHarness`.
* Also run with `--event`.

**Energy conservation check.** Σ heating + escaping energy (surface current
× E) = beam energy, to machine precision. With no straggling, every proton
stops at exactly the CSDA range.

**External validation** (not in CI; scripts under `tools/` or in your PHITS
test directory)

* CSDA ranges vs NIST PSTAR. Water reference values:
  * 100 MeV: 7.718 g/cm²
  * 150 MeV: 15.77 g/cm²
  * 200 MeV: 25.96 g/cm²
* The same comparison for Al, Pb and alpha in water.
* Depth–dose vs PHITS with straggling, MCS and nuclear reactions switched
  off (`nedisget=0`, `nspred=0`, `nucdata`/`e-mode` off). This compares the
  pure CSDA results directly.
* Sensitivity of depth–dose to EFAC (0.8, 0.917, 0.97) and to the table
  density.

## 9. Later phases

1. **Phase 1b:** Barkas z³ correction; chemical-binding corrections for
   common compounds.
2. **Phase 2, energy straggling.**
   * Sample ΔE about the CSDA mean per substep (paper §4).
   * Start with Bohr Gaussian (κ > 10) plus Landau (κ < 0.01), then the full
     Rotondi–Montagna piecewise Vavilov (Edgeworth / Moyal / Landau
     branches, paper Eqs. 15–27).
   * κ = ξ/T_max, with ξ = (K/2)(Z/A) z² ρ s / β².
   * The range-based stopping test becomes "E' ≤ E_cut".
3. **Phase 3, multiple Coulomb scattering.**
   * Rossi–Greisen/Highland Gaussian first (paper §5, the MCNPX default).
   * Then a Molière/FNAL-type model with single-scatter tails and the
     Striganov boundary angle (paper Eqs. 28–39).
   * Requires lateral displacement and a per-substep boundary recompute
     inside the same loop.
4. **Phase 4: δ-rays and secondary banking.** Delta rays above a threshold,
   banked as electrons. Optionally bank the charged products of neutron
   reactions (n,p), (n,α) instead of depositing them as KERMA.
5. **Phase 5: proton nuclear interactions** (needs incident-proton HDF5 data
   from TENDL or ENDF/B-VIII p-sublibrary) and e± CSDA, reusing
   `Material::collision_stopping_power`.

## 10. Decisions (resolved 2026-10-14)

1. Default proton/ion energy cutoff: **1 keV**.
2. Settings live in a dedicated **`<csda>` block** (`openmc.Settings.csda`),
   with an extra `points_per_decade` option for the table density. The
   presence of `<csda>` also turns CSDA transport on, for file and custom
   sources.
3. Proton-only problems **still require `cross_sections.xml`** for nuclide
   AWR and Z.

## 11. Implementation notes

* **Known limitation: low-energy stopping in compounds.** The ICRU 49
  elemental coefficients with Bragg additivity are about 9% below PSTAR for
  liquid water at 100 keV. PSTAR uses water-specific fits there. The effect
  on the water CSDA range is about +3.5% at 1 MeV and below 0.5% from 5 MeV
  up.
* **Shell correction below η = 0.13.** The Barkas–Berger formula is not valid
  below η = 0.13. There it is extended by scaling C(0.13) with (η/0.13)².
  The continuity factor at 2 MeV/u absorbs the residual mismatch.
* **Tables are mass-based (g/cm²).** Cell density multipliers and
  `set_density` changes are therefore applied at run time.
* **Substeps.** As in the MCNP6 flow chart (paper Fig. 1), each EFAC energy
  step is split into `substeps` substeps (default 10). Energy lost on a
  substep is deposited uniformly along it. With EFAC alone, a 100 MeV proton
  in water takes ~1 cm steps, which would flatten mm-resolution depth–dose
  curves.
* **Continuity at 2 MeV/u.** The *Bethe* branch is scaled by
  `1 + (S_low/S_Bethe − 1)·E₂/E`, so the correction vanishes at high energy.
  This corrects the low-energy scaling written in §3.2. Scaling the
  low-energy branch would diverge as 1/E and go negative near 1 keV.
* **Measured accuracy vs PSTAR (water, I = 75 eV):**
  * Stopping power: within 0.6% from 10 to 200 MeV; +2.5% at 1 MeV;
    +17.7% at 100 keV.
  * CSDA range: within 0.3% from 10 to 200 MeV; −1.8% at 5 MeV; −4.7% at
    1 MeV.
  * The low-energy excess comes from Bragg additivity of the elemental
    (gas-phase) ICRU 49 data. Water-specific ICRU 49 fits are a phase-1b
    item.
