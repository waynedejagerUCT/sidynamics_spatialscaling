# Scale-Dependent Sea-Ice Kinematics: NEMO vs. Satellite-Derived Drift

## Key documents

| File | Purpose |
|---|---|
| [`README.md`](README.md) | This document: project overview, approach, repository layout, data locations, usage and environment. |
| [`ROADMAP.md`](ROADMAP.md) | Analysis roadmap: per-task status and blockers, and model run progress per member. Update as work completes. |
| [`ProjectOutline.md`](ProjectOutline.md) | The scientific goals and research objectives (RO2, RO3). Use it to inform analysis and diagnostic choices. |
| [`TechnicalScientificReference_SEAICE_DYN_003_v5.md`](TechnicalScientificReference_SEAICE_DYN_003_v5.md) | How the `SEAICE_DYN_003` model output was generated: configuration, set-up, compute environment and the reason for each scientific choice. |
| [`PipelineDesign_ModelSatellite.md`](PipelineDesign_ModelSatellite.md) | Design note for the model–satellite comparability pipeline: product inventory, operator tests, effective resolution, noise floors, decisions (D1–D5), module layout, verification, decisions at approval and build order (§11). Approved 2026-12-09. |
| [`source material/`](source%20material/DIGEST.md) | How the satellite drift products were generated: OSI-455 ATBD and PUM, and Lavergne et al. (2021) for S2S. Start with `DIGEST.md`; the PDFs are kept local and are not committed. These take priority over file metadata for product details. |

## Aim

This project establishes whether, and at what spatial scales, a sea-ice model
reproduces the observed Antarctic sea-ice state and the balance of processes that
drives it. A NEMO-SI3 resolution hierarchy (2° to 1/4° run; 1/16° planned), run
standalone under fixed ERA5 and GLORYS12 forcing, is compared with satellite-derived
drift on a ladder of stated scales, each defined by box size. Every consistency
statement names its scale, and only differences beyond satellite retrieval
uncertainty are treated as model deficiencies.

Two kinematic tests are applied across the hierarchy:

- **Deformation** (divergence and shear) directly tests the model's rheology.
- **Vorticity**, which the rheology excludes and which emerges from the full
  momentum balance, is a first-order diagnostic. It has not been evaluated
  against observations before. A vorticity misfit is attributed to missing
  rotational physics only after forcing, drag, internal-stress and numerical
  causes have been ruled out.

Lagrangian and Eulerian diagnostics, together with storm case studies, show where
model and observations agree and where they diverge. Advective and non-advective
contributions to concentration change are also compared, to test whether the
model gets the right state for the right reasons. The finest member, GLOB16,
additionally provides the reference field for designing *in situ* buoy
deployments.

## Approach

**Eulerian source data**

- NEMO SI3 (`SEAICE_DYN_003`) ice velocity fields at multiple grid resolutions,
  coarse to fine: ORCA2, ORCA1, ORCA05, ORCA025, GLOB16.
- Satellite drift retrievals, kept as separate streams: OSI455_merged
  (daily, multi-sensor, 75 km), OSI455_single (daily, AMSR2, 75 km, true
  per-pixel times) and S2S. The S2S stream for the initial analysis is
  S2S_tinv: our own inversion of raw OSISAF S2S swath-to-swath pair tensors
  (62.5 km, 0–24 h pairs) into velocity-gradient tensors at 12 h and 24 h
  bins, compared with each other and with OSI455. S2S_inv, the S2S author's own hourly
  inversion, is awaited and will be a separate stream; locations under
  [Data](#data).
- Kinematics are Lagrangian wherever possible: model parcels are seeded at each
  observed start position and time and followed over the observed window
  (design note D2, which also lists the analyses that stay Eulerian, such as
  concentration and the Eq. 1 budget).

**Lagrangian simulation**

Synthetic ice parcels are seeded and advected through each velocity field using
[Parcels](https://parcels-code.org/) 3.1.4, which interpolates the native NEMO
C-grid velocities directly (choice and settings: design note D2).

**Diagnostics**

Each diagnostic is computed for every hierarchy member and satellite product,
compared at each rung of a scale ladder (each product's native grid, then common
boxes of 150–600 km), and carries the satellite retrieval uncertainty through so
that only significant differences are interpreted. The design is in
[`PipelineDesign_ModelSatellite.md`](PipelineDesign_ModelSatellite.md).

*Eulerian (gridded drift fields)*

- Drift speed and direction, and ice concentration (state consistency)
- Divergence, shear and total deformation (tests the rheology)
- Vorticity, the ratio of vorticity to total deformation, and the Okubo–Weiss
  parameter
- Change in deformation and vorticity with averaging scale
- A free-drift (wind-only) baseline through the same pipeline, to separate
  forcing skill from ice-dynamics skill (adopted; Marc de Vos's sea ice model)
- Eq. 1 partition: advection term, divergence term and residual Θ, with ridging
  grouped with the non-advective terms

*Lagrangian (simulated parcel trajectories)*

- Advection pathways
- Single-parcel and pair dispersion
- Deformation and rotation from parcel triangles (the quantities a buoy array
  measures)
- Meandering index, with model trajectories subsampled to the satellite timestep
- Cumulative distance travelled
- Zones of drift retention (also informs buoy deployment design)

*Attribution (for vorticity and deformation misfits)*

- Curl of air–ice and ocean–ice stress
- Ocean surface current vorticity
- Internal-stress, Coriolis and sea-surface tilt forces (v2 output)

*Synoptic events*

- Storm composites and cyclone case studies of vorticity and deformation

**Synthesis**

For each diagnostic, identify the effective scale at which a feature (e.g.
synoptic-scale vorticity, small-scale divergence, retention zones) becomes
resolved or is lost across the hierarchy.

## Repository structure

```
.
├── analysis/         (planned) command-line runs that produce comparison results
│                     (run_*.py; design note §9).
├── checks/           One script per build-step check or data check, named by step:
│   ├── s0_s2s_feasibility.py   Step 0: whether raw S2S pairs can be inverted to
│   │                           sub-daily tensors (per-cell bin coverage, overpass
│   │                           clusters, flags, usable span, model record alignment).
│   ├── s1_readers.py           Step 1: readers against known values (end points,
│   │                           windows, σ, flags, counts) and S2S triplet closure.
│   ├── s2_operator.py          Step 2: operator and aggregation on synthetic fields and
│   │                           real data; reruns of design-phase verifications 10–12.
│   └── results/                Markdown summary (+ JSON numbers, PNG figures) of
│                               each check run, numbers against expected values.
├── preprocessing/    (planned) command-line builders of observation, model and
│                     free-drift intermediates, written to ~/Data (build_*.py;
│                     design note §9).
├── scripts/          Importable library (no side effects on import) and the NEMO
│                     configuration utilities:
│   ├── config.py             Paths and decided constants for the comparison
│   │                         pipeline, each pointing to its design-note section.
│   ├── sphere_ops.py         Sphere geometry, polar frame and the Green's-theorem
│   │                         tensor operator with derived quantities (ζ, δ, D, W).
│   ├── comparison_grid.py    Native-cell inset-polygon tensors, cell masks, EASE2 box
│   │                         ladder and tensor aggregation (fractional overlap for S2S).
│   ├── satdrift.py           Readers for OSI455_merged, OSI455_single and raw S2S
│   │                         pairs, returning one standard Dataset per window/pair.
│   ├── audit_domain_cfg.py   Read-only audit of domain_cfg files for inclusion
│   │                         in the SEAICE_DYN_003 resolution hierarchy.
│   ├── trim_domain_cfg.py    Trims a domain_cfg file to a southern band below a
│   │                         target latitude (for the standalone SI3 setup).
│   ├── build_weights.py      Builds bilinear ERA5 and GLORYS interpolation weights
│   │                         for a trimmed domain with NEMO's SCRIP tools.
│   ├── expand_weights.py     Rewrites compacted SCRIP weights in positional form;
│   │                         --verify-only is the full weights check.
│   ├── estimate_beta_evp.py  Offline estimate of the aEVP relaxation parameter
│   │                         from model output, to check nn_nevp convergence.
│   │                         Also importable: beta_offline, and beta_from to
│   │                         switch between offline β and NEMO's beta_evp (v2).
│   └── kinematics.py         Shared C-grid code: domain_cfg loading, strain
│                             rates, vorticity (ζ² averaged F→T), |ζ|/total
│                             deformation, halo handling, ice/deformation thresholds.
├── tests/            (planned) pytest on synthetic fields; runs without data.
├── plots/            Plotting scripts, the figures they write (.png), and
│                     self-contained interactive explainers (.html):
│   ├── plot_beta_vortdef_hierarchy.py    8-panel map (ORCA2–ORCA025) of β and
│   │                                     |ζ|/total deformation at one 3 h record.
│   ├── plot_beta_rotation_timeseries.py  Season time series of % ice converged
│   │                                     (β ≤ nn_nevp) and % rotation-dominated.
│   ├── plot_orca025_nevp_timeseries.py   ORCA025 solver test: the same series for
│   │                                     nn_nevp = 100 / 500 / 2000.
│   ├── plot_orca025_nevp_vorticity_maps.py    ORCA025 solver test: signed
│   │                                     vorticity maps (3 dates × 3 settings) and
│   │                                     differences from 2000 with β contours.
│   ├── plot_orca025_nevp_deformation_maps.py  Total-deformation counterpart of
│   │                                     the vorticity maps, same scales.
│   ├── plot_s2_green_cancellation.py     Step 2 explainer: interior cell edges
│   │                                     cancel, so the area-weighted cell mean is
│   │                                     Green's theorem on the box boundary (V6).
│   ├── plot_s2_processing_strip.py       Step 2 explainer: one OSI455_single window
│   │                                     node → cell → 150/300 km box (--with-s2s
│   │                                     adds a raw S2S pair row).
│   ├── vp_loops_vs_evp_nudging.html      Interactive explainer: VP nested loops vs
│   │                                     EVP subcycles nudging towards balance.
│   ├── explainer_scale_lenses.html       Interactive explainer: a synthetic vortex
│   │                                     seen by each dataset (grid spacing vs
│   │                                     blur), box-size and radius sliders,
│   │                                     tensor vs magnitude aggregation, Okubo–Weiss.
│   ├── effective_resolution_bars.html    Grid spacing vs effective resolution per
│   │                                     dataset, with scale-ladder rungs (§5).
│   ├── signal_noise_vs_scale.html        Vorticity rms vs noise floors against box
│   │                                     size, usable window (design note §6).
│   ├── correlation_vs_scale.html         ORCA025–OSI455 vorticity correlation vs
│   │                                     box size; free-drift baseline pending.
│   ├── osi455_footprint_sampling.html    Interactive: synthetic drift field sampled
│   │                                     at grid spacing Δ with an overlapping
│   │                                     footprint F (OSI455 75 / 137.5 km); speed,
│   │                                     ζ and deformation, underlying vs retrieved.
│   ├── observation_time_windows.html     Example displacement windows of OSI455_merged,
│   │                                     OSI455_single, S2S_inv and raw S2S against
│   │                                     the 3 h model records (design note D2), plus
│   │                                     box plots of measured t0, t1 and duration,
│   │                                     15–30 Jul 2019.
│   └── single_sensor_window_pdf.html     Probability density of OSI455_single window
│                                         length t1 − t0, all retrieved 2019 vectors;
│                                         mean, median, percentiles, Gaussian check.
├── archive/
│   └── design_phase/ Prototypes and data checks from the design phase, not
│                     pipeline code (see its README): prototypes/ behind
│                     design-note numbers, data_checks/ for verifications 9–12,
│                     figure_helpers/ for plots.
└── misc/             Exploratory scripts (compute_monthly_mean.py: OSISAF 455
                      monthly means; dataset_exploring.py).
```

## Repository conventions

Adopted 2026-12-11 for the comparison pipeline (design note §9, §11). They keep
the repository readable for anyone cloning it and each build step reviewable.

**Folders by role.**
- `scripts/`: importable library only (functions, no side effects on import);
  modules are nouns (`satdrift.py`, `s2s_inversion.py`). The NEMO set-up
  utilities also live here.
- `preprocessing/` (`build_*.py`), `analysis/` (`run_*.py`) and `plots/`
  (`plot_*.py`): command-line scripts.
- `checks/`: one script per build-step check or data check, named by step
  (`s0_s2s_feasibility.py`), with a Markdown summary of each run in
  `checks/results/`.
- `tests/`: pytest on synthetic fields, with no data needed.
- `archive/design_phase/`: frozen design-phase code, for reference only.

**Scripts.**
- Paths and decided constants (ladder rungs, flag sets, window limits, inset
  fraction, coverage threshold, L_c bracket, Monte Carlo draws) live in one
  file, `scripts/config.py`, each with a pointer to its design-note section; no
  other script hard-codes them.
- Every script opens with a header: purpose, design-note sections and ROADMAP
  task, inputs, outputs, and a usage example.
- Command-line scripts take `--member`, `--product`, `--start` and `--end`;
  ORCA025 and July 2019 are defaults only, so extending to other members and
  months changes arguments, not code. Nothing branches on the member name.
- Existing outputs are not overwritten without `--overwrite`; random seeds are
  fixed and recorded; progress goes to a log.

**Data.** Intermediates live outside the repository, under
`~/Data/intermediate/SEAICE_DYN_003/comparison/`; nothing else in `~/Data` is
written:

```
comparison/
├── L1_obs/<product>/<YYYY>/<MM>/              observation vectors (S2S: 0–24 h pairs)
├── L2_model/<member>/<product>/<YYYY>/<MM>/   model parcels at that product's nodes
├── L3_tensor/<source>/<product>/              native-cell and box tensors, Monte Carlo σ
└── s2s_tinv/<source>/                         S2S tensor inversion, observed and model
```

Files are NetCDF with units and descriptions, and record the script, its
arguments, the git commit (with a flag for uncommitted changes), the source
files and the creation time. Only window end points, tensors and summary σ are
stored, never individual Monte Carlo draws or full parcel trajectories. Only
small results (check summaries, figures) are committed.

**Build steps.** Each step (design note §11) follows the same routine and starts
only on the project lead's instruction:
1. Brief: files, main functions, outputs and numerical pass criteria, agreed
   before coding.
2. Build: library code, command-line entry point and tests.
3. Check: run the check; write `checks/results/sN_….md`, numbers against
   expected values.
4. Docs: README tree, ROADMAP status, and the design note if a decision was made.
5. Review: show the diff; one commit per step, made when asked.

The extension to ORCA2–ORCA05 and April–October reruns the same scripts with
new arguments, each run with its own results summary.

## Usage

Run scripts in the `env010` environment (see [Environment](#environment)) from the
repository root; figures are written to `plots/` by default (`--out-dir` to change).

```bash
conda activate env010
```

```bash
python plots/plot_beta_vortdef_hierarchy.py --time 2019-09-15T12:00 --beta-source offline
```

```bash
python plots/plot_beta_rotation_timeseries.py --source offline --weight count
```

```bash
python plots/plot_orca025_nevp_timeseries.py --weight count --residual 0.05
```

```bash
python plots/plot_orca025_nevp_vorticity_maps.py --times 2019-09-01T12:00 2019-10-01T12:00 2019-10-30T12:00
```

```bash
python plots/plot_orca025_nevp_deformation_maps.py --times 2019-09-01T12:00 2019-10-01T12:00 2019-10-30T12:00
```

```bash
python plots/plot_s2_green_cancellation.py --window 2019-07-16
```

```bash
python plots/plot_s2_processing_strip.py --window 2019-07-16 --with-s2s
```

The two time-series scripts cache per-record results as CSV in
`~/Data/intermediate/SEAICE_DYN_003/` (`beta_rotation_ts_offline.csv`,
`orca025_nevp_ts.csv`) and reuse them unless `--recompute` is given; members not
held locally are then read from the cache only.

## Data

All datasets live outside this repository under `~/Data/`. This is deliberate:
the same holdings are shared by several other projects. Raw dataset `.nc` files
must never be committed or pushed to GitHub unless explicitly requested (`*.nc`
is excluded in `.gitignore`).

### NEMO

| Version | Members | `_icemod` fields | `nn_nevp` | Held |
|---|---|---|---|---|
| v1 | ORCA2–ORCA025 | 8 | 100 | external HDD only |
| v2 | ORCA2–ORCA025 | 29 | 500 | all local; external HDD |
| v2 `ORCA025_NEVP2000` | ORCA025 | 29 | 2000 | external HDD only |

`ORCA025_NEVP2000` is not a new version: it is v2 ORCA025 with only `nn_nevp`
changed, the third setting of the ORCA025 solver test (100 = v1, 500 = v2,
2000 = `v2/ORCA025_NEVP2000`).

```
~/Data/NEMO/
└── SEAICE_DYN_003_v2/
    ├── ORCA2/ ORCA1/ ORCA05/ ORCA025/   v2 output (nn_nevp = 500); local copies
    │                                    match the HPC MD5 lists
    ├── v2_md5_<RES>.txt                 MD5 lists made on the HPC
    └── md5_ORCA025_NEVP2000.txt

External HDD: all v1 and v2 output (incl. ORCA025_NEVP2000, needed for the solver
test, F6) and SEAICE_DYN_003_runrecords.tgz; all domain_cfg files,
as received (global) and 40°S trimmed; GLOB16_ANT40S/ inputs (with weights).
HPC: member run directories (configurations, logs) kept; output .nc files removed.
```

Each member directory holds its NEMO output (`_icemod`, `_grid_T`, `_sbcwind`,
`_SBC_scalar`) and its trimmed domain file (`domain_cfg_<RES>_ANT40S.nc`, needed for
cell metrics). v2 members also hold their run records (namelists, XMLs,
`ocean.output`, logs, timing files, verification reports, `PROVENANCE.md`).
Restart files are not kept. Monthly files are split from the run start
(18 Mar 2019), so `_201903-201904` covers 18 Mar – 18 Apr. Scripts select a
version through `DATA_ROOTS` in `scripts/kinematics.py`, which points at the local
directories; v1 and `ORCA025_NEVP2000` show as "not held locally" unless a root
is pointed at the HDD. Variant runs are read with
`load_grid(member, root, run_dir="ORCA025_NEVP2000")`.

### Satellite drift (OSISAF)

```
~/Data/seaicedrift/osisaf/
├── OSI455/south/merged/      OSISAF 455 daily drift, 75 km (EASE2 grid)
│   ├── <YYYY>/<MM>/          Daily files, 1990–2025 (<YYYY>/ also holds a yearly
│   │                         aggregate, identical to the daily files; readers skip it)
│   └── monthly_mean/         Derived monthly means (sh_monthly_mean_<YYYY>_<MM>.nc)
├── OSI455/south/single_sensor/
│   └── <YYYY>/<MM>/          AMSR2 (GCOM-W1) daily files, same grid as merged, with
│                             true sensing-time t0/t1 maps; 2019 only (SH files only)
└── S2S/                      OSISAF S2S swath-to-swath drift, 62.5 km (polar stereographic)
    └── <YYYY>/<MM>/<DD>/     Per-swath-pair files (AMSR2), <DD> = end-swath day;
                              currently 13–31 Jul 2019 only (raw S2S, the S2S_tinv input;
                              S2S_inv not yet held)
```

## Open gaps and decisions

Status and blockers for every task are in [`ROADMAP.md`](ROADMAP.md). The items
below are unresolved choices that shape the analysis.

> **GLOB16 configuration must be settled before its production run** (`ROADMAP.md`
> A5, A10): changing it afterwards means running the simulation again.

**Observational data**

- **S2S_inv:** awaited from the S2S author (no reply yet). It is an hourly
  inverse product, not 24 h bins. Delivery, grid, positions, footprint,
  uncertainty, period and the inversion set-up (J_constr, σ_i per pair, pair
  correlation, whether M is Lagrangian) are to be confirmed (B7; design note §2).
- **S2S_tinv:** our interim S2S stream (design note §2, §8; C9). The step 0
  checks (B8) set it to 12 h and 24 h bins (each cell sees two AMSR2 overpass
  clusters a day, so 3 h and 6 h are not resolved), 0–24 h pairs, flags
  {0, 13, 17} and the span 15–29 Jul 2019. The constraint strength is set by
  the step 4 recovery test, with a weaker-constraint run alongside.
- **Swath coverage:** raw S2S is held only for 13–31 Jul 2019, which limits
  S2S_tinv to that window; extending it is open (B2).
- **Season coverage:** OSI455_merged March and October 2019 are almost entirely
  wind-blended, so merged is usable April–September only; OSI455_single covers
  April–October.
- **Concentration product:** none held; needed for the observed Eq. 1 partition
  and the state comparison (B4).
- **Buoys:** AWI 2019 buoys are held; check their coverage against the model
  period (B5).
- **Retrieval uncertainty:** per-retrieval uncertainties (RO1 inputs) must be
  carried through every derived diagnostic, since gradients amplify error (B3, C5).

**Diagnostics**

- **Time matching:** decided as Lagrangian (design note D2; C3); S2S_tinv is
  Lagrangian within each pair and fixed-cell across pairs. Open within it: the
  ±3 h timing sensitivity for OSI455_merged and the S2S_inv delivery.
  Time-sensitive metrics such as the meandering index also need model
  trajectories subsampled to the satellite timestep (G5).
- **Masking:** coast and open-ocean masks are required for a valid tensor and
  are decided. Time thresholds are decided for OSI455: OSI455_single excludes
  windows outside 18–30 h and flags seam cells (corner-window skew > 3 h) for
  masking; OSI455_merged is treated as exact 24 h, bounded by the ±3 h shift
  test; raw S2S pairs need no skew rule. S2S flags are {0, 13, 17}, with flag 13
  handled like OSI455 flag 21 and flag 17 like flag 20 (B8); the S2S_inv rule
  remains open (design note D5, §11;
  C4).
- **Spatial comparability:** decided at approval (design note §11): 50% box
  coverage for now (to revisit), 450/600 km rungs run and kept or dropped on
  results, L_c bracket 75/150 km until RO1 covariances (B3), tracking-window
  average on the fine-resolution model rungs. Still open: the per-product
  re-estimate of satellite effective resolution (C7).
- **Free-drift baseline:** adopted, using Marc de Vos's sea ice model; deferred
  in the initial analysis phase, details when diagnosis of results starts (C8).
- **Convergence:** cells where `beta_evp` exceeds `nn_nevp` are carried as a
  coverage fraction and used to stratify misfits, not to mask them (design note
  D5; ~0.3% of ORCA025 ice area in July); the ORCA025 100/500/2000 test covers
  rotation-dominated ice (F4, F6).

## Environment

Analysis is carried out in the conda environment **`env010`** (Python 3.11.14).

```bash
conda activate env010
```

Full package list: `conda list -n env010`.

Project status: see [`ROADMAP.md`](ROADMAP.md).
