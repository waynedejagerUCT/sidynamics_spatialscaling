# Roadmap: SEAICE_DYN_003 scale-dependent kinematics

Living document: what is done and what is left. Scientific goals: [ProjectOutline.md](ProjectOutline.md). How the data were generated (configuration, set-up, compute environment, scientific choices): [TechnicalScientificReference_SEAICE_DYN_003_v5.md](TechnicalScientificReference_SEAICE_DYN_003_v5.md) ("tech ref").

**Last updated:** 2026-12-11 · All simulation and analysis use the 2019 season (18 Mar – 31 Oct); no 2022 runs planned.

**Status key:** ✅ done · 🟡 in progress · ⬜ not started, unblocked · ⛔ blocked (a task in *Blocked by* is not done)

**Data:** v1, v2 and `ORCA025_NEVP2000` — definitions and locations in README §Data; configuration in tech ref §1. **Analysis uses v2** (decided 2026-11-11); v1 only as the `nn_nevp = 100` setting of the ORCA025 solver test (A16, F6).

## Section overview

| # | Section | WP | Status | Open / unblocked | Blocked by |
|---|---|---|---|---|---|
| A | Model runs | 2.1 | 🟡 | 5 / 3 | — |
| B | Observational data holdings | 2.2 inputs | 🟡 | 6 / 6 | — |
| C | Shared foundations | 2.2 | 🟡 | 8 / 2 | — |
| D | Velocity-gradient diagnostics | 2.2 | 🟡 | 6 / 3 | C |
| E | Scaling with averaging scale | 2.2 | ⛔ | 2 / 0 | D4 |
| F | Vorticity attribution | 2.2 | 🟡 | 6 / 1 | D4 |
| G | Lagrangian analysis | 2.2 | ⛔ | 6 / 0 | C1, C2, C6 |
| H | Storm composites and case studies | 2.4 | ⬜ | 3 / 1 | D4 |
| I | Eq. 1 partition | 2.3 | ⬜ | 3 / 1 | C4, B4 |
| J | Synthesis | 2.2–2.4 | ⛔ | 2 / 0 | D–I |
| K | Deployment design | 3.1–3.2 | ⛔ | 3 / 0 | A20, D, G6 |

**Next up** (build order revised 2026-12-11, design note §11; supersedes the 2026-12-09 order). Initial phase: ORCA025 against OSI455_merged, OSI455_single and S2S_tinv, 15–29 Jul 2019. One step at a time, each followed by a quick check, each started only on the user's instruction:
0. ✅ B8 S2S feasibility data checks (2026-12-11): S2S_tinv at 12 h and 24 h bins, 0–24 h pairs, flags {0, 13, 17}, span 15–29 Jul.
1. ✅ C2 readers (`scripts/satdrift.py`, 2026-12-11): OSI455 streams as decided; raw S2S 0–24 h pairs with σ_d(T).
2. ✅ D4 inset-polygon operator and aggregation (`scripts/sphere_ops.py`, `scripts/comparison_grid.py`, 2026-12-11) on 75 km EASE2 and 62.5 km S2S cells, per OSI455 window and per S2S pair; verifications 1–3, 6, 7 and 10–12 (`checks/results/s2_operator.md`).
3. G1 Parcels set-up for OSI455 and S2S pair nodes (verification 8, run cost at S2S volume).
4. C9 S2S tensor inversion at 12 h and 24 h (synthetic test; model recovery).
5. C3/C4 single-window comparison, 15–29 Jul (D3).
6. C5 correlated Monte Carlo, including S2S_tinv.
7. Multi-day: G2 OSI455 chains with model twins; S2S_tinv 12 h series over 5 days, then the node-displacement inversion.

After review of this phase, the same run extends to ORCA2–ORCA05 and to April–October. Outside the build order: D6 native `icediv`/`iceshe`; F6 ORCA025 solver test (needs v1 and the 2000 run from the external HDD); B2 and B4 decisions; free-drift null (C8) deferred. S2S_inv awaited (B7). Prototype and data-check code is kept for reference in `archive/design_phase/`. Repository and data conventions, and the per-step routine (brief, build, check, docs, diff, commit): README §Repository conventions.

---

## A. Model runs (WP2.1)

**Status:** 🟡 · **Runs on:** HPC

### Run status per member

| Member | v1 (8 fields) | v2 config | v2 validation | v2 production | v2 archived | `nn_nevp` |
|---|---|---|---|---|---|---|
| ORCA2 | ✅ | ✅ | ✅ | ✅ | ✅ HDD | 500 |
| ORCA1 | ✅ | ✅ | — (via ORCA2) | ✅ | ✅ HDD | 500 |
| ORCA05 | ✅ | ✅ (hand-edited, A6) | — (via ORCA2) | ✅ | ✅ HDD | 500 |
| ORCA025 | ✅ (A16 100 setting) | ✅ | — (via ORCA2) | ✅ | ✅ local + HDD | 500 |
| ORCA025_NEVP2000 | — | ✅ (hand-copy exception, A16) | — | ✅ | ✅ HDD | 2000 |
| GLOB16 | — | ⛔ A10 | ⛔ A19 | ⛔ A20 | ⛔ A5 | open (A10) |

All v1 and v2 output MD5-verified and on the external HDD; run statistics and verification: tech ref §11, §12.

### Open tasks

| ID | Task | Status | Blocked by |
|---|---|---|---|
| A4 | Storage: all v1 and v2 output and all domains (global and 40°S) on the external HDD; v2 ORCA2–ORCA025 also local (393 GB disk; v1 and the 2000 run on the HDD only); HPC keeps run directories without output (scratch 118 GB); open: HDD copy of the HPC weights for ORCA2, ORCA1, ORCA025 (recommended); layout: README §Data | 🟡 | — |
| A5 | Decide where GLOB16 output is stored (~1.5 TB; 250 GB scratch); inputs in place (A18) | ⬜ | — |
| A10 | GLOB16 run design; informed by A16; `rn_Dt`: 900 s inadmissible (CFL ~757 s); choose 600, 450 or 300 s (`nn_itend` 32 832 / 43 776 / 65 664), a stated caveat, boundable by a two-timestep ORCA025 test; segments (~1.5 TB): `ln_rst_list = .false.`, same rank count, continuous `nn_it000`, keep each restart (~49 GB) until read, check drift continuity at the first boundary; `nn_nevp` ~2000; memory: one node (300 GB step) unconfirmed, record first-segment MaxRSS; multi-node blocked by `dia_mlr_init` deadlock (try `transport_protocol = p2p`); likely more than 2 XIOS servers; set `--time` ~2× estimate | ⬜ | — |
| A19 | GLOB16 validation run: generated configuration at the chosen `rn_Dt`, `nn_nevp` and ranks; all 29 fields written; measure memory and s/step | ⛔ | A10 |
| A20 | GLOB16 2019 production in segments; verify; archive | ⛔ | A19, A5 |

<details>
<summary>Completed tasks (A1–A3, A6–A9, A11–A18)</summary>

| ID | Task | Status |
|---|---|---|
| A1 | Map required outputs to SI3 field IDs | ✅ |
| A2 | Add 21 `_icemod` fields (29 total, incl. `beta_evp`) | ✅ |
| A3 | ORCA2 72-step validation of the v2 set-up; all 29 fields written after the ridging fix (A13) | ✅ |
| A6 | v2 production ORCA2 → ORCA025: all complete, verified and archived; ORCA05 `namelist_cfg` hand-edited (restart point only); details: tech ref §9.2, §12 | ✅ |
| A7 | ORCA05 ice-weights link checked and resolved | ✅ |
| A8 | General solver-variant runs dropped; superseded by A16 | ✅ |
| A9 | aEVP decision: keep aEVP; `nn_nevp = 500` for ORCA2–ORCA025; `rn_relast` unused under aEVP; details: tech ref §9.4 | ✅ |
| A11 | Technical reference updated for v2 and the 2000 run | ✅ |
| A12 | Apply `nn_nevp = 500` via the common template | ✅ |
| A13 | Ridging-diagnostics source fix; `nemo.exe` rebuilt | ✅ |
| A14 | `srun --mem=0` fix for job-step memory; effective step ceiling 300 GB | ✅ |
| A15 | ORCA025 XIOS memory risk assessed: low; no change needed | ✅ |
| A16 | ORCA025 solver-test runs, `nn_nevp` 100 / 500 / 2000: done, verified, on HDD (100 and 2000 not held locally; 500 is v2, local); 2000 run 20.9 h; first results: rotation-dominated share within ~2 points across settings; ζ and deformation differ from 2000 by ≤ 8% of the field; largest differences outside high-β ice; variant rules: `cn_exp` ≤ 29 characters, pass `--domain` to `verify_production.py`; full comparison: F6; details: tech ref §1, §9.2, §12 | ✅ |
| A17 | Leftovers deleted (local and HPC), closed 2026-11-09: 2000-run output and restarts, backups and empty directories; scratch 228 → 118 GB; run directories kept | ✅ |
| A18 | GLOB16 trimmed domain and weights rebuilt (2026-11-09): re-trim identical to the original, all three weights files pass the full check, backed up to HDD; ORCA05 weights still lost (rebuild only if ORCA05 is rerun); details: tech ref §5.4, §7.4 | ✅ |

</details>

---

## B. Observational data holdings (WP2.2 inputs)

**Status:** 🟡 · **Runs on:** observational data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| B1 | OSISAF 455 daily, 75 km: merged (multi-sensor) 1990–2025 (`~/Data/seaicedrift/osisaf/OSI455/south/merged`); single-sensor AMSR2 2019, SH only (`OSI455/south/single_sensor/2019`; true per-pixel `t0`/`t1`, satellite-only, 2 Apr – 1 Nov, October usable) | ✅ held | — |
| B2 | Raw OSISAF S2S swath, 62.5 km: 13–31 Jul 2019 held; input to S2S_tinv (C9) as 0–24 h pairs (decided 2026-12-11 after step 0; replaces 3–24 h and the 6–20 h stand-alone stream; the per-pair comparison is a diagnostic only); extending the holdings beyond July would extend S2S_tinv: decision open | ⬜ | — |
| B3 | Per-retrieval uncertainty: RO1 products pending; interim: OSISAF native uncertainty | ⬜ | — |
| B4 | Sea-ice concentration product for Eq. 1 and state comparison: none held yet | ⬜ | — |
| B5 | Drifting-buoy reference (AWI 2019 in `~/Data/insitu/AWIbuoys`; ISVP): check coverage against the model period | ⬜ | — |
| B6 | GLORYS surface currents for the optional free-drift variant (C8): check whether the ocean-forcing files are held | ⬜ | — |
| B7 | S2S_inv (T. Lavergne): an inverse problem (Kaminski & Mathieu 2017): hourly velocities over 48 h, observation operator M, cost J_obs + J_constr; hourly, not 24 h bins. Separate stream from S2S_tinv (C9). Request sent 2026-12-09, no reply yet. TBC: hourly or 24 h delivery, grid, positions, footprint, σ and coverage, geolocation bias, period. Questions to add: J_constr form and strength; σ_i per pair; treatment of correlation between pairs; whether M is Lagrangian | 🟡 | — |
| B8 | S2S feasibility checks (build step 0; design note verification 13), run 2026-12-11 (`checks/results/s0_s2s_feasibility.md`): per-cell share of bins with a valid swath time over observed days, area-weighted. Share ≥ 70% on 0% of area at 3 h, 5% at 6 h, 80% at 12 h; redundancy 2.1; two overpass clusters per day, 8–15 h apart. Decided: S2S_tinv at 12 h and 24 h bins; 0–24 h pairs; flags {0, 13, 17} (13 like OSI455 flag 21, 17 like flag 20); span 15–29 Jul 2019 | ✅ | — |

---

## C. Shared foundations (WP2.2)

**Status:** 🟡 · **Runs on:** v2 data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| C1 | NEMO reader: grid, masks, record loading and version switch done (`scripts/kinematics.py`); open: shared multi-file time-series reader; U/V positions for G1 | 🟡 | — |
| C2 | Readers (`scripts/satdrift.py`; built 2026-12-11, `checks/results/s1_readers.md`): OSI455_merged, OSI455_single, raw S2S 0–24 h pairs, one standard Dataset each (true geodesic displacement, per-node windows, σ, flags {0, 13, 17} with covariates). Single-sensor `lat1`/`lon1` are inconsistent with `dX`/`dY` (median ~20 km), so end points come from `dX`/`dY`. Interim S2S σ_d(T) read off L21 Fig. 5b. S2S σ factors from triplet closure: 7 × σ_d for flag 13, 2 × for flag 17 (decided 2026-12-11). Open: S2S_inv reader (B7) | 🟡 | — |
| C3 | Lagrangian time matching (decided 2026-11-30, design note D2): model parcel seeded at each observed start position and t0, advected to t1 through the 3 h means (Parcels 3.1.4, RK4, native C-grid); compare mean velocity over the window at midpoint geometry. Windows: merged nominal 12–12 UTC (±3 h shift sensitivity); single per-pixel `t0`/`t1`; S2S pairs 0–24 h at the pair nodes (feeding C9); S2S_inv TBC. S2S_tinv is Lagrangian within each pair, fixed-cell across pairs. Duration classes never pooled. Eulerian window mean kept as a diagnostic | ⛔ | C1, C2 |
| C4 | Spatial comparability (design note D1, D4, D5): parcels at each product's native nodes (tracking-window average on fine-resolution model rungs); coast and open-ocean mask along the whole path; tensor on the 0.40–0.60 inset polygon from bilinear node vectors, midpoint geometry (equals the corner tensor on day 1); aggregation onto EASE2 boxes (150/225/300/450/600 km), parent-cell weights, 50% coverage. OSI455 decided (2026-12-09): flags {20, 21, 30}, {20, 30} as sensitivity run, 22–25 excluded; single masks windows outside 18–30 h and seam cells (corner skew > 3 h); merged exact 24 h; S2S flags {0, 13, 17}, no skew rule (B8). Open: S2S_inv | ⛔ | C1, C2, C3 |
| C5 | Correlated-error Monte Carlo through each product's route at every rung (native to coarsest) and per duration class (~24 h, including S2S_tinv 24 h; S2S_tinv 12 h): significance and noise-bias correction of squared quantities. S2S_tinv: node noise per pair plus a per-swath term, through the operator and the inversion (C9), 200 draws. OSI455 (decided, design note §6): file look-up σ_d (single 2.9 km flag 30; ATBD 2.8, noted), σ_u = σ_d/T per vector; merged σ includes timing, ±3 h shift reported separately; single has no timing term; merged and single each compared against the model, never differenced | ⛔ | C2, C4, B3 (interim OK) |
| C6 | v2 ORCA2–ORCA05 copied locally (2026-11-11); all 35 `.nc` files per member match the HPC MD5 lists; read through `DATA_ROOTS["v2"]` | ✅ | — |
| C7 | Re-estimate satellite effective resolution (the 350–400 km figure is a bound, not the resolution): three-cornered hat ORCA025 / OSI455_single / S2S_tinv 24 h bins (or S2S_inv, B7) on matched 24 h windows, modelling the single–S2S error correlation (same sensor and tracking); check against the tracking-window floor (design note §5) | ⛔ | C2–C4, C9 |
| C8 | Free-drift null, adopted 2026-12-09: uses Marc de Vos's sea ice model; deferred in the initial phase; details when diagnosis of results starts (design note §8, §11). Earlier placeholder outline (u = α R(θ) U₁₀ from each member's `_sbcwind`, optional GLORYS current, B6) kept until then | ⛔ | C2 |
| C9 | S2S_tinv (decided 2026-12-11; design note §2, §8): raw S2S pair tensors inverted into fixed-cell 12 h (00/12 UTC) and 24 h (12–12 UTC) tensors on 62.5 km cells, compared with each other and OSI455 (step 0); overlapping 48 h windows, central 24 h kept (decide first: single whole-period solve per cell instead; design note §8); overlap-weighted pairs; σ_i from node σ_d(T) plus a per-swath term; temporal-smoothness constraint, strength from model recovery and observed normalised misfits ≈ 1, weaker run alongside. Outputs: fields, posterior σ, pairs per value. Identical inversion on model pair tensors (`scripts/s2s_inversion.py`) | ⛔ | B8, C2–C4 |

---

## D. Velocity-gradient diagnostics (WP2.2: divergence, shear, total deformation, vorticity)

**Status:** 🟡 · **Runs on:** v2 data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| D1 | C-grid operators (divergence, shear, total deformation, vorticity) implemented (`scripts/kinematics.py`); open: coastal free-slip bias (`fmask = 0` on land F-points) | 🟡 | — |
| D2 | Synthetic-field tests: prototype run (routes agree within 0.25% on linear fields; coastal T-point vorticity −29% in the first row; ORCA05 seam clean inside `interior_cols`). To add (design note §11): cell-corner operator on product cells; frame invariance; aggregation consistency, including midpoint geometry; coastal mask; moving cells over 24–72 h; area-change divergence check; parcel integration. Tests move to `tests/test_operators.py` with the pipeline | 🟡 | — |
| D3 | Test case (initial phase, design note §10): ORCA025 vs OSI455_merged, OSI455_single and S2S_tinv, 15–29 Jul 2019; Lagrangian matching; native rungs plus 150–600 km; S2S_tinv vs the model through the identical inversion (primary) and the model's true bin means (diagnostic), at 12 h and 24 h; 12 h vs 24 h; per-pair misfit vs duration; S2S_tinv 24 h vs OSI455 at ≥ 150 km; shared masks, β stratification, Monte Carlo noise; free-drift null deferred | ⛔ | D2, C3–C5, C9 |
| D4 | All members × products × rungs (OSI455_merged Apr–Sep, OSI455_single Apr–Oct): vorticity, divergence, strain, total deformation, Okubo–Weiss; significance masks; correlation and variance ratio reported separately; results below a member's effective resolution flagged (ORCA1 < 150 km, ORCA2 < 300 km); product vs product at ≥ 150 km, matched duration class only | ⛔ | D3, C6 |
| D5 | S2S beyond July 2019: rerun D4 for S2S_inv over its full delivered period (B7), and for S2S_tinv if B2 extends the raw S2S holdings | ⛔ | D4, B7 |
| D6 | Check offline operators against native `icediv`/`iceshe` | ⬜ | — |

---

## E. Scaling with averaging scale (WP2.2)

**Status:** ⛔ · **Runs on:** v2 data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| E1 | Scaling exponents per member and product from the D4 ladder outputs (the ladder itself is built in C4) | ⛔ | D4 |
| E2 | Identify the scale at which vorticity and deformation features are resolved or lost | ⛔ | E1 |

---

## F. Vorticity attribution (WP2.2 attribution sequence, steps 1–3)

**Status:** 🟡 · **Runs on:** v2 data; F0 v1, F6 the three ORCA025 settings · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| F0 | v1 preview of F4 (no observations): convergence falls and rotation dominance rises with resolution; rotation-dominated ice is the least converged; supports A16; figures: `plots/plot_beta_vortdef_hierarchy.py`, `plots/plot_beta_rotation_timeseries.py` | ✅ | — |
| F1 | Step 1: locate vorticity misfits beyond retrieval uncertainty | ⛔ | D4 |
| F2 | Step 2a: test against curl of air–ice and ocean–ice stress, and ocean-current vorticity | ⛔ | F1 |
| F3 | Step 2b: test against internal stress, Coriolis and tilt | ⛔ | F1 |
| F4 | Step 2c: numerical contribution from `beta_evp` maps and the 100/500/2000 sequence; numerics excluded if the misfit exceeds the 500–2000 difference and that difference shrinks with N | ⛔ | F1, F6 |
| F5 | Step 3: interpret any residual (continuum / rotational physics) | ⛔ | F2–F4 |
| F6 | ORCA025 solver-test comparison (A16 runs) binned by β: vorticity, deformation, their ratio, drift, concentration, thickness; does 500 → 2000 change less than 100 → 500? (offline β for 100; `beta_evp` for 500 and 2000) | ⬜ | — |

---

## G. Lagrangian analysis (WP2.2)

**Status:** ⛔ · **Runs on:** v2 data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| G1 | Parcels 3.1.4 set-up (decided 2026-11-30, design note D2): `from_nemo` on native C-grid velocities, periodic halo, RK4 with steps aligned to the 3 h records, step-in-time records; shared with C3. Multi-day (decided 2026-12-09, design note §8): 5-day lifetime, daily cohorts (block bootstrap); free-running twins (corner parcels from day 0, never reset) and re-anchored twins (daily node releases), both interpolated bilinearly to the inset vertices, both run | ⛔ | C1, C6 |
| G2 | Observed tracked polygons (design note §8, decided 2026-12-09): 0.40–0.60 inset per cell (6% loss per link, 77% survive four links); OSI455_single primary, merged one set, S2S_inv once held; S2S_tinv: fixed-cell 12 h series over 5 days, then node-displacement inversion for chaining; one link per daily file, bilinear d*/t0*/t1*, chain ends at any invalid node; numpy, EASE2 frame; per-link tensor, skew, δ, area; loss-bias check; δ ≈ 0, per-node times. Buoys, B5 | ⛔ | C2 |
| G3 | Pathways, cumulative distance, retention zones | ⛔ | G1, G2 |
| G4 | Single-parcel and pair dispersion | ⛔ | G1, G2 |
| G5 | Meandering index (model subsampled to satellite timestep) | ⛔ | G1, C3 |
| G6 | Parcel-triangle deformation and rotation; cross-check with D | ⛔ | G1, D4 |

---

## H. Storm composites and case studies (WP2.4)

**Status:** ⬜ · **Runs on:** v2 data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| H1 | Storm detection/tracking (ERA5 or `_sbcwind` `wspd`) | ⬜ | — |
| H2 | Storm-relative composites of vorticity and deformation | ⛔ | H1, D4 |
| H3 | Cyclone case studies (prefer events in the S2S window, 13–31 Jul 2019, or the S2S_inv period if longer, B7) | ⛔ | H2 |

---

## I. Eq. 1 partition (WP2.3)

**Status:** ⬜ · **Runs on:** observational data (I1); v2 data (I2) · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| I1 | Observed: advective terms from drift, Θ as residual | ⛔ | C4, B4 |
| I2 | Model: advective and non-advective terms from `afxdyn`, `afxthd` and net ridging/rafting (ORCA025 now; other members after C6) | ⬜ | — |
| I3 | Compare over matched time windows and scale-ladder rungs | ⛔ | I1, I2 |

---

## J. Synthesis (WP2.2–2.4)

**Status:** ⛔ · **Runs on:** v2 data · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| J1 | Localise model deficiencies by variable, region, season and scale | ⛔ | D–I |
| J2 | Update README Aim/Approach with results | ⛔ | J1 |

---

## K. Deployment design (WP3.1–3.2)

**Status:** ⛔ · **Runs on:** GLOB16 2019 run · local

| ID | Task | Status | Blocked by |
|---|---|---|---|
| K1 | Evaluate the GLOB16 2019 reference realisation against retrievals (MIZ focus) | ⛔ | A20, D |
| K2 | Lagrangian release experiments for candidate array geometries | ⛔ | K1, G6 |
| K3 | Array design and site recommendations for InSync Theme 2 | ⛔ | K2 |
