# Model–satellite comparability pipeline: design note (approved 2026-12-09)

**Status:** **approved 2026-12-09** (decisions at approval in §11); draft 2026-11-11; revised 2026-11-16 to the spatial-comparability outline (native grids, cell-corner tensor, tensor-aggregated scale ladder; §7, §11); revised 2026-11-30 for temporal matching (D2 decided: Lagrangian kinematics), the S2S_inv product (§2; details TBC from its author) and the restriction of raw S2S to ~6–20 h pairs; revised 2026-12-09: time-threshold masking and the uncertainty treatment decided for OSI455_merged, OSI455_single and raw S2S (D2, D5, §6, §8); multi-day design decided (5-day tracked polygons, daily cohorts, free-running and re-anchored model twins, parcel-loss handling; D5, §8); flag 21 moved into the main set, {20, 30} as the sensitivity run (D5, §6); one operator for single-day and multi-day work, the 0.40–0.60 inset polygon on the bilinear interpolant of the node vectors (D4, §8). Revised 2026-12-11 for the initial analysis phase: a new stream, **S2S_tinv**, our own inversion of the raw S2S pair tensors into fixed-cell 3 h tensors (6 h fallback) (§2, D2, §6, §8, §9); raw S2S input widened to 3–24 h pairs, replacing the 6–20 h stand-alone stream; S2S_inv recorded as an hourly inverse product (§2); revised build order with a step-0 feasibility check (§11). Pipeline code is built one step at a time in the order in §11, each step started on the user's instruction. Step 0 decisions (2026-12-11, §11): S2S_tinv at 12 h and 24 h bins, compared with each other and with OSI455; raw S2S input 0–24 h pairs; S2S flags {0, 13, 17}; span 15–29 Jul 2019. Open: S2S_inv details and its time-threshold rule (requested from its author, no reply yet; §2, D5); the S2S_tinv constraint strength and window design (step 4, §11). Analysis of OSI455_merged, OSI455_single and S2S_tinv goes ahead meanwhile. All numbers below come from
prototype runs on v2 data (July 2019 unless stated). Product-generation facts come from the OSI-455 ATBD/PUM and Lavergne et al. (2021) (L21); see `source material/DIGEST.md`. Prototype and data-check code is kept for reference in
`archive/design_phase/` (not pipeline code; see its README); the pipeline itself is written fresh into the modules in §9.

## 1. Constraints carried into every choice

- Each comparison is made at one stated scale, defined by box size (ProjectOutline WP2.2; convention 1). Satellite vectors are never resampled: the model is brought to each product's native nodes, and coarser scales come from aggregating the gradient tensor (D1, D4).
- Kinematics are Lagrangian wherever possible (decided 2026-11-30): model parcels follow the ice over each observed window, and gradients are taken on the moving parcel polygons (D2, D4). Where Lagrangian methods do not apply, D2 lists the exceptions.
- Observed vectors are measured Lagrangian displacements and are used as given. Parcels are simulated only in the model (and the free-drift null), seeded at the observed start positions and times. Coarser rungs aggregate native-cell tensors; no velocity field, observed or model, is coarsened or advected.
- Only differences beyond retrieval uncertainty are interpreted (convention 2). Uncertainty is therefore propagated through the native-cell tensor (inset polygon, D4) and the tensor aggregation (B3, C5).
- Vorticity is a first-order diagnostic with a strict attribution order: forcing, drag, internal stress, numerics, and only then missing physics (convention 4; F1–F5).
- The run is a forced hindcast. Synoptic, wind-driven features should match in phase; features the model generates itself need not.
- Model specifics: `sivelu`/`sivelv` are 3 h means (`cell_methods = time: mean (interval: 900 s)`) at U/V points in the i/j frame. Records are selected by `time_counter_bounds`. The domain is south of 40°S. ORCA05 carries halo columns (`interior_cols`). F-points use free slip (`fmask = 0` on land). `nn_nevp = 500`.

## 2. Product inventory (inspected)

**Observation set (decided; revised 2026-11-30 and 2026-12-11):** OSI455_merged, OSI455_single (AMSR2) and S2S, where the S2S streams are:
- **S2S_tinv (our own interim stream, decided 2026-12-11):** an inversion of the raw S2S **pair tensors** into fixed-cell velocity-gradient tensors at **12 h and 24 h resolution, run as two inversions and compared with each other and with OSI455** (decided 2026-12-11 after step 0), on the 62.5 km polar-stereographic cells. The 24 h bins run 12:00–12:00 UTC, matching the OSI455 window; the 12 h bins start at 00 and 12 UTC, so two of them nest exactly in each 24 h bin; both align to the model's 3 h records (four and eight records). Step 0 ruled out 3 h and 6 h: each cell sees two AMSR2 overpass clusters per day, 8–15 h apart (median 13.3 h), so the data hold about two independent increments per day (§11, verification 13). Outputs per bin length: tensor fields, posterior σ and pairs per value. Why tensors rather than node displacements:
  - each pair's tensor comes from four corners measured in the same two images at the same times; inverting each node separately would give neighbouring corners different time filters, and those differences would appear as false rotation or divergence;
  - the swath geolocation error is roughly a rigid along-track offset, which moves all four corners alike and so largely cancels in the gradients;
  - the pair tensor is a time average of the sub-daily tensors (to the accuracy of midpoint geometry, D4), so the inversion is linear, with a closed-form solution and posterior σ.

  The cost is fewer observations per cell, since a tensor needs four valid corners (checked in step 0, §11). The constraint term and σ_i are our own documented choices, not Lavergne's; fairness comes from applying the identical inversion to the model pair tensors. Method: §6, §8, §9 and build step 4 (§11).
- **Raw S2S (input to S2S_tinv, held 13–31 Jul 2019):** pairs of **0–24 h** (decided 2026-12-11 after step 0, replacing 3–24 h, which replaced the earlier ~6–20 h stand-alone stream). Pairs under 3 h (consecutive orbits, about 1.6 h apart; 248 of 3 472 in July 2019) are kept: they link the swaths within an overpass cluster and raise the redundancy from 1.9 to 2.1 pairs per increment. The model cannot resolve variability inside its 3 h records, so for these pairs the model counterpart is a partial-record mean along the parcel path, and their σ_d(T)/T is large (§6). Pairs longer than 24 h are excluded because the point of S2S is its sub-daily resolving power. Raw S2S is no longer a stand-alone stream: the per-pair model–observation comparison is kept as a diagnostic only, since it comes free with the inversion.
- **S2S_inv (separate stream, awaited):** the S2S author's (T. Lavergne) own inversion. A presentation of his shows it is an inverse problem (Kaminski & Mathieu 2017): the unknowns are hourly velocities over 48 h, an observation operator M maps them to the S2S vectors, and the cost J = J_obs (σ_i-weighted misfit) + J_constr is minimised. The product is therefore hourly, not the 24 h bins first assumed. It stays a separate stream from S2S_tinv when it arrives, and is used over the longest period supplied.

**S2S_inv: to be confirmed (TBC) with the author; request sent 2026-12-09, no reply yet.** Planning assumptions are marked; none is confirmed. Analysis of OSI455_merged, OSI455_single and S2S_tinv goes ahead meanwhile.
1. Delivery and bin convention: hourly fields or 24 h averages; if 24 h, 00–00 or 12–12 UTC. 12–12 is preferred, because it matches the OSI455_merged nominal window and is close to OSI455_single.
2. Grid: spacing, projection and node positions. **Assumed: the same 75 km EASE2 grid as OSI455 (unconfirmed).**
3. Position convention: whether each vector's position is the bin start, the bin midpoint, or derived from the pair positions.
4. Effective footprint: the SAR or image tracking-window size, and any spatial smoothing in the inversion.
5. Uncertainty: per-vector σ (covariance if possible), plus coverage or weight sum and the number of pairs per vector.
6. Whether the sub-daily geolocation bias is carried into the stated uncertainty.
7. Period: likely 15–31 Jul 2019, possibly longer.
8. Inversion set-up: the form and strength of J_constr; σ_i per pair; how correlation between pairs that share a swath is treated; whether M is Lagrangian (follows the ice) or fixed-point.

The products differ from one another and from the model in footprint, window, timing, coverage and error structure. Those differences are part of the project's methodological design and motive, not defects for the pipeline to remove. The pipeline therefore keeps each product as a separate stream with its own metadata, and comparability decisions are made as the project evolves. Where this note proposes a treatment (D1–D5), it is a starting default, not a final resolution.

OSI455_single shares the merged grid and variables. It differs in its true per-pixel `t0`/`t1`, in being satellite-only (no flags 22–25), and in coverage (2 Apr – 1 Nov 2019, October usable). Details: `source material/DIGEST.md`, consequence 6.

| | OSI455 (CDR v1.0) | OSI-SAF S2S (AMSR2), raw | NEMO-SI3 v2 |
|---|---|---|---|
| Path | `OSI455/south/merged/<YYYY>/<MM>/` | `S2S/2019/07/<DD>/` (DD = end-swath day) | `SEAICE_DYN_003_v2/<MEMBER>/` |
| Grid | EASE2 LAEA (EPSG:6932, WGS84), 144 × 144, 75 km | Polar stereographic, lat_ts −70°, Hughes ellipsoid, 131 × 125 subset, 62.5 km | ORCA C-grid; median e1t at 65°S: 94 / 47 / 23 / 12 km |
| Vector | `dX`, `dY` (km) as **projected-coordinate differences** along x/y (merged: match the projected `lat1`/`lon1` end points to < 1 m; single-sensor: `lat1`/`lon1` disagree with `dX`/`dY` by a median ~20 km while `dX`/`dY` agree with merged, so end points come from `dX`/`dY` for both streams; step 1, verification 15) | `driftX`, `driftY` (km) along PS x/y; no end positions (end = inverse PS of x + driftX) | `sivelu`, `sivelv` (m s⁻¹), i/j frame, U/V points |
| Window | Per-pixel `t0`/`t1`; all **12:00 → 12:00 UTC**, 24.0 h, every pixel (Mar–Oct 2019); `time` = window end. This is by construction of the merged product: the real sensing times (about 8–16 UTC) are folded into the uncertainty through σ¹² (ATBD §3.6.2). The single-sensor files carry true `t0`/`t1` maps (PUM §4.2.2). The AMSR2 single-sensor files are now held for 2019 (see `source material/DIGEST.md`, consequence 6). OSI455_single window length t1 − t0 over all retrieved 2019 vectors (flags 20, 21, 30; 386 023): mean 24.00 h, median 23.97 h, SD 1.37 h; 5th–95th percentile 21.9–26.4 h; 99% 19.8–28.4 h; full range 11.9–38.2 h. Not Gaussian: sharply peaked, heavy shoulders, slightly right-skewed, lumpy because lengths follow the overpass times (`plots/single_sensor_window_pdf.html`). | Swath start/end (in file name and attributes) plus per-pixel offsets `t0`/`t1` of a few minutes; 1.6–70.9 h, roughly uniform, median 29.7 h; only 3–24 h pairs are used (S2S_tinv input, §2) | 3 h means; files 18th to 18th, last file 18 Oct – 1 Nov |
| Uncertainty | `uncert_dX_and_dY` (1σ, km): median 2.6, p95 6.6; nominal vectors 2.6, wind-blended 5.8. It is a **validation look-up** by sensor, flag and season (SH winter AMSR: 2.8 / 5.3 / 8.3 km for flags 30 / 20 / 21), merged with inverse variance × 1.5. It carries no spatial covariance (ATBD §3.6, §5.3). The OSI455_single files store 2.9 km for flag 30 (5.3 / 8.3 km for 20 / 21 match the table); the cause is not documented in the ATBD, PUM or file metadata, and the effect is under 4% on σ. File values are used (§6); question for the product author | **None in the files.** Buoy validation (L21 Table 2, SH, 24 h): RMSE 1.4 / 1.6 km (dX / dY); about 0.5 km at 100 min rising to about 2 km at 52 h (L21 Fig. 5). Triplet closure (§6) gives 0.5–0.7 km for the matching error alone (lower bound). Interim σ_d(T) per pair from the L21 curve (§6) | — |
| Flags | Valid ≥ 20. Mar–Oct 2019 valid vectors: 30 nominal 66%, 25 blended with wind 19%, 22 interpolated 6%, 20 smaller window 5%, 21 corrected 1%, 23/24 wind-filled 0.5% | 0 nominal (2% of cells); 3 land, 4 no ice, 5 coast/MIZ, 7 no image, 10, 12, 14 rejected; 13 corrected with neighbours; 17 smaller pattern (step 0, 2026-12-11: main set {0, 13, 17}; D5) | `siconc > 0.15`; `beta_evp` |
| Coverage | Daily, 1990–2025 (Mar–Oct 2019: 245/245 days). **Only Apr–Sep is satellite-based**: March and October 2019 are the SH transition months, with 0% nominal and 76% / 95% wind-blended vectors (ATBD §5.2.2; verified) | 8907 pairs; 276 start and 248 end swaths; each end swath is paired with 29–43 starts; median 95 nominal vectors per pair | 18 Mar – 1 Nov 2019, all members local |

Notes:
- `OSI455/south/merged/2019/` also holds a yearly aggregate file (30 Mar – 25 Dec). It is byte-identical in content to the daily files, so readers must glob `<MM>/*.nc` only.
- **About 20% of valid OSI455 vectors in Mar–Oct 2019 (flags 23–25) are wholly or partly from a wind-drift model**, almost all of them in March and October. That model is an ERA5 free-drift model, u = A·U₁₀ + U_wg, with monthly A and θ maps (ATBD §4). It shares NEMO's forcing, so these vectors must be excluded. Otherwise both the forced model and the free-drift null get credit from the wind. In practice, OSI455 comparisons cover **April–September** only.
- Each OSI455 vector is the CMCC displacement of a **~137.5 km disk pattern** (62.5 km square for flag 20), centred on 75 km nodes. Neighbouring windows overlap, and a neighbour-consistency QC (Δmax = 10 km) is applied on top (ATBD §3.2, §3.5). Errors are therefore spatially correlated by construction.
- Source documents for these facts: `source material/DIGEST.md`.
- The two products have different projections and ellipsoids but the same orientation (south-polar, lon₀ = 0). Their x/y axes therefore point the same way everywhere.
- The `dX`/`dY` values are LAEA projected lengths, not true lengths. Against true (geodesic) displacements they differ by 0.96–1.04 in length and under ±0.07° in direction over the July 2019 ice (step 1, verification 15; the design-phase figures of ±3.3% and ±1.9° are superseded). Because the scale distortion is anisotropic, about 2ε of the shear leaks into the vorticity if `dX`/`dY` are used as displacements.

## 3. C6: v2 ORCA2–ORCA05 readable (done)

The v2 ORCA2, ORCA1 and ORCA05 output is already local under `SEAICE_DYN_003_v2/`. All 35 `.nc` files per member match the HPC MD5 lists, and `load_grid`, `has_output` and `interior_cols` work for every member. v1 and `ORCA025_NEVP2000` are now on the HDD only, which matters for F6. README §Data and ROADMAP are updated to match.

## 4. Operator tests (D2)

The test fields are defined analytically on the sphere, centred at 65°S, 30°W. Truth comes from Stokes integrals on 1 km circles.

- **Route A** is the native C-grid route (`kinematics.vorticity_f`, `strain_components`).
- **Route B** is the comparison-grid route: U/V → T, then the polar frame, then a conservative box mean onto EASE2 nodes, then Green's theorem on the dual quads.
- **Route O** samples the field at the OSI455 nodes, block-averages and applies Green's theorem, as an observation would.

| Test | Route A (ORCA025 native) | Route B, L = 75 / 150 / 300 km | Route O, same L |
|---|---|---|---|
| Solid-body rotation ζ/truth | 1.0006 | 1.0009 / 1.0011 / 1.0015 | 1.0010 / 1.0012 / 1.0016 |
| Pure divergence | 0.9989 | 0.9990 / 0.9985 / 0.9975 | same to 1e-4 |
| Pure shear, pure tension | total deformation exact; shear and tension mix by the i/j-to-polar angle, as expected | 1.0002–1.0013 | same |
| Cross-talk (e.g. ζ from pure shear) | < 1e-3 | < 2e-3 | < 2e-3 |
| Gaussian vortex peak (a = 150 km) | 0.999 | 0.86 / 0.65 / 0.20 | 0.89 / 0.67 / 0.20 |
| Route B vs ideal (exact velocities, same filter) | — | ≤ 0.3% rms | — |
| Route O vs route B (point sampling vs area mean), a ≥ 150 km | — | 2–4% rms | |
| Coast (rotation field at the Weddell coast) | ζ_F correct off land; **`vorticity_t` −29% in the first coastal T row** (zeros on land F-points) | corner-node coverage ≥ 0.9: < 1%; 0.75–0.9: −3%; < 0.5: −22% to −26% | |
| ORCA05 seam | F column −1 is wrong (sign flipped, since the halo duplicates); everything inside `interior_cols` is correct | 1.000–1.003 | |

These tests predate the revised design. Route O at L = 75 km is the native-rung operator. Routes A and B remain useful as references, but the revised chain (native cell-corner tensor, then tensor aggregation) needs the extra verification listed in §11.

**Conclusions:**
1. The two routes agree to better than 0.25% on resolved fields, so method differences cannot masquerade as model–observation differences.
2. Attenuation at scale L is large: a vortex of radius a = L keeps only about 60–65% of its peak. Every magnitude must therefore be quoted "at L", and model and observations must go through the identical filter. Point sampling (O) and area means (B) differ by only 1–4%.
3. The first prototype assigned whole model cells to boxes by their centres. That gave a 1.4% bias and spurious coverage drop-outs, so any model-to-box assignment must be conservative (overlap-weighted). In the revised design this applies to the fractional S2S weights and to the optional tracking-window average (D1).

## 5. Effective resolution

The estimator is coherence and gain between datasets that share the forcing, plus spectral roll-off. All fields are daily (12:00–12:00 UTC) means from July 2019, remapped conservatively to a common EASE2 grid. λ is wavelength, and L ≈ λ/2 is the node spacing whose Nyquist wavelength is λ.

| Dataset | Evidence | Effective λ | As grid spacings |
|---|---|---|---|
| ORCA025 | KE spectrum about k⁻² down to ~100 km, then steepening to ~k⁻⁴; ORCA05 matches it to ~90 km | ~90–100 km | ~8Δx (forcing-limited?) |
| ORCA05 | vs ORCA025: coherence ≥ 0.9 and gain ≥ 0.7 for λ ≥ 90 km | ~90 km | ~4Δx |
| ORCA1 | coherence ≥ 0.5 at λ ≥ 104 km; gain ≥ 0.5 at λ ≥ 190 km | ~200 km | ~4Δx |
| ORCA2 | coherence ≤ 0.8 even at 1500 km; gain ≥ 0.5 only at λ ≥ 540 km (few segments; ice-extent mismatch) | ~500 km | ~5Δx |
| OSI455 daily | vs S2S (partly independent: same CMCC chain and AMSR2 36.5 GHz is one of the OSI455 inputs; matched 24 h windows): coherence 0.14 / 0.27 / 0.35 / 0.67 at 148 / 237 / 300 / 428 km | **a bound, not the resolution**: resolved to at least ~350–400 km; to be re-estimated | ≤ ~5Δx |
| Raw S2S (~24 h; prototype, before the 3–24 h S2S_tinv input rule) | vs OSI455 as above; vs ORCA025: coherence ≤ 0.1 below 240 km at every interval (3–72 h) | as for OSI455: a bound at 24 h, to be re-estimated with the S2S_tinv 24 h average or S2S_inv (C7) | ≤ ~6Δx |

**The satellite figures are bounds, not resolutions.** Coherence between two products falls when *either* one's noise grows. A drop at 350–400 km therefore says only that the pair shares signal down to that wavelength. Each product on its own may resolve finer scales. The figure also mixes in temporal mismatch (merged OSI455 at nominal 12 UTC against swath-timed S2S).

**Re-estimation (planned, not yet run):**
- A three-cornered hat per wavenumber on matched 24 h windows: ORCA025, OSI455_single and the S2S_tinv 24 h 12–12 UTC bins, or S2S_inv (delivery TBC; a 00–00 bin would add a 12 h offset against OSI455). With three datasets whose errors are mutually independent, the three pairwise cross-spectra separate each one's noise spectrum. Effective resolution is then the wavelength where a product's signal-to-noise ratio falls to 1.
  - OSI455_single and S2S_tinv (or S2S_inv) are both AMSR2 with CMCC tracking, so their errors are partly correlated. That inflates their apparent coherence, which the standard hat assumes away, so the hat must model that correlation (decided 2026-12-11); S2S triplet closure (§6), the S2S_tinv posterior σ and the S2S_inv stated uncertainty (TBC) give independent checks on S2S noise.
  - Raw S2S pairs and the S2S_tinv 12 h values are not used in the hat: no other product has matching windows. The S2S_tinv 24 h bins (12–12 UTC) are.
  - OSI455_merged contains OSI455_single, so the two are never used as an independent pair.
- Spectral roll-off of each product against its implied white-noise level (§6), per flag class.
- The 137.5 km tracking disk and the neighbour QC (DIGEST, consequence 2) put a physical floor on OSI455's effective resolution of order 140–280 km (one to two window widths, where a disk filter's response falls to about half). The re-estimate should be consistent with that floor.

Observations against your rule of thumb (4–8Δx):
- The rule holds for the models.
- ORCA025 is no better resolved than ORCA05 above ~90 km. This is consistent with the ERA5 (0.25°) forcing setting the smallest forced scales. If so, the hierarchy gains little from refinement beyond ORCA05 in the forced part of the field. That is a result worth testing, not just a pipeline detail.
- **For daily OSI455, narrow-band coherence with S2S falls below 0.5 at about 350–400 km wavelength.** This bounds the shared signal; it is not an observational limit, and it no longer sets the finest comparison scale. The ladder starts at the native grids (D1), and significance at each rung comes from the noise floor (§6). Cell-wise vorticity at L = 150 km still correlates at r = 0.81 with ORCA025 (§6), because ζ at L integrates wavelengths of a few L.
- At 150–300 km, OSI455 carries 3–5× more power than ORCA025 but no coherence with it. Its small-scale variance is mostly retrieval error.
- For 44–72 h pairs, raw S2S small-scale power falls below the model's (ratio 0.6–0.9), yet coherence stays near zero. At those scales the model and observations disagree in phase, beyond what noise explains. This is a candidate finding for F1, not a pipeline artefact; model–model coherence on the same pipeline is 0.96. These durations are outside the raw S2S input (3–24 h); the finding is to be re-checked on the S2S_tinv 24 h average (and on S2S_inv).

## 6. Noise floors

Vorticity noise (1σ, s⁻¹) from Monte Carlo through route O, for 24 h displacement noise of 2.6 km (the OSI455 median stated σ):

| L (km) | white | correlated, L_c = 75 km | correlated, L_c = 150 km |
|---|---|---|---|
| 75 | 5.7e-7 | 3.5e-7 | 1.9e-7 |
| 150 | 1.4e-7 | 2.2e-7 | 1.6e-7 |
| 225 | 6.3e-8 | 1.4e-7 | 1.3e-7 |
| 300 | 3.4e-8 | 9.0e-8 | 1.1e-7 |
| 450 | 1.6e-8 | 4.4e-8 | 6.7e-8 |
| 600 | 0.9e-8 | 2.6e-8 | 4.1e-8 |

Divergence noise is the same. The white case matches the analytic √2 σ_u /(n L) for an n × n block, with σ_u = σ_d/T.

- **The OSI455 errors are not white at the stated σ.** At 150–300 km the observed velocity spectrum is 2–6× *below* the white-noise spectrum implied by `uncert_dX_and_dY`. The stated errors must therefore be spatially correlated (overlapping CMCC windows and neighbour filtering), or overstated at small scales. The incoherent excess over the model implies about 1 km/day white-equivalent at 150 km. Correlation slows the fall of the noise floor with L: at L = 225–300 km the floor is 2–3× the white value.
- **Signal at L** (July, daily, OSI455 flags {20, 30} against ORCA025, Eulerian 12–12 UTC, route B and route O):

  | L (km) | cells | ζ rms OSI455 | ζ rms ORCA025 | r | share \|ζ_OSI\| > 2σ, white | share, corr. 150 km |
  |---|---|---|---|---|---|---|
  | 75 | 44 912 | 7.1e-7 | 6.6e-7 | 0.55 | 11% | 50% |
  | 150 | 8 293 | 5.0e-7 | 5.0e-7 | 0.81 | 51% | 47% |
  | 225 | 2 595 | 4.3e-7 | 4.3e-7 | 0.90 | 74% | 49% |
  | 300 | 1 044 | 3.8e-7 | 3.7e-7 | 0.94 | 84% | 52% |

  Vorticity at L is dominated by wavelengths of a few L. This is why the cell-wise correlation is high even where the narrow-band velocity coherence in §5 is low. The model already matches the observed rms closely at these scales, so the free-drift null (§8) is the test that decides whether this is ice-dynamics skill or forcing skill.
- **Raw S2S node σ (decided 2026-12-11, interim):** the triplet-closure residual d_AC − (d_AB + d_BC) gives a per-vector matching σ of 0.46 km (robust) to 0.71 km (rms). Geolocation errors cancel in the closure, so this is a lower bound. Buoy validation gives the total: SH RMSE 1.4–1.6 km at 24 h, about 0.5 km at 100 min and about 2 km at 52 h (L21 Fig. 5). Each pair gets **σ_d(T), interpolated from the L21 RMSE-versus-duration curve** at its own duration, labelled interim until the RO1 covariances arrive (B3). Because displacement error grows more slowly than T, velocity noise rises towards the short end of the 0–24 h input (about 2–3× the 24 h value near 6 h, and steeply below 3 h: about 0.5 km over 100 min). **Step 1 (2026-12-11):** the interim curve is read by eye off L21 Fig. 5b, SH, mean of the dX and dY half-widths, with the 24 h point from L21 Table 2 (`config.S2S_SIGMA_D_CURVE`; about ±0.3 km reading error). Triplet closure over 15–29 Jul gives a flag-0 leg σ of 0.37 (robust) to 0.61 (rms) km, matching error only. Flag factors on σ_d (verification 15): flag 13 about 4–8; flag 17 about 1.4–2.7 (it never occurs on a single leg alone, so its factor is not separable from correlated errors). **Decided 2026-12-11: factor 7 for flag 13 and 2 for flag 17** (`config.S2S_SIGMA_FLAG_FACTOR`); for comparison the OSI455 flag 21 and 20 ratios to flag 30 are 2.9 and 1.8.
- **Per-swath term (raw S2S):** pairs that share a swath share its geolocation error. The rigid along-track part largely cancels in a pair tensor (§2), but the residual is correlated across every pair that uses the swath. It enters the pair-tensor σ_i and the Monte Carlo as a correlated per-swath term, alongside the independent node noise (D2, raw S2S geolocation bias).
- **S2S_tinv:** σ_i for each pair tensor is the node σ_d(T)/T pushed through the inset-polygon operator (D4), plus the per-swath term. The inversion returns a posterior σ per cell and bin. The Monte Carlo (C5) repeats the whole chain: node noise per pair plus the per-swath term, through the operator and the inversion, 200 draws. Neighbouring bins share pairs, so S2S_tinv errors are correlated in time (12 h bins especially); that matters for the 12 h–24 h comparison, for any day-to-day series and for the effective number of independent values in significance tests.
- **S2S_inv:** σ to come from its inversion (TBC, §2); the same temporal correlation applies.
- **OSI455 σ handling (decided 2026-12-09).** Shared procedure for both streams:
  - σ_d is taken from the file. It is a validation look-up by sensor, flag and season, a typical noise level rather than a per-vector or cell-specific error, and results say so.
  - Converted to velocity as σ_u = σ_d / T, then propagated by the correlated-error Monte Carlo (200 draws, L_c bracketed at 75 and 150 km) through the cell-corner tensor and the aggregation ladder. Per-cell σ_X, significance at 2σ under the more conservative bracket, noise-bias correction of squared quantities (below). The model counts as noise-free. RO1 covariances (B3) replace the look-up σ and the bracket when they arrive.
  - Flags 20, 21 and 30 for both streams in the main set, each with its own σ (flag 21: single 8.3 km, merged median 7.6 km); {20, 30} as a sensitivity run; interpolated (22) and wind-filled (23–25) vectors excluded (D5). Flag 21's larger error enters the Monte Carlo through its σ, so it widens the error bars and feeds the noise-bias correction rather than being read as signal.
  - **OSI455_merged:** σ from the merge formula, 1.5·(Σσ⁻²)^−½ (median ~2.6 km), with T = 24 h. The timing error is already inside σ through the σ¹² correction, so the ±3 h window shift (D2) is reported separately and not added to σ, to avoid counting timing twice. The merge ignores error correlation between neighbours and between sensors: the L_c bracket covers the spatial part, and the 1.5 factor partly offsets the rest.
  - **OSI455_single:** σ = 2.9 / 5.3 / 8.3 km for flags 30 / 20 / 21 (Apr–Sep), as stored in the files (ATBD Table 3 gives 2.8 km for flag 30; §2); October ramps up to a median of 8.6 km; 1 Nov carries 100 km and is excluded. No timing term, because t0/t1 are true times matched exactly by the model parcel. σ_u uses each vector's own T, which changes velocity noise by about ±10% over 21–27 h. Corner-window skew stays out of σ (D5).
  - **Merged and single are not differenced directly.** Single is one of merged's inputs (correlation 0.97, RMS difference 2.3 km per component), so their errors are strongly correlated. Each is compared against the model, and those results are compared.
  - **Noise drawn at the nodes, then interpolated (decided 2026-12-09):** each Monte Carlo draw perturbs the node vectors with their σ (and the L_c correlation), and the noisy displacements are interpolated to the inset vertices (D4). Inset vertices share nodes, so drawing independent noise per vertex would roughly double the gradient noise on a 15 km polygon. Gradient noise therefore varies with the polygon's position in the cell: lowest at the centre, up to about √2 higher near the edges. In multi-day chains the draw is repeated independently on each link (each day's file), so position error grows about as σ√n (roughly 6 km after 5 daily links for flag 30).
  - **Footprint is not σ.** The ~137.5 km tracking footprint is a representativeness difference, handled by the observation operator (D1), not by inflating σ.
  - OSI455_single and S2S_tinv (and S2S_inv) share sensor and retrieval method (AMSR2, CMCC), so their errors are partly correlated (decided 2026-12-11). Each is compared with the model first; their agreement with each other is not independent confirmation, and the correlation is handled in the three-cornered hat (§5, C7).
- **Per duration class:** the noise floor scales with 1/T, so it is computed separately for each window class: ~24 h (OSI455_merged, OSI455_single, the S2S_tinv 24 h bins; S2S_inv if delivered as 24 h) and the S2S_tinv 12 h values; S2S_tinv σ is the inversion's posterior.

**Recommendation:** propagate a correlated-error Monte Carlo with σ from the product and L_c bracketed at 75 and 150 km (decided 2026-12-09: the bracket stays until the RO1 covariances arrive, B3; §11). Report significance under the more conservative case. When RO1 covariances arrive (B3), they replace the bracket.

**Per rung and per product route.** The Monte Carlo runs through each product's own route: native-cell tensor (inset polygon, D4), for S2S_tinv the inversion, then tensor aggregation. It gives a noise floor at every rung, including the native 62.5 km (S2S_tinv) and 75 km (OSI455; S2S_inv if its grid is confirmed) rungs. Noise is applied to the observed end positions, and to the start positions too where the product's start points are themselves retrieved (raw S2S swath geolocation, through the per-swath term). The L = 75 rows above approximate the OSI455 native rung, where noise is largest (~11–50% of cells above 2σ).

The floor serves two purposes:
- **Significance:** a cell differs significantly where |X_obs − X_model| > 2σ_X.
- **Noise-bias correction:** squared quantities are biased upward by noise, so E[X̂²] = X² + σ_X². Variances, rms and Okubo–Weiss terms are corrected by subtracting the Monte Carlo noise variance. Magnitudes (total deformation, |ζ|) are corrected statistically, on the squared quantity before the root, and never cell by cell. The correction is largest at the native rungs.

## 7. Decisions

### D1. Spatial coarsening and comparison scale

**Revised 2026-11-16. Scale is defined by box size.** This replaces the earlier recommendation of a primary L = 225 km with 150 km as the finest admissible scale.

**Physical vectors.** Every observed vector is a physical start and end point on the Earth (OSI455 node → node + `dX`/`dY`, inverse-projected, since the single-sensor `lat1`/`lon1` are inconsistent (§2); raw S2S start node → inverse-projected end; S2S_inv as delivered, position convention TBC). A Lagrangian vector is exactly this, so D1 carries over unchanged into the Lagrangian standard (D2). No product's map projection enters the result (D3).

**Native grids, never resampled.** Each satellite product stays on its own grid: OSI455_merged and OSI455_single on 75 km EASE2, raw S2S and S2S_tinv on 62.5 km polar stereographic (S2S_tinv inverts on the raw S2S cells), S2S_inv on its delivered grid (TBC).

**Model at the product's nodes, as parcels.** Each ORCA member is sampled at each product's native nodes, separately for each product. The model therefore exists once per product grid, not on one shared base grid.
- Sampling means seeding a model parcel at each observed start position and start time and advecting it to the end time (D2). The model velocity is interpolated to the parcel position on the native C-grid (Parcels `cgrid_velocity`, D2), not averaged to T first; displacements are rotated into the polar frame afterwards (D3). A parcel that enters a cell with a land face (`umask` or `vmask` = 0) at any step is masked (D5), so no result depends on interpolation next to the coast.
- **Aliasing caveat:** point-sampling ORCA025 or ORCA05 at 62.5–75 km folds the model's sub-node variance into the native rung. The observations, by contrast, are smoothed by the tracking window. This inflates the model's native-rung variance ratio. ORCA2 (~94 km) is the opposite case: sampling at 62.5 km interpolates it, and it is flagged as resolution-limited.
- **Observation operator (decided 2026-12-09: applied on the fine-resolution model rungs, §11):** seed many parcels across the CMCC tracking window at each OSI455 node (a 137.5 km disk, or a 62.5 km square for flag 20; ATBD §3.2) and average their displacements. Model and observation then share the retrieval's spatial filter, and the filter follows the ice as the tracked block does. This option directly controls the aliasing above. For raw S2S, and therefore S2S_tinv, it cannot be matched, because the image pixel size, and hence window size, is undocumented (L21 §2.3). The aliasing caveat above therefore applies to S2S_tinv at the 62.5 km native rung (decided 2026-12-11): the model pair tensors come from point-sampled corners, the observed ones from an undocumented tracking window. For S2S_inv it depends on the footprint the author reports (TBC).
- **Footprint vs grid spacing** is considered separately for every product and member: a shared grid does not mean a shared footprint (S2S_inv on the OSI455 grid would still have its own footprint).

**The scale ladder.**

| Rung | Cells | Products | Comparisons |
|---|---|---|---|
| Native 62.5 km | raw S2S dual cells (fixed) | S2S_tinv (12 h and 24 h bins) | model through the identical inversion vs S2S_tinv (primary); the model's true bin-mean tensors vs S2S_tinv (inversion-filter diagnostic); null vs S2S_tinv (deferred) |
| Native 75 km | OSI455 dual cells | OSI455_merged, OSI455_single; S2S_inv if its grid is confirmed as 75 km EASE2 (TBC) | model vs each product, null vs each product; product vs product on identical nodes if S2S_inv shares the grid |
| 150 / 225 / 300 km | EASE2 boxes of 2 × 2 / 3 × 3 / 4 × 4 OSI455 cells | all | the above, plus product vs product |
| 450 / 600 km (run; keep or drop once results are in, §11) | 6 × 6 / 8 × 8 | all | as above |

- The two native rungs are separate scales and are never compared with each other directly.
- Coarser rungs use the same EASE2 boxes for every product and model, so all datasets meet on identical cells.
- **Aggregate the tensor, never magnitudes** (D4). Box values are area-weighted means of the native-cell tensors, using the **midpoint-geometry areas** of the moving cells (D4). A cell belongs to a box by its start position (ice moves ~10 km/day against boxes of ≥ 150 km). For OSI455, the cells tile the boxes exactly. S2S cells (and S2S_inv cells, if its grid differs from EASE2) do not tile EASE2 boxes, so they enter with fractional-overlap weights: start-time overlap fraction × midpoint area. S2S_tinv values belong to fixed cells, so they are aggregated per bin with the fixed-cell area × fractional overlap.
- **Coverage:** a box is kept if the valid native-cell area reaches **50%** (decided 2026-12-09 for now, to be revisited once results are in; §11). At the even rungs (150, 300, 450, 600 km) an OSI455 box with exactly half its cells valid sits on the threshold and is kept; OSI455 cell quads use the exact EASE2 grid coordinates so that tie is not decided by round-off (step 2, 2026-12-14). For product vs product, the threshold applies to the joint mask (D5).
- **Resolution-limited flag:** every member is run at every rung. Results below a member's effective resolution are flagged, not dropped: ORCA1 below 150 km, ORCA2 below 300 km (§5).
- Since the hierarchy comparison below the observational noise floor is model against model, it needs no observations.

### D2. Temporal matching

**Decided 2026-11-30: Lagrangian per node, for every product.** Each observed vector defines a start position, a start time t0 and an end time t1. A model parcel is seeded at the observed start position at t0 and advected to t1 through the 3 h mean velocities. Each 3 h mean is held constant over its own record (RK4 within records; trajectory engine below). The comparison quantity is the **mean velocity over the window**, u = (x1 − x0)/(t1 − t0), for both observation and model. It is labelled at the window midpoint in time and placed at the midpoint position (midpoint geometry, D4). Observed positions and times drive the seeding; observed velocities enter only at the comparison. Observed vectors are measured Lagrangian displacements and are used as given: parcels are simulated only in the model.

**Trajectory engine (decided 2026-11-30): Parcels 3.1.4**, chosen for scientific robustness over Parcels 4.0 and OpenDrift. Its curvilinear C-grid velocity interpolation is the published and validated scheme (Delandmeter & van Sebille 2019); 4.0 reimplements the grid layer and is not yet independently validated, and OpenDrift has no native NEMO reader, so it would need velocities averaged to T and rotated first. Settings:
- `FieldSet.from_nemo` on native `sivelu`/`sivelv` with the F-point coordinates (`glamf`/`gphif`), so velocities use `cgrid_velocity` and there is no flow through coastal faces; `siconc` and other tracers use `cgrid_tracer`.
- Zonal periodicity through a Parcels periodic halo, after the ORCA duplicate columns are removed (`interior_cols` for ORCA05).
- Missing ice velocities set to 0; such parcels are caught by the `siconc` path test (D5).
- **RK4**, with a fixed step that divides 3 h exactly (e.g. 15 min), aligned to the record boundaries, so no RK step straddles the velocity jump between records.
- Each 3 h mean held constant over its record by placing two copies on the time axis, at the record start and just before its end; Parcels' linear time interpolation then reproduces a step function.
- The final step of each parcel is shortened so it lands exactly on its own t1, not interpolated afterwards.

| Stream | Window used | Notes |
|---|---|---|
| OSI455_merged | treated as an exact 24 h product: 12:00 → 12:00 UTC for every vector (decided 2026-12-09) | The merged product blends sensors that observe at different times (about 8–16 UTC), so its acquisition times are ambiguous by definition; the timing error is folded into σ (§6). This caveat cannot be removed, so it is quantified: model parcels re-run with windows shifted by ±3 h, plus the timing-cost diagnostic (merged and single each against the model). Caveat wording: "Merged acquisition times are ambiguous by definition; the effect is bounded by the ±3 h shift test and the merged–single comparison." Storm case studies (H3) report the shift sensitivity explicitly. |
| OSI455_single | true per-pixel `t0`/`t1` | Window length: 5th–95th percentile 21.9–26.4 h; 99% 19.8–28.4 h; full range 11.9–38.2 h (§2). No window-length mask inside the main distribution: each corner's parcel runs over exactly that corner's window and both velocities are normalised by the same T, so window length is not an error in the difference. Only vectors outside 18–30 h are excluded (about 20 of 386 023 in 2019). Cells with corner-window skew > 3 h carry a seam flag used in masking (D5). Results are reported with the window-length PDF (`plots/single_sensor_window_pdf.html`), optionally split by window length (< 23, 23–25, > 25 h) where a result looks sensitive to it. Merged vs single (each against the model) measures the cost of the nominal timing. |
| S2S_inv | hourly velocities from a 48 h inversion (author's presentation, §2); delivery as hourly fields or 24 h bins TBC | If delivered as 24 h bins, the mean velocity over the bin is compared directly: the parcel is seeded at the vector's start position at bin start, or, if positions are bin midpoints (TBC), at the midpoint and advected 12 h forward and 12 h back. If hourly, its treatment follows S2S_tinv's (fixed-point unknowns unless M is Lagrangian, TBC). An inverted value is a regularised least-squares estimate, not one tracked trajectory, so its temporal response depends on J_constr (TBC). |
| S2S_tinv | 12 h bins (00 and 12 UTC) and 24 h bins (12–12 UTC), two inversions, aligned to the model's 3 h records | **Lagrangian within each pair, fixed-cell (Eulerian) across pairs** (decided 2026-12-11). Each pair tensor is a Lagrangian window mean on the moving inset polygon at midpoint geometry (D4); the unknowns are the tensors of the fixed 62.5 km cell per bin, and each pair constrains the bins it overlaps, weighted by its time overlap. Model counterpart (primary): model pair tensors from parcels seeded at the S2S pair nodes and times, put through the identical inversion. Diagnostic: the model's true bin-mean tensors, i.e. the fixed-cell tensor of the bin-mean velocities at the cell corners (stationary parcels, as for the Eulerian diagnostic), which shows the inversion's own temporal filter. |
| Raw S2S pairs (input to S2S_tinv) | true swath times, 0–24 h pairs | Pairs over 24 h are excluded (§2). A pair spans one to nine 3 h model records; partly covered records are handled exactly by the constant-within-record integration. The per-pair model–observation comparison is a diagnostic only. |

**Duration classes.** Magnitudes of Lagrangian window-mean quantities depend on window length, so classes are never pooled. The ~24 h class holds OSI455_merged, OSI455_single and the S2S_tinv 24 h 12–12 UTC bins (and S2S_inv if delivered as 24 h bins; 00–00 bins would add a 12 h offset), so product-vs-product comparisons among them are matched in window. The S2S_tinv 24 h bins are fixed-cell while the OSI455 tensors follow the ice; at 150 km and coarser the Lagrangian–Eulerian ζ difference is about 3% or less (table below), and it is reported. The S2S_tinv 12 h values form their own class: compared with the model and with the S2S_tinv 24 h bins (two 12 h bins average to one 24 h bin; any difference from the directly inverted 24 h value is the inversion's doing), and against OSI455 only as a time-scaling result, never as agreement.

**Raw S2S geolocation bias.** The duration- and geometry-dependent geolocation bias stays a term in the uncertainty budget, not a reason to exclude pairs. It is estimated from triplets: in a triplet A→B→C where A and C fly in the same direction and B in the opposite one, the mean of d_AB − d_BC over many triplets is about 2 × (e_B − e_A), the along-track offset between ascending and descending passes. It is propagated through the Monte Carlo as a correlated (whole-swath) error, alongside the random matching error from triplet closure (§6). L21 (§4.5, Fig. 8) ties the ~12 and ~36 h separations to near-opposite headings, where an along-track offset gives the largest drift error; the ~12 h pairs fall inside the 0–24 h input. The relative heading of the 0–24 h pairs at each latitude is checked from the swath geometry before the bias model is fixed. In S2S_tinv the rigid part largely cancels in the pair tensors; the residual enters as the per-swath term (§6).

**Inertial motion (hypothesis to test, not a reason to exclude).** The inertial period at 65°S is ~13.2 h. S2S_tinv cannot resolve it as a series: step 0 showed two overpass clusters per day, about 13 h apart, so the 12 h bins sit near the inertial period and only the 0–24 h pairs sample it at different phases (pairs near ~13 h average over roughly one cycle), whereas the model's ocean forcing (GLORYS) is daily, linearly interpolated (tech ref), and so carries no ocean inertial currents. A per-pair model–observation misfit that varies with pair duration would be consistent with this, as would a model–S2S_tinv misfit larger in the 12 h bins than in the 24 h bins. **The test is sensitive to the S2S_tinv constraint strength:** temporal smoothing tuned on the model, which has no inertial currents, could suppress real inertial signal (§8).

**Eulerian diagnostic.** Option (a), the overlap-weighted Eulerian mean of the 3 h records over each window at the fixed node, is kept as a diagnostic. Measured against Lagrangian for daily OSI455 windows (ORCA025, July, prototype RK2 through the 3 h means, then box-averaged):

| L (km) | velocity difference | ζ difference | ζ rms |
|---|---|---|---|
| 75 | 0.49 km/day | 6.9e-8 (10%) | 7.0e-7 |
| 150 | 0.32 km/day | 1.6e-8 (3%) | 5.4e-7 |
| 225 | 0.27 km/day | 9e-9 (2%) | 4.6e-7 |
| 300 | 0.23 km/day | 6e-9 (1.5%) | 3.9e-7 |

At L ≥ 150 km the difference is about 10× below the noise floor for daily windows. It grows roughly as T², so it matters most for chained trajectories (§8). These numbers come from a scratchpad prototype (RK2 with a regular-grid interpolator on T-point velocities) and are to be re-run with the Parcels set-up. In production the Eulerian diagnostic samples the same Parcels fields with stationary parcels, so that the Lagrangian–Eulerian difference contains no interpolation difference.

**Where Lagrangian methods do not apply.** These stay Eulerian, or are Eulerian fields sampled along the parcel paths:

| Analysis | Treatment | Reason |
|---|---|---|
| Sea-ice concentration and thickness; concentration-based masks (`siconc > 0.15`) | Eulerian fields, sampled at parcel positions when tested along a path (D5) | State variables, not motion; concentration change has an Eulerian budget |
| Eq. 1 partition (ROADMAP I) | Eulerian | Advective and non-advective terms of a fixed-cell budget |
| `beta_evp` coverage and convergence stratification (F4, F6) | Eulerian, sampled along paths for stratification | Solver diagnostic on the model grid |
| Internal stress, air–ice and ocean–ice stress curls, ocean-current vorticity (F2, F3) | Eulerian, sampled along paths for attribution | Forcing and stress fields are defined on the model grid |
| Native C-grid operators, model-only hierarchy work, the `icediv`/`iceshe` check (D6, F0) | Eulerian | Model against model on its own grid; no observed windows |
| Storm detection and tracking (H1) | Eulerian | Atmospheric fields |
| Snapshot (instantaneous) kinematics | Eulerian diagnostic only | No window to follow |

### D3. Vector frame

Options: (a) east/north; (b) EASE2 x/y projected components; (c) the **polar grid frame**: the orthonormal physical basis aligned with the south-polar x/y axes, i.e. east/north rotated by the longitude.

- **Recommendation: (c), in physical units (m s⁻¹ or m).**
- It is a single smooth basis for averaging over boxes. Option (a) rotates 10° across a 300 km box at 75°S.
- It shares its orientation with both satellite grids.
- The rotation is exactly the longitude. The convergence angle you were worried about is only singular at the pole, which carries no ice in the Southern Hemisphere.
- Observation vectors are rebuilt from the start and end positions (end points by inverse projection of node + `dX`/`dY` for OSI455 and node + `driftX`/`driftY` for S2S), never from the projected lengths directly, because of the anisotropic LAEA error in §2.
- Model: Parcels interpolates the native U/V on the C-grid and rotates i/j to east/north internally (D2). Model displacements are then expressed in the polar frame like the observations. Averaging U/V to T and projecting onto the local i/j axis vectors from `domain_cfg` (verified in §4) remains the route for the Eulerian C-grid diagnostics.
- For moving cells, the frame is taken at the cell's midpoint centre. The extra rotation over a window is negligible, and the frame-invariant quantities are unaffected.

### D4. Operator: inset-polygon tensor, then tensor aggregation

**Agreed:** one chain and one operator, applied identically to every dataset (each product and each member sampled at that product's nodes).

**Native operator (Lagrangian).** The cells are the dual quads formed by 2 × 2 adjacent native nodes (75 km for OSI455, 62.5 km for each raw S2S pair, the input to S2S_tinv; S2S_inv TBC). Each corner is a parcel (observed or model) with start and end positions. The tensor on each cell comes from the corner mean velocities (D2), placed at the **midpoint positions** (x0 + x1)/2, via Green's theorem on the sphere:
- each cell is projected gnomonically onto its own tangent plane;
- each corner vector is projected into the centre frame;
- the line integrals use trapezoidal edges.

**Inset polygon (decided 2026-12-09), one operator for single-day comparison and multi-day chains.** The polygon whose tensor is taken is not the cell's corner quad but a square inset at 0.40–0.60 of each cell in node-index space (side 15 km at 75 km spacing). Its four vertices take their start and end positions, velocities and times by bilinear interpolation from the cell's four node vectors (observed or model alike), and Green's theorem is applied to it at midpoint geometry as below.
- **First window:** the inset tensor equals the corner-quad tensor to machine precision (rms difference 10⁻¹³–10⁻¹² of the signal, 16 days of real deformed cells; verification 12), because both return the mean gradient of the bilinear interpolant. Observed vectors are still used exactly as given at the nodes.
- **Why inset:** in multi-day chains (§8) the polygon has drifted off the grid by the second link. A corner-sized polygon then averages the interpolated field over ~75 km across up to four new cells, an extra filter that lowers variance by 10–17% relative to the native cells; the inset keeps the native-cell statistics (within 2%). It also keeps vertices away from the edge of the valid area, cutting chain loss from 25% to 6% per link (OSI455_single; 18% to 3% merged; verification 12, rerun in step 2).
- **Scale:** the effective scale is the node spacing (75 km OSI455, 62.5 km S2S_tinv), not the inset polygon's √A, which is recorded only as a deformation diagnostic.

Every velocity-gradient component (divergence, vorticity, shear and stretching strain) is a boundary integral, so it returns the full tensor (∮u n dl), not just ζ and divergence, as a window mean following the ice. It works unchanged on triangles, so it also serves the parcel triangles (G6) and buoy arrays (K2).
- **Midpoint geometry** makes the cell-mean gradient second-order accurate in time; start-position geometry would bias it by the deformation over the window.
- **Divergence check:** the polygon area change gives the window-mean divergence exactly, δ = ln(A1/A0)/T, as an independent check on the Green's-theorem δ.
- Every quantity is a mean over the window following the ice, so its magnitude depends on window length; duration classes are not pooled (D2).

**Coarser scales come from aggregating the tensor.** A box value is the area-weighted mean of the native-cell tensors inside it, weighted by the parent cell's midpoint area (not the inset polygon's), with fractional weights for S2S_tinv (D1). In multi-day chains the weight is the parent-cell area scaled by the polygon's tracked area change, and a box value becomes an area-weighted sample of drifted polygons rather than a boundary integral. For contiguous, fully valid OSI455 cells, neighbouring cells share their midpoint vertices, so the interior edge integrals cancel. In the first window, where inset and corner tensors are identical, the aggregate then equals Green's theorem on the box boundary at midpoint geometry, up to the small per-cell tangent-plane differences; §11 checks this. Velocities are never averaged first, and magnitudes are never averaged.

**S2S_tinv (decided 2026-12-11):** the operator is applied to each raw S2S pair, observed and model alike; the pair tensors go into the inversion (§8, §9), and only the inverted fixed-cell tensors are aggregated.

**Derived quantities**, computed at each scale from the aggregated tensor ∇u = [[u_x, u_y], [v_x, v_y]] in the cell-centre polar frame:

| Quantity | Definition | Frame-invariant |
|---|---|---|
| Vorticity ζ | v_x − u_y | yes |
| Divergence δ | u_x + v_y | yes |
| Normal strain (tension) σ_n | u_x − v_y | no |
| Shear strain σ_s | u_y + v_x | no |
| Total deformation D | √(σ_n² + σ_s²); maximum shear = D/2 | yes |
| Okubo–Weiss W | σ_n² + σ_s² − ζ² (W < 0 means rotation dominates) | yes |

- σ_n and σ_s are reported in the polar frame (D3). That frame is common to every product, so components can still be compared, but only invariants enter scale-dependence statements.
- ζ and deformation are therefore derived from the same tensor at the same scale, which keeps them consistent with each other.
- Squared quantities (D², W, variances) are corrected for noise bias at each scale (§6).

The native C-grid operators stay for D6 and for the model-only hierarchy work. Do not use `vorticity_t` at coastal T cells.

### D5. Masking

**Revised 2026-11-30; time thresholds revised 2026-12-09.** Masking at the coastline and in open ocean is required for a valid tensor and is decided. Time-threshold handling is decided for OSI455_merged, OSI455_single and raw S2S (below); for S2S_inv it is open (§11).

**Required: one shared mask, coast and open ocean.** Model and observation are compared only where both are valid. A native cell enters only if all four corner nodes pass every test below, for the model *and* the product. A box at a coarser rung inherits the valid native-cell area and applies the coverage threshold (D1). Product-vs-product boxes use the joint mask of both products and the model.

Node-level tests:
- **Observations (flags revised 2026-12-09):** OSI455_merged flags {20, 21, 30}, **April–September only**. OSI455_single flags {20, 21, 30}, April–October (October carries its ramped-up uncertainty, 1 Nov excluded), window length 18–30 h only. For both, {20, 30} is a sensitivity run, and the number of flag-21 corners per cell (and flag-21 links per chain, §8) is recorded as a covariate; 22 (interpolated) and 23–25 (wind-filled) are excluded.
  - Why 21 is in the main set (revised 2026-12-09): comparing products as delivered is an aim of the analysis, and dropping 21 removes about 5% of single-sensor vectors, clustered where deformation is high, biasing the comparison towards quiet ice and cutting chain survival. Flag 21 is not a checked-and-fixed vector but a lower-quality estimate with a validated σ (8.3 km vs 2.9 km for flag 30): it is re-solved within 10 km of the neighbour mean after the first pass failed or disagreed. In Apr–Sep 2019, 44% of single-sensor flag-21 vectors sit 9–10 km from their 8-neighbour mean (flag 30: median 2.2 km), i.e. at the edge of the re-optimisation window, and they cluster. A 9 km/day departure over 75 km is ~1.4×10⁻⁶ s⁻¹, about twice the observed ζ rms at 75 km, entering up to four cells. Its σ accounts for most of this (verification 11), so it is handled as noise with its own σ, plus the covariate and the {20, 30} sensitivity run. Excluding 21 would cost 12% of four-corner cells for single and 3.7% for merged.
  - Why 22 is excluded, not tagged: interpolation with 200 km Gaussian weights suppresses gradients by construction, and its σ is interpolated from neighbours (median 3.2 km), so it understates the error. Raw S2S (input to S2S_tinv): 0–24 h pairs; **flags {0, 13, 17} (decided 2026-12-11 after step 0)**. The files carry the meanings in the `flag` variable's `comments` attribute (there is no `flag_meanings`). Flag 13 (corrected with neighbours) is treated like OSI455 flag 21: included with a larger σ (7 × σ_d(T), from triplet closure, §6) and recorded as a covariate (flag-13 corners per pair tensor), with {0, 17} as the sensitivity run. Flag 17 (smaller pattern) is treated like OSI455 flag 20: in the main set as delivered, with σ = 2 × σ_d(T) (§6) and flag-17 corners per pair tensor recorded as a covariate. In July 2019, 1.7% of valid tensors have a flag-13 corner and 9.8% a flag-17 corner; flag 17 adds about 8% of the assessed area. Flags 10, 12 and 14 (rejected) and the undocumented flag 6 (0.01% of pixels) are excluded. Land, no ice, coast/MIZ (flag 5; SIC > 40% is already required, L21 §2.3), missing image and rejected vectors stay excluded. S2S_tinv values: a minimum number of pairs per value (or a posterior-σ limit) is set in step 4. S2S_inv: its own validity and coverage fields (TBC), with a minimum coverage per vector once its definition is known.
- **Model, along the whole path:** `siconc > 0.15` at the parcel position (an Eulerian field sampled along the path, D2) and no land face (`umask`/`vmask` = 0) on the cell containing the parcel, at every step from t0 to t1. A parcel that fails at any step invalidates every cell it is a corner of.
- **Coast:** the four-corner rule gives at least one cell of buffer from land, matching the coverage ≥ 0.9 criterion from the coastal test (§4). Removal of coastal artefacts is verified in §11.
- No pole hole is needed in the Southern Hemisphere. Swath edges are handled by the S2S flags.
- The model is sampled only at observation-valid nodes and windows.
- `beta_evp > 500` is carried as a coverage fraction per box and used for stratification, not for masking. In July, ORCA025 cells with β > 500 cover only 0.3% of the ice area, so masking them would change nothing; the misfit is instead stratified by β coverage for F4.

**Where gaps arise.** Dropping an observed vector leaves no gap in the field that moves the parcels: parcels are advected through the complete model 3 h velocities, and an observation supplies only the start position, t0 and t1. The gaps sit in the observed and matched tensor fields. They are amplified by the four-corner rule (one rejected node removes up to four cells) and then by the coverage threshold at coarser rungs. Gaps are not filled by interpolating observed vectors, because interpolation suppresses gradients. They are handled at aggregation through the valid-area fraction and the coverage threshold (D1). Spectral and scaling steps (C7, E1) need gap-aware estimators.

**Parcel loss in multi-day chains (decided 2026-12-09).** The operator is local and valid-cell counts reset each window, so a slowly falling parcel count does not bias the tensor by itself. The risk is loss that is not random: concentrated in high-deformation, coastal or seam zones and compounding over the 5-day lifetime (§8); at 2% node loss per day, about 34% of cells are lost by day 5; the measured OSI455_single rate is 6.3% of inset polygons per link (77% survive four links), against 25% for corner polygons; merged 2.8% (89%) (§11, verification 12, rerun in step 2 with the corrected end points). Handling:
- a fixed stencil, never recomputed from whichever parcels survive;
- valid cells reported per window, with polygon-quality failures as their own loss category (§8);
- a loss-bias check: model complete field against the model subset on the shared observation mask.

Expected effects of non-random loss on vorticity: the rotation-dominated share (W < 0) biased upward; tails and scaling exponents biased smoother; the coastal mean ζ shifted. Vorticity is more robust to loss than deformation.

**Time thresholds, OSI455 (decided 2026-12-09).**
- **Flags:** main set {20, 21, 30}; {20, 30} as a sensitivity run; 22–25 excluded (node-level tests above).
- **OSI455_single window length:** no mask inside the main distribution; only vectors outside 18–30 h (the isolated 12 h and 38 h outliers) are excluded (D2).
- **OSI455_single seam flag (decided 2026-12-09):** corner-window skew is measured per cell as the largest t0 or t1 difference across the four corners. Cells with skew > 3 h carry a seam flag, applied in the masking step alongside the 18–30 h window-length mask. Observed and model tensors share the same four windows, so skew blurs the time a tensor represents but does not bias the difference; the 3 h flag removes only the overpass-seam cells where the four windows come from different overpasses. No sensitivity run.
- **Corner-skew check (15–30 Jul 2019; verification 9):** OSI455_single (16 files, 25 063 four-corner cells, flags {20, 30}, 18–30 h): skew median 0.55 h, 90th percentile 2.1 h, 99th 3.1 h, maximum 5.0 h. Skew follows straight swath and overpass seams, because t0 is piecewise constant per overpass patch, so flagged cells cluster. Share lost at a 1 / 2 / 3 h cutoff: native cells 37 / 12 / 1.0%; 150 km boxes 51 / 17 / 0.8%; 225 km 67 / 26 / 1.9%; 300 km 74 / 27 / 1.3% (non-overlapping 2×2, 3×3 and 4×4 EASE2 blocks, coverage ≥ 0.75). Cutoffs of 1 or 2 h would remove whole regions; 3 h removes isolated seam cells.
- **OSI455_merged:** exact 24 h windows by definition and no per-pixel times, so corner-skew rules cannot apply. Its timing caveat is bounded by the ±3 h shift test and the merged–single comparison (D2).

**Raw S2S pairs (decided 2026-12-09; input widened to 3–24 h, then 0–24 h, on 2026-12-11).** Corner skew is negligible: maximum 0.007 h (about 25 s) over 1 824 files and 206 310 cells, 15–30 Jul 2019, because each file is one swath pair (measured on the 6–20 h files; the cause holds for every pair). The same 3 h seam flag is computed for consistency but removes nothing; no further time-threshold rule beyond the 0–24 h input range.

**Open: S2S_inv.** Its time-threshold rule depends on the delivered bins (TBC, §2); the 3 h seam flag applies if it carries per-pixel times.

## 8. Other components

- **Uncertainty (C5):** Monte Carlo of 200 draws per window with the correlated error model (§6), run through the native-cell tensor (inset polygon, D4) and the tensor aggregation, per product route, rung and duration class. Stored per cell as σ for each tensor component and derived quantity (ζ, δ, D, W), plus the noise variance used for bias correction. A cell is significant where |X_obs − X_model| > 2σ_X. σ_u = σ_d / T uses each vector's own T. Per-product σ handling for OSI455 is in §6. The ±3 h window shift (merged) is a sensitivity test and corner-window skew (single) a mask flag; neither is a σ term. S2S_tinv: node noise per pair (σ_d(T)) plus a per-swath correlated term, pushed through the operator and the inversion, 200 draws (§6).
- **S2S_tinv inversion (decided 2026-12-11; build step 4, `scripts/s2s_inversion.py`):**
  - Unknowns: the four tensor components of each fixed 62.5 km cell per bin, in two inversions: 12 h bins (00 and 12 UTC) and 24 h bins (12–12 UTC), aligned to the model's 3 h records (decided 2026-12-11 after step 0).
  - Observations: each raw S2S pair's window-mean tensor (inset polygon, D4) = Σ_b w_b T_b, where w_b is the fraction of the pair window that falls in bin b. The problem is linear.
  - Windows: overlapping 48 h windows, keeping the central 24 h of each. **To decide before step 4:** a pair longer than 12 h that overlaps the edge of the central 24 h extends beyond its 48 h window, so it must be cut or dropped there, which weakens the values near the edges of each central day. The alternatives are a single solve per cell over the whole period (small: 30 unknowns per tensor component per cell at 12 h for 15–29 Jul) or margins of at least 24 h (the longest pair) on each side.
  - Cost: J = J_obs (misfit weighted by σ_i, §6, including the per-swath term) + J_constr (temporal smoothness). Closed-form solution and posterior covariance.
  - Constraint strength, chosen from two tests together: (a) model recovery, inverting the model pair tensors and comparing with the model's true bin-mean tensors (D2); (b) observed normalised misfits of about 1. The model has no ocean inertial currents (GLORYS is daily), so tuning on (a) alone may over-smooth real sub-daily signal, including the ~13 h inertial signal (D2). A weaker-constraint run is reported alongside, and results state that the 12 h–24 h comparison is sensitive to this choice.
  - Checks: a synthetic tensor that changes in time; the model recovery test at 12 h and at 24 h.
  - Outputs: the 12 h and 24 h fields, posterior σ, and pairs per value. The identical inversion is applied to the model pair tensors.
- **Free-drift null (adopted 2026-12-09; ROADMAP C8):** uses Marc de Vos's sea ice model; deferred in the initial analysis phase (§11). Details are to be specified when diagnosis of results starts; the sub-bullets below are the earlier placeholder outline (u = α R(θ) U₁₀, advected as parcels like any member), kept until then.
  - Wind direction comes from `utau_oce`/`vtau_oce` (i/j, absolute wind direction) and speed from `wspd` in each member's `_sbcwind`. That is ERA5 on the model grid, so no new data are needed.
  - α and θ are fitted by complex regression against OSI455 nominal vectors in a training month (not July) or taken from the literature (α ≈ 2%, θ ≈ 20–30° to the left in the Southern Hemisphere).
  - The null runs through the same pipeline, at native ORCA025 resolution.
  - Optional variant: add the GLORYS surface current. That needs the ocean forcing files, so tell me whether they are held.
- **Comparison matrix (every rung):**
  - each ORCA member against each product;
  - product against product, at 150 km and coarser, on the joint mask, and only within a matched duration class (the ~24 h class: OSI455_merged, OSI455_single, the S2S_tinv 24 h bins, S2S_inv if 24 h); at the native 75 km rung too if S2S_inv shares the OSI455 grid (TBC). S2S_tinv and OSI455_single share sensor and tracking, so their agreement is not independent confirmation (§6);
  - S2S_tinv 12 h and 24 h, each against the model put through the identical inversion (primary) and against the model's true bin-mean tensors (inversion-filter diagnostic, D2); S2S_tinv 12 h against S2S_tinv 24 h; the 12 h values against OSI455 only as a time-scaling result, not as agreement; the per-pair raw S2S comparison as a diagnostic only;
  - the free-drift null against each product, as the baseline.
- **Skill:**
  - **Pattern agreement (correlation) and amplitude agreement (noise-corrected variance ratio) are reported separately**, never merged into one score;
  - point by point: RMS and the significant-misfit fraction at matched windows;
  - statistical: PDFs of ζ, D, W and |ζ|/D; rms against box size (E1); and the rotation-dominated fraction (W < 0);
  - each reported per rung, member and product, with the null alongside, and with resolution-limited results flagged (D1).
- **Multi-day Lagrangian comparison (decided 2026-12-09; ROADMAP G1, G2).**
  - **Design:** a 5-day parcel lifetime, with a new cohort seeded every day. Cohorts overlap and are correlated, so significance uses a block bootstrap over cohorts. A full-lifetime population analysis is one further analysis, not the primary one. OSI455_merged is one analysis set, not the primary one: handling the single-sensor and S2S timing is a core aim of the project, not something to sidestep. Raw S2S pairs are not chained. **S2S_tinv (decided 2026-12-11), both in order:** first a fixed-cell 12 h tensor time series over 5 days (an Eulerian diagnostic); then a node-displacement inversion (the same solver, two velocity components per node) to give node displacements that can be chained. S2S_inv is chained once held.
  - **Primary method, tracked Lagrangian polygons:** one 0.40–0.60 inset polygon per valid native cell (D4), with per-vertex link times. Coarser rungs aggregate the surviving polygons' tensors with the coverage threshold (D1, D4); boundary rings at rung size are not used, because their corner-like vertices would be lost at the corner-polygon rate. √A is recorded as a deformation diagnostic; the scale label stays the node spacing.
  - **Observed chain, day n+1 onward:** each link is one discrete step from that day's file, x_k(n+1) = x_k(n) + d*, where the displacement d* and the times t0*, t1* are interpolated bilinearly at the off-grid vertex from the four surrounding nodes.
    - This is interpolation, not extrapolation: if any of the four nodes fails the main set (flags {20, 21, 30}, D5 mask, 18–30 h, seam flag), the chain ends. Flag-21 links per chain are recorded.
    - No RK4 sub-stepping through the daily observed field (that would integrate a net displacement twice), and no time interpolation between files.
    - Plain numpy/scipy in the EASE2 polar frame, not Parcels.
    - Noise is drawn at the day's nodes and interpolated to the vertices on each link (§6).
  - **Per link:** the Green's-theorem tensor on the deformed polygon at midpoint geometry (D4); corner skew, timing gap δ and area A are recorded. A polygon-quality check (self-intersection or extreme distortion) ends the polygon and is reported as its own loss category (D5).
  - **Model side, Parcels, two variants, both run, through the same bilinear operator as the observations** (otherwise model parcels at 15 km polygons would resolve sub-node model dynamics the observations cannot):
    - free-running twins: model parcels at the cell corners, seeded once at day 0 and never reset (they are lost only at the coast); the inset vertex positions and velocities are interpolated from them and sampled at each vertex's t0*/t1*. They measure cumulative skill including position drift;
    - re-anchored twins: on each link, the model displacements from parcels released at that day's product nodes at their t0 and stopped at t1 (the daily single-window release, C3) are interpolated to the observed vertex positions. They measure per-link dynamics and need no separate release.
    - The difference between them separates position error from deformation error.
  - **Order:** build the observed chains first (cheap), then run the free-running corner parcels in Parcels; re-anchored twins reuse the daily node releases.
  - **Timing gap δ between links:** δ = t0* of link n+1 minus t1* of link n at the vertex. The observed chain implicitly has zero motion during δ.
    - OSI455_single is not relabelled as exact 24 h to remove δ. Relabelling does not restore the missing motion, adds a window mismatch of a few hours (roughly 6% length error) and throws away the true time maps. "Exact 24 h" stays for merged only.
    - Confirmed δ ≈ 0 (verification 10, 2026-12-09): single-sensor t0/t1 are mean sensing-time maps of daily images (DIGEST), and file n's t1 and file n+1's t0 are the same map; the residual δ at off-grid vertices is under 0.5 h for 99% of vertices. Per-node times are kept and δ is recorded as a diagnostic.
    - Rule: if δ ≈ 0 off-seam, keep per-node times and record δ as a diagnostic only. If not, the free-running chain uses velocity-scaled contiguous links, x_k(n+1) = x_k(n) + v*_n · (t0*_{n+1} − t0*_n). Re-anchored twins and per-link tensors always use the measured windows.
    - δ only contaminates the free-running position-error metric; re-anchored twins are unaffected.
  - **Alternatives (sensitivities, deferred 2026-12-09; §11):** (2) an accumulated 5-day tensor from total displacements over each vertex's own total T (corner skew diluted to about 3%); (3) daily matched windows binned by midpoint time; (4) model-assisted time synchronisation, sensitivity only.
  - **Snapshot approach, model-only.** Seeding all start and end positions and computing tensors every 12 h (00:00/12:00) from all parcels present is rejected for the comparison: no observed tensor exists at those times; mixed cohorts give a variable mesh and scale, and parcel density correlates with divergence; consecutive snapshots are correlated; seeding at end positions duplicates parcels. A fixed-scale-cluster version is acceptable for model-only analysis.
- **Intermediates:** under `~/Data/intermediate/SEAICE_DYN_003/comparison/`, in `L1_obs/`, `L2_model/`, `L3_tensor/` and `s2s_tinv/` (README §Repository conventions).
  - Level 1: per product and window, observation vectors in the polar frame, start and end positions and times, mean velocity, σ, flags, mask and duration class.
  - Level 2: per product, member and window, the model parcels seeded at that product's native nodes (start, midpoint and end positions, displacement and mean velocity, path-valid flag, ice concentration and β sampled along the path); the Eulerian window mean is stored alongside as a diagnostic.
  - Level 3: per product, member and window, the native-cell (inset-polygon) tensor and the aggregated tensors at each rung, with valid-area fractions and Monte Carlo σ; for chains, per link and polygon the tensor, centroid, area, skew, δ and loss category; for S2S_tinv (observed and model), per pair the pair tensor and σ_i, and per cell and bin the inverted tensor, posterior σ, pairs per value and the constraint strength used.
  - Attributes record the processing parameters, the git hash and the source files.

## 9. Module layout

Repository and data conventions adopted 2026-12-11 (README §Repository conventions): library modules in `scripts/`, command-line builders in `preprocessing/`, comparison runs in `analysis/`, step checks in `checks/` (results in `checks/results/`), synthetic tests in `tests/`, figures in `plots/`; design-phase code frozen in `archive/design_phase/`. File names below are planned and may be refined in each step's brief.

| Module | Content |
|---|---|
| `scripts/config.py` (new) | data roots, intermediate root and product paths; the decided constants (ladder rungs, flag sets, window limits, seam threshold, inset fraction, coverage threshold, L_c bracket, Monte Carlo draws), each pointing to its design-note section; `kinematics.DATA_ROOTS` reads from here |
| `scripts/kinematics.py` (extend) | `find_record`, moved from the plot script; `records_in_window` (overlap weights); `model_axes`; `uv_to_polar` |
| `scripts/sphere_ops.py` (new) | sphere geometry, polar frame, gnomonic cells, `green_tensor` on polygons, derived invariants (ζ, δ, σ_n, σ_s, D, W) |
| `scripts/satdrift.py` (new) | readers for OSI455_merged, OSI455_single, S2S_inv (format TBC) and raw S2S (0–24 h pairs, true swath times, σ_d(T) from the L21 curve), each returning standard vectors (start and end positions, per-pixel window, σ, flags, product tag, duration class); S2S triplet noise and geolocation-bias estimate |
| `scripts/comparison_grid.py` (new) | native node and dual-cell definitions per product; midpoint cell geometry; EASE2 box ladder (membership by start position); tensor aggregation with midpoint-area and fractional-overlap weights; shared and joint masks; coverage |
| `scripts/advect.py` (new) | Parcels 3.1.4 wrapper: `from_nemo` field set per member (native C-grid, periodic halo, step-in-time records); per-node seeding at observed start position and t0; RK4 to each parcel's own t1; land-face and `siconc` tests along the path; optional multi-parcel tracking-window seeding; Eulerian diagnostic with stationary parcels; also the engine for section G |
| `scripts/s2s_inversion.py` (new, 2026-12-11) | S2S_tinv: linear time inversion of pair tensors into fixed-cell 12 h and 24 h tensors (overlap weights, overlapping 48 h windows keeping the central 24 h, temporal-smoothness constraint, closed-form solution and posterior σ); the same solver for node displacements (two components) for S2S chaining; applied identically to observed and model pair tensors |
| `scripts/uncertainty.py` (new) | correlated-noise Monte Carlo (OSI455; S2S_tinv node noise plus the per-swath term through the operator and the inversion) |
| `preprocessing/build_obs_intermediates.py` | Level 1 files, one stream per product (OSI455_merged, OSI455_single, raw S2S 0–24 h pairs as the S2S_tinv input, S2S_inv) |
| `preprocessing/build_model_intermediates.py` | Level 2 files per member and window (Lagrangian and Eulerian) |
| `preprocessing/build_free_drift.py` | null-model velocities, processed as a "member" |
| `tests/test_operators.py` | D2 tests (§4) plus the §11 verification items, including the S2S_tinv inversion tests (verification 14), as a runnable check |
| `analysis/run_*.py` | comparison runs per member, product and period (single-window comparison, Monte Carlo, multi-day), writing Level 3 files |
| `checks/sN_*.py`, `checks/results/` | one check per build step (step 0: `s0_s2s_feasibility.py`) and its Markdown summary |
| `plots/plot_comparison_testcase.py` | test-case figures (dataviz skill) |

## 10. Initial analysis phase: test case (revised 2026-12-11)

ORCA025 against OSI455_merged, OSI455_single and S2S_tinv, 15–29 Jul 2019 (15 Jul 00 UTC to 30 Jul 00 UTC: the span over which every 0–24 h S2S pair crossing a bin is held, step 0; the 24 h 12–12 UTC bins and OSI455 windows inside it run 15 Jul 12 UTC to 29 Jul 12 UTC), with:
- the native rungs (75 km OSI455, 62.5 km S2S_tinv) plus 150, 225, 300, 450 and 600 km;
- Lagrangian matching as decided in D2, plus the ±3 h window-shift sensitivity for OSI455_merged, the {20, 30} flag sensitivity run for both OSI455 streams (D5) and the Eulerian diagnostic;
- S2S_tinv 12 h and 24 h, each against the model put through the identical inversion (primary) and against the model's true bin-mean tensors (diagnostic of the inversion filter), and 12 h against 24 h, with the per-pair misfit against pair duration (inertial hypothesis, D2);
- the S2S_tinv 24 h bins against both OSI455 streams at 150 km and coarser, on the joint mask;
- the §7 shared masks, the full ladder and β stratification throughout, and the correlated-noise Monte Carlo;
- the free-drift null deferred.

Outputs:
- ζ and D maps for one storm day;
- correlation and variance ratio against box size, per product;
- the significant-misfit fraction;
- PDFs of ζ, D and W;
- the rotation-dominated fraction and the β-flag share;
- S2S_tinv: 12 h and 24 h ζ and δ series against the model and against each other, and the per-pair misfit against pair duration, with the weaker-constraint run alongside.

After review of this phase, the same run extends to ORCA2–ORCA05 and to April–October.

## 11. Verification, decisions and build order

**Verification that may be needed before analysis** (extends §4):
1. **Synthetic fields on the sphere:** the cell-corner operator on OSI455, raw S2S and S2S_inv (once its grid is known) dual cells reproduces the analytic tensor (rotation, divergence, shear, tension, Gaussian vortex). Route O at L = 75 km (§4) already covers most of this for OSI455.
2. **Frame and projection invariance:**
   - ζ, δ, D and W are unchanged when the same physical vectors are expressed in east/north, polar or projected frames;
   - they are unchanged whether S2S end points come from `driftX`/`driftY` via the inverse projection or from an independent reconstruction;
   - results from `dX`/`dY` differ by the expected 2ε leakage (§2), which confirms that the rebuild from end points is needed.
3. **Consistency of tensor aggregation across scales:**
   - for OSI455, the aggregated tensor equals Green's theorem on the box boundary, to the tangent-plane tolerance;
   - for raw S2S (and S2S_inv if its grid differs) with fractional weights, the departure from the box-boundary integral is quantified on linear and vortex fields;
   - the aggregate of a linear field is exact at every rung.
   - **Verifications 1, 2, 3, 6 and 7, run in build step 2 (2026-12-11, `checks/results/s2_operator.md`):**
     - V1: linear fields on the real OSI455 and S2S cells within 1000 km of two field centres (Weddell, Ross) are recovered to ~10⁻⁶ of the amplitude; a Gaussian vortex (e-folding 300 km) to 1.5% (OSI455) and 1.1% (S2S) at worst, rms 0.3%, the cell mean against the point value; over a 24 h window (exact advection) linear fields within 300 km match the midpoint-geometry truth to < 0.3%, the tangent-plane level.
     - V2: the planar operator on projected coordinates differs from the sphere operator by 4.3% (ζ), 0.1% (δ) and 2.7% (D) rms for OSI455 (LAEA keeps area, so δ survives), and ≤ 1.2% for S2S; ζ, δ and D are frame-invariant by construction (lon/lat in, tangent plane per cell).
     - V3: aggregated linear fields equal the truth at every rung to < 0.25% (boxes within 700 km, full coverage); the vortex aggregate matches the box-boundary integral to 0.5% (OSI455) and 1.8% (S2S, fractional overlap); S2S overlap fractions sum to 1 per cell to 10⁻¹⁴.
     - V6: on real fully valid OSI455 boxes, box-boundary Green's theorem equals the aggregate to 3.5 × 10⁻⁵ (150 km) – 7 × 10⁻⁴ (600 km) of the ζ signal and 1 × 10⁻⁴ – 2 × 10⁻³ of δ.
     - V7: ln(A1/A0)/T against Green's δ differs by 0.8% rms of δ for merged (second-order term 0.78%) and ≤ 0.4% for S2S pairs; for single 10%, from the per-corner window lengths (corner velocities use their own T, the area change does not); Green's δ is the one used.
4. **Coastal artefacts:** on a rotation field at the Weddell and Ross coasts, the shared mask (four-corner rule plus the land-face test along the parcel path) removes the −22% to −29% coastal bias (§4) at the native rungs and in partly covered boxes.

5. **Moving cells over long windows:** solid-body rotation and uniform strain advected over 24 h and 72 h, to check midpoint geometry. Over a large rotation angle, straight-line displacements give a small, predictable bias.
6. **Aggregation identity with midpoint geometry:** the box-boundary integral at midpoint geometry against the midpoint-area-weighted aggregate of the native cells.
7. **Lagrangian divergence check:** Green's-theorem δ against ln(A1/A0)/T on synthetic and real cells.
8. **Parcel integration:** Parcels RK4 through constant-within-record 3 h means against a fine-step reference (and the scratchpad RK2 prototype), for 0–24 h S2S pair windows and 24 h windows, including windows that start and end inside a record, and the run cost at S2S pair volume; check the exact landing on t1 and the step-in-time records; solid-body rotation on the ORCA grid across the periodic seam.
9. **Corner-skew coverage check (data check, before the pipeline):** distribution of four-corner t0/t1 skew for OSI455_single and raw S2S, 15–30 Jul 2019, and the share of native cells and of boxes at each rung lost at 1, 2 and 3 h skew cutoffs. Done 2026-12-09: results in D5; 3 h seam flag adopted.
10. **Timing-gap (δ) check (data check, before the multi-day chains; rerun in step 2 with the corrected end points, `checks/results/s2_operator.md`: (a) unchanged; (b) median 0, 5–95% −0.15 to +0.15 h, 99% within 0.52 h, maximum 1.34 h, |δ| > 1 h 0.07%; position error 0.16 / 0.49 / 1.96 km at the 95th / 99th percentile / maximum; conclusion unchanged; the chain-end cause breakdown below is design-phase):** OSI455_single, consecutive file pairs, 15–30 Jul 2019, main set. (a) Same-node test: t0 of file n+1 minus t1 of file n at identical nodes. (b) Chain-realistic test: t0 of file n+1 interpolated bilinearly at each vector's end position, minus that vector's t1. Distribution (median, 5–95%, 99%, maximum, share of |δ| > 0.5, 1 and 3 h), off-seam vs seam-flagged, an example map, and position error ≈ speed × |δ|. Decides whether the free-running chain needs velocity-scaled links (§8). Done 2026-12-09: (a) the maps are identical, δ = 0 exactly at all 27 951 shared valid nodes (seam nodes included), so file n's t1 and file n+1's t0 are the same map. (b) δ at end positions comes only from interpolating t0 across its spatial gradients: median 0, 5–95% −0.18 to +0.15 h, 99% within ±0.5 h, maximum 1.4 h; |δ| > 1 h for 0.04% off-seam and 0.6% at seams, none > 3 h (22 964 vertices). Position error speed × |δ|: 95th percentile 0.2 km, 99th 0.6 km, maximum 2.6 km, below σ_d (2.9 km). Per the §8 rule, per-node times are kept and δ is a diagnostic only. Chain-end causes (single, 15 pairs, main set then {20, 30}; primary cause, % of 30 057 vertices per link): flag 21 8.2%, coast/ice edge (flag 3) 7.7%, retrieval failed (flags 10–13) 6.6%, seam flag 0.8%, missing data (0, 4, 5) 0.7%, land 0.3%, no ice 0.05%, outside 18–30 h 0.01%, flags 22–25 and off grid 0 (the single-sensor files contain no 22–25).
11. **Flag-21 sensitivity, observation side (data check; rerun in step 2 with the corrected end points and the inset operator, 14 windows 16–29 Jul; table below is the rerun; chain loss now for 0.40–0.60 inset polygons, the design phase used node parcels):** {20, 21, 30} against {20, 30}, 15–30 Jul 2019, native-cell tensors at midpoint geometry with the seam flag, and a white-noise Monte Carlo (50 draws) with each corner's stored σ. Done 2026-12-09:

| | single {20, 21, 30} | single {20, 30} | merged {20, 21, 30} | merged {20, 30} |
|---|---|---|---|---|
| four-corner cells | 24 537 | 21 767 | 25 937 | 24 962 |
| boxes 150 / 225 / 300 km | 6 699 / 2 753 / 1 560 | 6 016 / 2 419 / 1 370 | 6 964 / 2 898 / 1 658 | 6 740 / 2 780 / 1 588 |
| inset polygons lost per link | 6.3% | 12.5% | 2.8% | 5.0% |
| polygons surviving 4 links | 77% | 59% | 89% | 81% |
| cells with a flag-21 corner | 11.3% | 0 | 3.8% | 0 |
| ζ rms, raw (10⁻⁶ s⁻¹) | 0.82 | 0.73 | 0.77 | 0.71 |
| \|ζ\| 99th percentile (10⁻⁶ s⁻¹) | 2.60 | 2.20 | 2.37 | 2.19 |

In single-sensor cells with a flag-21 corner, raw ζ rms is 1.36 against 0.73 × 10⁻⁶ s⁻¹ elsewhere; the stored σ predicts 74% of that excess variance for ζ, 94% for shear and all of it for divergence (merged: 76%, 91%, 91%). The remainder is either real (flag 21 sits where deformation is high) or residual artefact; the model comparison with the covariate and the {20, 30} run separates the two. The white-noise draws overstate the noise (noise rms 0.64 against raw ζ rms 0.73 × 10⁻⁶ s⁻¹ in other cells), so absolute noise-corrected values wait for the correlated (L_c) Monte Carlo.
12. **Inset-polygon check (data check; rerun in step 2 with the corrected end points: inset = corner tensor to 2–3 × 10⁻¹⁵; single loss per link corners 24.7%, 0.10 13.4%, 0.25 7.4%, 0.33 6.6%, **0.40 6.3% (77% survive four links)**, 0.45 6.2%; merged 18.1% at corners, 2.8% at 0.40 (89%); the design-phase figures below otherwise stand):** OSI455_single, 15–30 Jul 2019, main set and seam flag. Done 2026-12-09:
    - First-window tensor, inset vs corner quad (16 days): identical to machine precision at insets 0.25–0.75, 0.40–0.60 and 0.45–0.55 (rms difference 10⁻¹³–10⁻¹² of the signal).
    - Loss per link (polygon lost if any vertex lands where one of its four surrounding nodes fails): corners 22.4% (36% survive four links); inset 0.10–0.90 14.8% (53%); 0.25–0.75 8.2% (71%); 0.33–0.67 6.9% (75%); **0.40–0.60 6.3% (77%)**; 0.45–0.55 6.2% (78%); single centre parcel 6.0% (78%). Denser seeding (2×2 to 8×8 parcels per cell) does not lower loss further; vertex position does.
    - Second-link tensor on 20 299 polygons surviving under every option (10⁻⁶ s⁻¹, rms ζ / δ / shear): first-window native cells 0.789 / 0.615 / 0.994; second link, corners 0.710 / 0.513 / 0.872; inset 0.25–0.75 0.770 / 0.591 / 0.967; inset 0.40–0.60 0.777 / 0.601 / 0.978. Corner polygons add a ~75 km filter once off-grid; the inset keeps the native-cell statistics.
    - Allowing three-node (triangle) interpolation where one node is invalid saves a further 1–5 points of loss but makes the operator depend on coverage; not adopted.
13. **S2S feasibility (data check, build step 0; run 2026-12-11, `checks/results/s0_s2s_feasibility.md`):** per cell, the share of bins holding a valid swath time over the cell's observed days, area-weighted over every cell with a valid pair (0–24 h pairs; no core/edge split, no model-ice condition). Share ≥ 70% on 0% of the area at 3 h, 5% at 6 h and 80–81% at 12 h; median redundancy 2.1; the same for flag sets {0}, {0, 13} and {0, 13, 17}. Each cell sees two overpass clusters per observed day, 8–15 h apart (median 13.3 h). Usable span 15 Jul 00 UTC to 30 Jul 00 UTC. Model 3 h records are on the UTC 3 h grid, contiguous. Outcome: the step 0 decisions below.
14. **S2S tensor inversion (build step 4; not yet run):** a synthetic tensor that changes in time is recovered; the model recovery test at 12 h and 24 h (invert the model pair tensors, compare with the model's true bin-mean tensors) and, with the observed normalised misfits, the constraint strength (§8).
15. **Readers (build step 1; run 2026-12-11, `checks/results/s1_readers.md`):** 14 OSI455 windows per stream (ends 16–29 Jul, 12 UTC), about 30 000 main-set vectors each; 2 947 raw S2S pairs of 0–24 h (217 under 3 h), 470 677 main-set vectors. Merged windows exactly 24 h; single 23.97 h median, 5–95% 21.9–26.5 h; single σ 2.9 / 5.3 / 8.3 km for flags 30 / 20 / 21. S2S pixel offsets 102–1363 s. Single-sensor `lat1`/`lon1` inconsistent with `dX`/`dY` (median ~20 km), so end points come from `dX`/`dY`. Triplet closure: see §6.

**Decisions at approval (2026-12-09):**
- **Coverage threshold (D1):** 50% for now, a decision to revisit once results are in.
- **450 and 600 km rungs (D1):** run them; keep or drop once results are in.
- **Error correlation length L_c (§6):** keep the 75/150 km bracket until the RO1 covariances arrive (B3).
- **OSI455 tracking-window average (D1):** applied on the fine-resolution model rungs.
- **Free-drift null (§8; ROADMAP C8):** adopted, using Marc de Vos's sea ice model; details when diagnosis of results starts.
- **Multi-day alternatives 2–4 (§8):** deferred.
- **Chain-loss edge bias (D5):** report the loss-bias check only. With flag 21 in the main set and 0.40–0.60 inset polygons, 6.3% of single-sensor polygons are lost per daily link (77% survive four links; verification 10–12), concentrated at the coast and ice edge (flags 3, 10–13).
- Decided earlier: time thresholds for OSI455 (single: 18–30 h window-length mask plus a 3 h seam flag; merged exact 24 h) and raw S2S 6–20 h (no skew rule needed) (D2, D5).

**Decisions for the initial analysis phase (2026-12-11):**
- **S2S_tinv** is a new stream, our own inversion of the raw S2S pair tensors; S2S_inv stays a separate stream when it arrives (§2).
- **Target time resolution:** 3 h, with 6 h as the fallback (superseded by the step 0 decisions below).
- **Raw S2S input:** pairs of 3–24 h, replacing the 6–20 h rule (widened to 0–24 h by the step 0 decisions). Raw S2S is no longer a stand-alone stream; the per-pair model–observation comparison is a diagnostic only (§2, D2).
- **S2S flags:** flag 0 only is untested; step 0 decides, with any corrected class treated like OSI455 flag 21 (D5; decided below).
- **Raw S2S σ:** σ_d(T) per pair from the L21 curve, interim, plus a per-swath term (§6).
- **Constraint strength:** from model recovery and observed normalised misfits of about 1, with a weaker-constraint run alongside; the inertial test is sensitive to it (§8).
- **S2S_tinv and OSI455_single** errors are partly correlated: each is compared with the model first, and the correlation is handled in the three-cornered hat (§5, §6).
- **S2S_tinv in D2:** Lagrangian within each pair, fixed-cell across pairs; the D1 aliasing caveat applies at 62.5 km.
- **S2S multi-day:** a fixed-cell sub-daily tensor series (12 h after step 0) over 5 days first, then the node-displacement inversion for chaining (§8).
- **Free-drift null:** deferred in this phase.

**Decisions after step 0 (2026-12-11; verification 13):**
- **S2S_tinv bins:** 12 h (00 and 12 UTC) and 24 h (12–12 UTC), two inversions, compared with each other and with OSI455; 3 h and 6 h dropped (two overpass clusters per day; §2, §8).
- **Raw S2S input:** pairs of 0–24 h; pairs under 3 h are kept (§2, D2).
- **S2S flags:** main set {0, 13, 17}. Flag 13 like OSI455 flag 21 (larger σ, covariate, {0, 17} sensitivity run); flag 17 like OSI455 flag 20 (main set as delivered, covariate) (D5). σ factors on σ_d(T) from step 1 triplet closure: 7 for flag 13, 2 for flag 17 (§6).
- **Span:** 15–29 Jul 2019 (15 Jul 00 UTC to 30 Jul 00 UTC) for every product (§10).
- **Inertial test:** no longer a series test; the per-pair misfit against duration and the 12 h–24 h comparison remain (D2).

**Build order (revised 2026-12-11; supersedes the 2026-12-09 order).** Initial phase: ORCA025 against OSI455_merged, OSI455_single and S2S_tinv, 15–29 Jul 2019 (span set in step 0). One step at a time, each followed by a quick check, each started only on the user's instruction:
0. Feasibility data checks, no pipeline code (verification 13).
1. Readers (`scripts/satdrift.py`): OSI455_merged and OSI455_single as decided; raw S2S 0–24 h pairs with true swath times and σ_d(T). Check: end points, displacements, counts and window statistics against known values.
2. Inset-polygon operator and aggregation on 75 km EASE2 and 62.5 km polar-stereographic cells, per OSI455 window and per S2S pair; EASE2 boxes 150–600 km (fractional overlap for S2S). Check: verifications 1, 6, 7 and 12.
3. Parcels set-up for OSI455 nodes and S2S pair nodes. Check: verification 8, including the run cost at S2S volume.
4. S2S tensor inversion (§8, `scripts/s2s_inversion.py`). Check: verification 14.
5. Single-window comparison, 15–29 Jul (§10).
6. Correlated Monte Carlo: OSI455 as decided; S2S_tinv node noise per pair plus the per-swath term, through the operator and the inversion, 200 draws.
7. Multi-day: OSI455_single chains (primary) and merged chains (one set), with free-running and re-anchored twins; the S2S_tinv fixed-cell 12 h series over 5 days, then the node-displacement inversion for chaining.

After review of this phase, the same run extends to ORCA2–ORCA05 and to April–October.

**Still open:**
- S2S_inv details, TBC with its author (§2; request sent 2026-12-09, no reply yet): delivery (hourly or 24 h) and bin convention, grid, position convention, footprint, uncertainty, geolocation-bias handling, period, J_constr, σ_i per pair, treatment of correlation between pairs, whether M is Lagrangian; and its time-threshold rule (D5) once known.
- Set in step 4: the constraint strength and the minimum pairs per S2S_tinv value, at 12 h and 24 h.
- Decide before step 4: the S2S_tinv window design, overlapping 48 h windows (central 24 h kept) against a single solve per cell over the whole period, or margins of at least 24 h (§8).
