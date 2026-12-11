# archive/design_phase — prototypes and data checks (not pipeline code)

Scratch code from the design phase of the model–satellite comparison, kept for
reference so the numbers in `PipelineDesign_ModelSatellite.md` can be traced and
re-run. **None of this is pipeline code**: it is unreviewed, untested, written for
one-off questions, and is to be replaced by the modules in design note §9. Each
file's first line marks it as PROTOTYPE, DATA CHECK or FIGURE HELPER.

- Run each script from its own folder (`cd archive/design_phase/<folder>`). Several load
  a sibling with `exec(open(...))` or `from proto import *`, and outputs are
  written next to the script.
- Paths are hard-coded to `~/Data/` (OSI455, S2S, NEMO v2) and to
  `scripts/kinematics.py`. Run with the env010 Python.
- The small `.json` files are the outputs behind numbers quoted in the design
  note. Larger outputs (`.npy`, `.npz`, `.png`) were not kept; re-run to get them.

## prototypes/ — behind the design-note numbers (§2–§6, D2)

| File | What it does | Design note |
|---|---|---|
| `proto.py` | Prototype chain: geometry on the sphere, model U/V → T → polar frame, EASE2 block grids, area-weighted box averaging, Green's-theorem tensor on polygons (imported by others) | §4, D4 |
| `test_ops.py` (+ `test_ops_results.json`), `patch.py` | D2 synthetic-field operator tests: native C-grid, comparison-grid and obs-sampled routes; `patch.py` wraps the test body in `__main__` | §4 |
| `chk.py` | OSI455 grid and polar-basis checks against `proto.py` | D3 |
| `model.py` | v2 grid and output inventory per member through `kinematics.py` | §3 |
| `osi455.py`, `yr.py` | OSI455_merged inventory: year file vs daily files, flags, windows, uncertainty | §2 |
| `s2s.py` | Raw S2S inventory: pair intervals and file times, July 2019 | §2 |
| `s2s_noise.py` (+ `.json`) | S2S triplet-closure matching σ (0.46–0.71 km) | §6 |
| `s2s_coh.py` (+ `.json`) | S2S vs ORCA025 coherence by pair interval | §5 |
| `spectra.py`, `spectra2.py` (+ `.json`) | Along-row KE and vorticity spectra; coherence and gain on common EASE2 grids | §5 |
| `three_way.py` (+ `.json`) | Three-way coherence OSI455 / S2S / ORCA025 on matched ~24 h windows | §5 |
| `sig.py`, `final_stats.py` | Lagrangian vs Eulerian 24 h displacement, signal vs noise floors per L, β > nn_nevp share (`final_stats.py` is the later version) | §6, D2, D5 |
| `ss_daily.py`, `ss_digest.py` | OSI455_single inventory and comparison with merged (args: single dir, merged dir) | §2 |

## data_checks/ — time thresholds, flags, chains and operator (D5, §8, §11)

| File | What it does | Design note |
|---|---|---|
| `explore.py` | First look at OSI455 t0/t1 fields, merged vs single | D2 |
| `stats.py`, `stats2.py` (+ `.json`) | t0/t1/duration distributions per product, 15–30 Jul 2019 (box plots in `plots/observation_time_windows.html`) | D2 |
| `single_pdf.py` (+ `.json`) | OSI455_single window-length PDF, all 2019 vectors (`plots/single_sensor_window_pdf.html`) | §2, D2 |
| `flags.py`, `flag21.py` | Flag shares and σ per flag; flag-21 distance from the neighbour mean | §6, D5 |
| `skew.py` (+ `.json`) | Corner-skew coverage check | verification 9 |
| `delta.py` (+ `.json`), `dmap.py` | Timing gap δ between consecutive files; example map | verification 10 |
| `loss.py`, `cause.py` | Chain-end rate per link and its causes | verification 10 |
| `f21sens.py` (+ `.json`) | Flag-21 sensitivity, observation side | verification 11 |
| `dense.py`, `dense2.py`, `inset.py`, `link2.py`, `link2b.py` | Seeding density, inset-polygon loss and day-1 equivalence, second-link tensor statistics | verification 12 |

## figure_helpers/ — for the interactive plots

| File | What it does |
|---|---|
| `sec.js`, `sec2.js`, `pdf_data.js` | Data/script sections pasted into `plots/observation_time_windows.html` and `plots/single_sensor_window_pdf.html` |
| `run.js`, `stub.js`, `chk.js` | Node harnesses that run those sections against a stub DOM to catch errors |
| `build.py` | Assembled the explainer pages in `plots/` from HTML fragments (fragments not kept) |
