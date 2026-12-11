"""Paths and decided constants for the model–satellite comparison pipeline.

Purpose : one place for data locations and for the constants fixed by decisions in
          PipelineDesign_ModelSatellite.md ("design note"); each constant names the
          section that decided it. Changing a decision is a one-line diff here.
Status  : created in build step 0 (S2S constants); step 1 added OSI455, the S2S sigma
          curve and the NEMO roots (kinematics.DATA_ROOTS now reads NEMO_ROOTS).
          Step 2 added the operator and comparison-grid constants. Later steps add
          Monte Carlo constants.
Usage   : from config import S2S_ROOT, S2S_PAIR_HOURS  (with scripts/ on sys.path)
"""
from pathlib import Path

HOME = Path.home()

# --- Data locations (outside the repository; README §Data) -------------------------
NEMO_ROOTS = {"v1": HOME / "Data/NEMO/SEAICE_DYN_003_v1",      # nn_nevp = 100, 8 _icemod fields (external HDD)
              "v2": HOME / "Data/NEMO/SEAICE_DYN_003_v2"}      # nn_nevp = 500, 29 _icemod fields; also ORCA025_NEVP2000
OSI455_ROOTS = {"merged": HOME / "Data/seaicedrift/osisaf/OSI455/south/merged",            # <YYYY>/<MM>/*.nc
                "single": HOME / "Data/seaicedrift/osisaf/OSI455/south/single_sensor"}     # <YYYY>/<MM>/*.nc (AMSR2)
S2S_ROOT = HOME / "Data/seaicedrift/osisaf/S2S"                 # raw S2S, <YYYY>/<MM>/<DD>/*.nc, DD = end-swath day
INTERMEDIATE_ROOT = HOME / "Data/intermediate/SEAICE_DYN_003/comparison"   # README §Repository conventions

# --- Repository locations -----------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[1]
CHECK_RESULTS = REPO_ROOT / "checks" / "results"

# --- Raw S2S (design note §2, D2, D5) -------------------------------------------------
S2S_PAIR_HOURS = (0.0, 24.0)         # pair-duration range used as S2S_tinv input (§2, D2; decided 2026-12-11 after step 0)
S2S_FLAG_MEANINGS = {                # from the files' `flag` comments attribute
    0: "nominal", 3: "land", 4: "not_ice", 5: "coast_and_MIZ", 7: "no_image",
    10: "low_correlation", 12: "not_consistent_with_neighbours",
    13: "corrected_with_neighbours", 14: "no_neighbours", 17: "smaller_pattern"}
    # flag 6 occurs (0.01% of pixels) but is undocumented: excluded
S2S_FLAGS_MAIN = (0, 13, 17)         # main set (D5, decided 2026-12-11 after step 0)
S2S_FLAGS_SENSITIVITY = (0, 17)      # without the corrected class, as OSI455 {20, 30} drops flag 21 (D5)
S2S_FLAG_COVARIATES = {13: "corrected corners per pair tensor (like OSI455 flag 21)",
                       17: "smaller-pattern corners per pair tensor (like OSI455 flag 20)"}
S2S_FLAG_SETS = {                    # inclusion sets compared in the step 0 check (D5)
    "f0": (0,),
    "f0_13": (0, 13),
    "f0_13_17": (0, 13, 17)}

# S2S node sigma_d(T), interim (§6): per-component RMSE (km) against duration (h), SH AMSR2,
# read by eye off L21 Fig. 5b (mean of the dX and dY half-widths; about +-0.3 km reading error),
# with the 24 h point from L21 Table 2 (1.36 / 1.62 km). Interpolated linearly in log T.
S2S_SIGMA_D_CURVE = ((1.7, 0.6), (6.0, 0.9), (12.0, 1.2), (18.0, 1.4), (24.0, 1.49), (36.0, 2.0), (48.0, 2.6))
S2S_SIGMA_FLAG_FACTOR = {0: 1.0, 13: 7.0, 17: 2.0}    # multiplier on sigma_d(T); from step 1 triplet closure (§6; decided 2026-12-11)

# --- OSI455 (design note §2, §6, D2, D5) ---------------------------------------------
OSI455_FLAGS_MAIN = (20, 21, 30)          # D5, decided 2026-12-09
OSI455_FLAGS_SENSITIVITY = (20, 30)
OSI455_FLAG_COVARIATES = {21: "corrected corners per cell"}
OSI455_MONTHS = {"merged": range(4, 10), "single": range(4, 11)}   # Apr-Sep / Apr-Oct, windows ending in these months (D5)
OSI455_SINGLE_WINDOW_HOURS = (18.0, 30.0)  # single-sensor window-length limits (D2, D5)
OSI455_SEAM_SKEW_HOURS = 3.0               # corner-window skew seam flag, applied per cell in step 2 (D5)
OSI455_WINDOW_END_UTC_HOUR = 12            # merged windows run 12:00 -> 12:00 UTC; file stamp = window end (§2)

# --- Operator and comparison grid (design note D1, D4, D5) ----------------------------
INSET_FRACTION = 0.40                      # inset square 0.40-0.60 of each cell in node-index space (D4)
SEAM_SKEW_HOURS = OSI455_SEAM_SKEW_HOURS   # corner t0/t1 skew above this flags the cell (any stream; D5)
EASE2_NODE0_KM = (-5362.5, 5362.5)         # first OSI455 node (xc[0], yc[0]); boxes are anchored here (D1)
EASE2_SPACING_KM = 75.0
EASE2_NODES = 144
LADDER_CELLS = (2, 3, 4, 6, 8)             # box side in OSI455 cells: 150, 225, 300, 450, 600 km (D1)
BOX_COVERAGE_MIN = 0.50                    # valid native-cell area share to keep a box (D1, revisit after results)

# --- Model (design note §1, D5) -------------------------------------------------------
MODEL_RECORD_HOURS = 3.0             # sivelu/sivelv are 3 h means (§1)
SICONC_MIN = 0.15                    # ice threshold (D5)

# --- S2S_tinv (design note §2, §8) ----------------------------------------------------
S2S_TINV_BIN_HOURS = (12.0, 24.0)    # both run and compared (§2, §8; decided 2026-12-11 after step 0)
S2S_TINV_BIN_START_UTC = {12.0: 0, 24.0: 12}   # 12 h bins at 00/12 UTC nest in the 12-12 UTC 24 h bins (OSI455 window)

# --- Initial analysis phase (design note §10) -----------------------------------------
SPAN_UTC = ("2019-07-15T00:00:00Z", "2019-07-30T00:00:00Z")   # 15-29 Jul 2019 inclusive (step 0 usable span)
