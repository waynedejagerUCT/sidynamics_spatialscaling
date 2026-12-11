"""Paths and decided constants for the model–satellite comparison pipeline.

Purpose : one place for data locations and for the constants fixed by decisions in
          PipelineDesign_ModelSatellite.md ("design note"); each constant names the
          section that decided it. Changing a decision is a one-line diff here.
Status  : created in build step 0 (S2S constants only); extended in step 1 (OSI455,
          ladder, masks, Monte Carlo). kinematics.DATA_ROOTS moves here in step 1.
Usage   : from config import S2S_ROOT, S2S_PAIR_HOURS  (with scripts/ on sys.path)
"""
from pathlib import Path

HOME = Path.home()

# --- Data locations (outside the repository; README §Data) -------------------------
NEMO_ROOTS = {"v2": HOME / "Data/NEMO/SEAICE_DYN_003_v2"}      # nn_nevp = 500 (README §Data)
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

# --- Model (design note §1, D5) -------------------------------------------------------
MODEL_RECORD_HOURS = 3.0             # sivelu/sivelv are 3 h means (§1)
SICONC_MIN = 0.15                    # ice threshold (D5)

# --- S2S_tinv (design note §2, §8) ----------------------------------------------------
S2S_TINV_BIN_HOURS = (12.0, 24.0)    # both run and compared (§2, §8; decided 2026-12-11 after step 0)
S2S_TINV_BIN_START_UTC = {12.0: 0, 24.0: 12}   # 12 h bins at 00/12 UTC nest in the 12-12 UTC 24 h bins (OSI455 window)

# --- Initial analysis phase (design note §10) -----------------------------------------
SPAN_UTC = ("2019-07-15T00:00:00Z", "2019-07-30T00:00:00Z")   # 15-29 Jul 2019 inclusive (step 0 usable span)
