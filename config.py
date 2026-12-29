"""
config.py -- every setting you are likely to change, in one place.

Nothing else in the pipeline hard-codes a path or a threshold. Edit this
file (or set the environment variables below) instead of editing modules.
"""

import os
from pathlib import Path

# ----------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------
# This file lives in  .../Hakim project/code/pipeline/config.py
# so parents[2] is    .../Hakim project/
PROJECT_ROOT = Path(__file__).resolve().parents[2]

# AGORA2 SBML model. Override without editing code:
#     set AGORA2_MODEL=D:\path\to\model.xml        (Windows cmd)
#     export AGORA2_MODEL=/path/to/model.xml       (Linux / faculty server)
MODEL_PATH = Path(os.environ.get(
    "AGORA2_MODEL",
    PROJECT_ROOT / "data" / "AGORA2_SBML" / "Bifidobacterium_longum_NCC2705.xml",
))

# Where plots / CSV results are written (created automatically).
RESULTS_DIR = Path(os.environ.get("AGORA2_RESULTS", Path(__file__).resolve().parent / "results"))

# Where the presentation figures (fig1-fig4 .jpg) are written
# (Hakim project/presentation/figures).
FIGURE_DIR = Path(os.environ.get("AGORA2_FIGURES", PROJECT_ROOT / "presentation" / "figures"))

# ----------------------------------------------------------------------
# Medium settings
# ----------------------------------------------------------------------
# Background sodium regime, see medium.build_bifidobacterium_mrs_medium():
#   "none" | "low" | "unconstrained"
BACKGROUND_NA_LEVEL = "low"

# ----------------------------------------------------------------------
# Optimization settings
# ----------------------------------------------------------------------
GROWTH_THRESHOLD = 0.90     # cheapest medium must keep >= 90 % of reference yield
SEED = 42

# ----------------------------------------------------------------------
# Diagnostic thresholds (percent of a baseline)
# ----------------------------------------------------------------------
ESSENTIAL_PCT = 5.0         # removal leaves < 5 %  -> "essential"
LOAD_BEARING_PCT = 95.0     # removal leaves < 95 % -> "load-bearing"
FULL_OPEN_BOUND = 1000.0    # bound used when "everything is opened wide"


def ensure_dirs():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
