# AGORA2 medium cost-optimization pipeline

**Goal:** find the cheapest version of the MRS medium for *B. longum* NCC2705 that keeps at least 90 % of the predicted biomass yield. The method is yield-mode flux balance analysis on the AGORA2 model.

## How the pieces fit

```
composition.py  ->  medium.py  ->  evaluator.py  ->  optimizers.py
 (sheet data,       (9 tunable       (cobra model +     (GA, PSO, DE,
  MW, mmol/L)        ingredients)     medium -> FBA)     NSGA-II, random)
                                          |
                                          +-> diagnostics.py  (why is growth what it is?)
                                          +-> figures.py      (presentation tables)

config.py        all paths and settings
run_pipeline.py  one command line for everything
walkthrough.ipynb  the same steps, one cell at a time, with explanations
MODELING_NOTES.md  sources, history, fixed bugs, open issues  <- read this
```

## Run it

You need Python with `cobra`, `pymoo`, `scipy`, `pandas` and `matplotlib`. Open a terminal in this folder:

```
python run_pipeline.py units          # unit conversions + extract profiles
python run_pipeline.py check          # reference yield + which ingredient is essential
python run_pipeline.py bottleneck     # supply vs. biomass requirement (what limits growth)
python run_pipeline.py optimize       # all optimizers -> results/pareto_front.png, recommended_medium.csv
python run_pipeline.py load-bearing   # which nutrient inside yeast extract matters  (--mode total for the old test)
python run_pipeline.py additions      # would any misc_other exchange help on top of MRS?
python run_pipeline.py diagnose       # zero-growth debugger (only needed if growth = 0)
python run_pipeline.py figures        # regenerate fig1-fig4 in ../../presentation/figures (overwrites them)
```

The model is read from `Hakim project/data/AGORA2_SBML/Bifidobacterium_longum_NCC2705.xml`. On the faculty server, point to it with an environment variable instead of editing code:

```
export AGORA2_MODEL=/path/to/Bifidobacterium_longum_NCC2705.xml
```

## Where the old files went

| Old file | Now |
|---|---|
| media_converted.py | `medium.py` |
| media_components_4 / _5 / _updated.py | deleted; anything not already in media_converted.py was moved to `medium.py` docstring + MODELING_NOTES §2–3 |
| yeast_extract_profile_mmol.py, medium_unit_pipeline.py | `composition.py` |
| gem_evaluator.py | `evaluator.py` |
| optimizers.py | `optimizers.py` (logic unchanged) |
| run_optimization.py | `run_pipeline.py optimize` |
| debug_zero_growth.py | `diagnostics.debug_zero_growth()` |
| check_essential_supply.py, nutrient_bottleneck_scan.py | `diagnostics.supply_vs_requirement()` |
| find_load_bearing_ingredient.py, find_load_bearing_2.py | `diagnostics.load_bearing_scan(mode="total" / "share")` |
| find_missing_from_mrs.py | `diagnostics.additions_scan()` |
| narrow_misc_other.py | `diagnostics.narrow_group_report()` |
| find_additive_essentiality.py | `diagnostics.pairwise_removal_scan()` |
| fdfd.py, fig2.py, fig3.py, fig4.py | `figures.py` (recorded numbers kept, so the presented figures can be reproduced) |

Originals of everything except the deleted media_components versions are in `../_legacy/`.

## Verified (October 2026, against the real NCC2705 model)

- **Exchange bounds:** the new medium gives the same bound as `media_converted.py` on every exchange. The only differences are the two intended fixes (peptone amino acids and nucleobases). A version of the new code with the old bugs put back reproduces the old bounds exactly.
- **Yields:**
  - Reference yield is **0.5716 g DCW/L**, the same as the old code.
  - The essentiality scan gives the same result as the old code.
  - The full-open baseline is 67.398, matching the 67.4 recorded during debugging.
- **Bottleneck scan:** the table matches the Word note row for row. The two exceptions are lysine (peptone now contributes) and pi, which is no longer falsely flagged because it is a biomass product.
- **Notebook:** `walkthrough.ipynb` runs top to bottom.
