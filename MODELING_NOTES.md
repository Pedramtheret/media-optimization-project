# Modeling notes: why the code looks the way it does

This file keeps the reasoning, sources and history that used to be scattered across docstrings in about 20 scripts. If something in the code surprises you, check here first.

---

## 1. Units: yield mode, not rate mode

**Source:** Marinos G, Kaleta C, Waschina S (2020). "Defining the nutritional input for genome-scale metabolic models: A roadmap." *PLOS ONE* 15(8):e0236890 (see their "Step 5").

| | Rate mode | Yield mode (**what we use**) |
|---|---|---|
| Exchange bound | mmol/gDW/h, from uptake **kinetics** (Monod / Michaelis–Menten) | mmol/L, the total amount in the flask (from MW only) |
| FBA objective | growth rate (h⁻¹) | biomass yield (g DCW per L of medium) |
| Example | COBRA glucose ≈ 18.5 mmol/gDW/h, a kinetic number | 27.36 g/L glucose → 151.9 mmol/L |

- **Root cause of the zero-growth problem:** g/L concentrations were used directly as mmol/gDW/h bounds. That looks fine for bulk nutrients and fails completely for trace vitamins and metals.
- We use yield mode because it needs only molecular weights (PubChem; Kim et al. 2019, *Nucleic Acids Res* 47:D1102). No uptake kinetics have been measured for B. longum.
- **Therefore `growth` / `growth_ref` is a yield in g DCW/L, not h⁻¹.**
- **External sanity check (still to do):** compare the predicted yield with Cheng et al.'s reported CFU/mL, or your own OD600, converted to g DCW/L. Marinos et al. predicted 1.54 g/L for E. coli on LB against about 1.5 g/L from OD600. Conversion factors are in BioNumbers (Milo et al. 2010, *Nucleic Acids Res* 38:D750).
- **Real h⁻¹ predictions** would need measured time courses for calibration (q_s = μ / Y_x/s). The closest precedent is Teusink et al. 2006, *J Biol Chem* 281:40041 (L. plantarum WCFS1 on a complex medium). Do not use literature guesses here; that just moves the "arbitrary number" problem one layer deeper.

## 2. Composition data and its history

### Current values (`composition.py`)

These come from `yeast_extract_composition.xlsx` (the yellow cells).

- **Amino acids:** g/100 g → g/g. asn_L and gln_L were added separately, because acid hydrolysis in vendor amino acid analysis destroys amide side chains.
- **Vitamins:** thm 21, **ribflv 150**, pnto_R 105, pydxn 24, pydx 70, pydam 70, nac 600, cbl1 3, fol 6, btn 4 (×10⁻⁶ g/g). Five unquantified cofactors are kept deliberately tiny.
  - ⚠ The Word note "Upper bound conversion…" and `media_components_updated.py` used **ribflv 125**. The figure-4 numbers were produced with 125. The latest code uses 150. Pick one and record why.
- **Trace metals (mg/100 g dw):** Zn 13.6, Fe 1.76 (used for both fe2 and fe3), Mn 8. Cobalt 0.05 and Cu 0.3 (Tao et al.) are kept in `YEAST_CO_CU` but are currently **not used**; see §5.

### Cited ranges from earlier versions (v4/v5)

These are kept so they are not lost.

- **Yeast extract, Sigma A1552 spec sheet (mg/kg):** B1 100–120, B2 80–120, B5 120–200, B6 60–80, niacin 900–1100, B12 0.005–0.015 (5–15 µg/kg).
- **Yeast extract, brewer's spent yeast paper (Ferreira et al.-type source, mg/100 g dw):** Zn 11.9, Fe 1.76, Mn 0.564. Co and Cu were named only as "trace elements present".
- **Protein content:** 66.8–76.3 g/100 g (midpoint 71.5).
- **Meat extract (Sigma, Gibco and HiMedia sheets):** peptides, amino acids and nucleotides (inosine and inosinic acid named as characteristic), organic acids, minerals and "some" vitamins. **No trace metals are named.** That is why meat extract has no metals in the model.
- **Bottleneck-scan ranges (Tao et al., mg/100 g dw):** Co 0.03–0.07, Cu 0.221–0.356, Zn 4.6–22.6; riboflavin 80–120 mg/kg.

### Version history of the medium module

All older versions were deleted; this is the useful history.

| Version | Change | Why |
|---|---|---|
| v2 | Uniform weight 1.0 for everything | — |
| v3 | Literature-based extract profiles; menaquinone removed; Na tied to sodium acetate | See §3 |
| v3 → v3.1 bug | Vitamin and metal mg/kg values scaled by an arbitrary factor, so niacin was weighted **equal to total amino acids (a 72× error)**. Yeast extract got dragged to its ceiling. | Fixed by putting everything on one g/100 g basis |
| v3.1 bug | Splitting 71.5 g protein evenly over 19 amino acids gave about 3.76 per amino acid, 3.76× peptone's 1.0. The optimizer then burned amino acids as the main carbon source (ASPTA, ALATA_L and PYK dominated the flux report). | v4 anchored yeast amino acids to peptone's 1.0 |
| v5 | Yeast extract ub 5 → **1.0** | **Bundling:** yeast extract is needed anyway for Zn/Fe/Co/Cu/riboflavin, so its amino acids come "for free" and it always beats peptone. Real MRS uses peptone 10 g/L against yeast extract 5 g/L. |
| updated | Real composition-sheet mass fractions; yeast ub 1000 | — |
| converted (current) | mmol/g profiles, mmol/L bounds (yield mode); yeast ub **20 g/L** (between MRS 4–5 g/L and Cheng et al.'s 19.524 g/L) | §1 |

## 3. Medium design decisions

- **Menaquinone (mqn7, mqn8, dhna) is not supplied.** No MRS ingredient contains it, and no extract source names it. Schoepping et al. 2021 had to add menaquinone-4 separately to a defined medium.
- **Sodium** comes 1:1 from sodium acetate, plus a background allowance with three settings:
  - `none`: no background sodium.
  - `low`: 1.0 (now mmol/L).
  - `unconstrained`: 1000. This setting deliberately reproduces the old artifact as a control.
- **Ca²⁺, K⁺ and Cl⁻** are left free at 1000. Ca was "unresolved" in early debugging, with no evidence it is an artifact.
- **O₂ is closed** because B. longum is anaerobic.
- **Summing:** when several extracts supply the same exchange, `CultureMedium` adds their contributions. An early bug overwrote one with another.

## 4. Debugging history (findings to keep)

1. **Penalty-method optimizer:** when growth was 0 everywhere, cost + penalty collapsed to cost + a constant, so the optimizer just minimized cost. This was replaced by real constraints (`optimizers.py`).
2. **Zero growth.** The group scan, run from all 155 exchanges open (growth about 67.4 at the time in rate units, confirmed again as 67.398), flagged **trace_metals** and **misc_other**. Narrowing gave six critical exchanges: **ribflv, cobalt2, cu2, fe2, zn2, lys_L**.
3. **Silent-failure signature:** if all essential nutrients show supply = 0 at once, the cause is a code or ID bug, not scarcity. This is how the "EX_EX_…(e)(e)" double-wrapping was found.
4. **Other fixed bugs:** a trailing space in `"arg_L "`; missing asn_L and gln_L; fe3 and mn2 divided by 10,000 instead of 100,000.
5. **misc_other is a dead end:** none of its 19 reactions helps on top of MRS (`additions_scan`). None is essential alone, and no pair is essential (171 pairs), even against the full-open baseline. Its earlier "essentiality" was an artifact of the full-open baseline.
6. **Pantethine:** Schoepping et al. 2021 found that B. animalis BB-12 and B. longum BB-46 need pantethine rather than pantothenate. None of the guessed pantethine IDs exist in this model.
7. **AGORA2 biomass placeholder:** coefficient 7.8094×10⁻³ is shared by **19** biomass metabolites in biomass525. They are K, Ca, Cl, SO₄, Mg, Mn, Zn, Fe²⁺, Fe³⁺, Co, Cu, riboflavin, ACP, SAM, CoA, FAD, NAD, NADP and PLP. This is a templated cofactor term, not organism-specific data (Magnúsdóttir et al. 2016; Heinken et al. 2023). Interpret any limit set by these coefficients with care. `diagnostics.shared_biomass_coefficients()` prints this.
8. **Cobalt bottleneck:**
   - With cobalt supplied only by yeast extract, the maximum feasible growth was 0.0217 (figure 4).
   - Even at the top of the cited cobalt range this stays far short.
   - The current workaround is a fixed 0.008 mmol/L allowance for Co and Cu (§5). That makes the cobalt-only limit 1.02.

## 5. Open issues (need your decision; not changed in the cleanup)

1. **Cost units.** `cost_per_unit` values were not rescaled when defined ingredients switched from g/L to mmol/L. The same 0.0148 for glucose was used when ub was 27 g/L. If the prices are per gram, defined-ingredient costs are now wrong by a factor of 1000/MW. For glucose that is about 5.6× too high. Extract costs are fine because they are still per g/L. Check against `mrs_component_pricing.xlsx`.
2. **Salt vs. ion molecular weight.** These upper bounds divide the salt's g/L by the ion's MW:

   | Ingredient | MW used | Salt MW | Effect |
   |---|---|---|---|
   | Triammonium citrate 2 g/L | NH₄⁺ (18.04) | 243.2, with 3 NH₄⁺ | 111 mmol/L instead of 24.7 |
   | Sodium acetate 5 g/L | acetate (60.05) | 82.03 | — |
   | MgSO₄ 0.8 g/L | Mg (24.31) | — | — |
   | MnSO₄ 0.09 g/L | Mn (54.94) | — | — |

   K₂HPO₄ correctly uses the salt MW (174.18).
3. **Co and Cu fixed bound of 0.008 mmol/L.** It is not tied to any ingredient and costs nothing. Either cost it as a defined supplement (e.g. CoCl₂) or report it as a supplementation requirement beyond MRS.
4. **Nucleobases** use a placeholder of 1e-4 g/g each (meat extract 2×). No source quantifies them. At the richest medium, growth is the same with this placeholder as with the old effectively-unlimited value.
5. **Iron:** fe2 and fe3 each get the full 1.76 mg/100 g, so total iron is counted twice.
6. **Peptone and meat extract amino acids** borrow the yeast extract composition, because there is no peptone or meat sheet.
7. **arg_L** is in the profiles, but this model has no `EX_arg_L(e)` (the evaluator warns about it).
8. **Pantothenate (pnto_R)** is load-bearing in the medium-baseline scan: removing yeast extract's share leaves 12.9 % of growth. It has no cited range on file and is not among the "critical six", because in the full-open scan dpcoa can replace it.

## 6. Fixed during this cleanup (October 2026)

| Bug | Effect before | Fix |
|---|---|---|
| Peptone profile double-wrapped (`_uniform_profile(PEPTONE_PROFILE_MMOL_PER_G)` → `EX_EX_ala_L(e)(e)`) | **Peptone supplied nothing.** That is why it was always "100 %, no effect". | Uses the mmol/g profile directly. Lysine supply goes from 8.81 to 11.96 mmol/L. |
| Nucleobase molecular weights used as mass fractions | 36,000 mmol/L of each nucleobase (effectively unlimited) | Explicit placeholder (§5.4), giving 0.02–0.03 mmol/L |
| Bottleneck scan used `abs(coefficient)` | **pi was reported as the worst bottleneck (0.287)**, but pi is a *product* of biomass525 (+39.99) | Positive coefficients are now reported as "produced, not a requirement" |
| `find_load_bearing_2.py` imported names that don't exist | ImportError; the script never ran | Merged into `load_bearing_scan(mode="share")` |
| `find_load_bearing_ingredient.py` category lists double-wrapped | Every nutrient was labeled "vitamins_and_trace_metals" | Fixed |
| `medium_unit_pipeline.py` printed on import; MW table duplicated in two files; unused constants (NA_UB, SULFATE_UB, MNSULFATE_UB, OVERALSULFATE_UB, mn2_salt) | — | One table, a report function, no import side effects |
| Labels said "h⁻¹" | Wrong unit | Now g DCW/L |
| No check for IDs missing from the model | Typos were dropped silently | `GEMEvaluator` warns when it is created |

**Result of the fixes on the current medium:** reference yield is still **0.5716 g DCW/L** and the essentiality scan is unchanged. None of the fixed bugs was limiting growth at the richest point. They do matter for the optimizer: peptone can now actually substitute for yeast extract's amino acids.
