"""
composition.py -- raw composition data + unit conversion (STEP 1 of the pipeline)

Merges the old yeast_extract_profile_mmol.py and medium_unit_pipeline.py.

UNITS (yield-mode FBA, Marinos, Kaleta & Waschina 2020, PLOS ONE 15(8):e0236890)
---------------------------------------------------------------------------
  * Defined ingredients (glucose, salts): upper bound in mmol per litre
        mmol/L = g/L / MW * 1000
  * Undefined extracts (yeast/meat extract, peptone): the decision variable
    is GRAMS OF EXTRACT PER LITRE; the profile weight is
        mmol nutrient per g extract = mass fraction (g/g) / MW * 1000
    so  weight * x  gives mmol/L, comparable to every other component.
  * FBA objective = biomass YIELD (g DCW per litre), NOT a growth rate (h^-1).

All composition numbers below are mass fractions (g nutrient / g extract).
Molecular weights: PubChem (Kim et al. 2019, Nucleic Acids Res 47:D1102).
See MODELING_NOTES.md for where each number came from and its history.
"""

from typing import Dict

# ----------------------------------------------------------------------
# Molecular weights (g/mol). One table for the whole pipeline.
# ----------------------------------------------------------------------
MW_G_PER_MOL: Dict[str, float] = {
    # amino acids (free acid forms)
    "ala_L": 89.09, "arg_L": 174.20, "asn_L": 132.12, "asp_L": 133.10,
    "cys_L": 121.16, "gln_L": 146.14, "glu_L": 147.13, "gly": 75.07,
    "his_L": 155.16, "ile_L": 131.17, "leu_L": 131.17, "lys_L": 146.19,
    "met_L": 149.21, "phe_L": 165.19, "pro_L": 115.13, "ser_L": 105.09,
    "thr_L": 119.12, "trp_L": 204.23, "tyr_L": 181.19, "val_L": 117.15,
    # B-vitamins / cofactors
    "thm": 337.27, "ribflv": 376.36, "pnto_R": 219.23, "pydxn": 169.18,
    "pydx": 167.16, "pydam": 168.19, "nac": 123.11, "cbl1": 1355.37,
    "fol": 441.40, "btn": 244.31, "thf": 445.43, "5mthf": 459.46,
    "adocbl": 1579.61, "4abz": 137.14, "dpcoa": 767.55,
    # trace metals (atomic weights -- these are ions)
    "zn2": 65.38, "fe2": 55.85, "fe3": 55.85, "mn2": 54.94,
    "cobalt2": 58.93, "cu2": 63.55,
    # nucleobases (+ orotate, a pyrimidine precursor grouped with them)
    "ade": 135.13, "gua": 151.13, "hxan": 136.11, "xan": 152.11, "orot": 156.10,
    # defined ingredients. NOTE: "pi" = 174.18 is the MW of K2HPO4 (the salt),
    # the others are the MW of the ION -- see MODELING_NOTES.md "open issues".
    "glc_D": 180.16, "pi": 174.18, "nh4": 18.04, "ac": 60.05,
    "na1": 22.99, "mg2": 24.31, "so4": 96.06,
}


def g_per_L_to_mmol_per_L(g_per_L: float, met_id: str) -> float:
    """Recipe concentration (g/L) -> mmol/L. Used for defined ingredients."""
    return g_per_L / MW_G_PER_MOL[met_id] * 1000.0


def mass_fraction_to_mmol_per_g(mass_fraction: float, met_id: str) -> float:
    """Mass fraction (g/g extract) -> mmol per g extract. Used for extracts."""
    return mass_fraction / MW_G_PER_MOL[met_id] * 1000.0


def to_exchange_profile(*mass_fraction_dicts: Dict[str, float], scale: float = 1.0) -> Dict[str, float]:
    """Merge {bare_id: g/g} dicts into {"EX_<id>(e)": mmol/g extract}.

    This is the ONLY place an "EX_...(e)" id is built from a bare id.
    Never pass its output through it again (that was the old
    "EX_EX_ala_L(e)(e)" double-wrapping bug).
    """
    profile: Dict[str, float] = {}
    for d in mass_fraction_dicts:
        for met_id, frac in d.items():
            assert not met_id.startswith("EX_"), f"{met_id!r} is already an exchange id"
            profile[f"EX_{met_id}(e)"] = mass_fraction_to_mmol_per_g(frac * scale, met_id)
    return profile


# ======================================================================
# YEAST EXTRACT  (yeast_extract_composition.xlsx -- yellow cells)
# ======================================================================
# Amino acids, g/g. asn_L and gln_L are absent from vendor sheets (acid
# hydrolysis destroys amide side chains) and were added separately.
YEAST_AMINO_ACIDS: Dict[str, float] = {
    "ala_L": 4.8 / 100, "arg_L": 3.2 / 100, "asn_L": 4 / 100,   "gln_L": 5 / 100,
    "asp_L": 6.5 / 100, "cys_L": 0.6 / 100, "glu_L": 11.5 / 100, "gly": 3 / 100,
    "his_L": 1.4 / 100, "ile_L": 3.1 / 100, "leu_L": 4.2 / 100,  "lys_L": 4.6 / 100,
    "met_L": 0.9 / 100, "phe_L": 2.6 / 100, "pro_L": 2.3 / 100,  "ser_L": 2.4 / 100,
    "thr_L": 2.6 / 100, "trp_L": 0.9 / 100, "tyr_L": 1.1 / 100,  "val_L": 4.1 / 100,
}
# NOTE: this AGORA2 model has no EX_arg_L(e) reaction, so arginine is
# carried in the profile but never reaches the model.

# B-vitamins, g/g (sheet values are mg/100 g -> / 1e6 ... as in the original code).
# The last 5 entries have no measured value: kept far below the measured
# vitamins on purpose ("present but not quantified").
YEAST_VITAMINS: Dict[str, float] = {
    "thm": 21e-6, "ribflv": 150e-6, "pnto_R": 105e-6, "pydxn": 24e-6,
    "pydx": 70e-6, "pydam": 70e-6, "nac": 600e-6, "cbl1": 3e-6,
    "fol": 6e-6, "btn": 4e-6,
    "thf": 0.002e-6, "5mthf": 0.002e-6, "adocbl": 0.01e-6, "4abz": 0.002e-6, "dpcoa": 0.002e-6,
}

# Trace metals, mg/100 g dw -> g/g (/ 100 000). fe3 and mn2 used to divide
# by 10 000 (10x too high) -- fixed.  # FE2 was 1.76
YEAST_TRACE_METALS: Dict[str, float] = {
    "zn2": 13.6 / 100000, "fe2": 50 / 100000, "fe3": 1.76 / 100000, "mn2": 8 / 100000,
}

# Cobalt and copper from the composition sheet (Tao et al., mg/100 g dw).
# CURRENTLY NOT USED in the yeast profile: even at the top of the cited range
# yeast extract cannot close the cobalt2 bottleneck, so Co2+/Cu2+ are given
# as a fixed 0.008 mmol/L allowance in medium.py instead. Kept here so the
# data is not lost; set INCLUDE_YEAST_CO_CU = True to put them back.
YEAST_CO_CU: Dict[str, float] = {"cobalt2": 5 / 100000, "cu2": 5 / 100000}  #initially 0.05 and 0.3
INCLUDE_YEAST_CO_CU = True

# Nucleobases, g/g. PLACEHOLDER -- no source quantifies them for either
# extract. (The old code passed the molecular weights in here by mistake,
# i.e. ~1000 mmol/g = effectively unlimited.) 1e-4 g/g each is the last
# explicit placeholder used (media_components_updated.py).
NUCLEOBASES: Dict[str, float] = {"ade": 1e-4, "gua": 1e-4, "hxan": 1e-4, "xan": 1e-4, "orot": 1e-4}

# ======================================================================
# MEAT EXTRACT  -- vendor sheets: peptides/amino acids, nucleotides
# (inosine/inosinic acid named as characteristic), "some" vitamins,
# NO trace metals named. Same amino-acid composition as yeast (assumption).
# ======================================================================
MEAT_VITAMIN_FACTOR = 0.3     # "some vitamins": 30 % of yeast extract's level
MEAT_NUCLEOBASE_FACTOR = 2.0  # nucleotides characteristic of meat extract: 2x yeast

# ======================================================================
# PEPTONE -- partial protein hydrolysate: amino acids only, no vitamin/mineral
# profile. Uses the yeast amino-acid composition (assumption, no peptone sheet).
# ======================================================================


# ----------------------------------------------------------------------
# THE PROFILES used by medium.py  (units: mmol nutrient / g extract)
# ----------------------------------------------------------------------
_yeast_parts = [YEAST_AMINO_ACIDS, YEAST_VITAMINS, YEAST_TRACE_METALS, NUCLEOBASES]
if INCLUDE_YEAST_CO_CU:
    _yeast_parts.append(YEAST_CO_CU)

YEAST_EXTRACT_PROFILE = to_exchange_profile(*_yeast_parts)

MEAT_EXTRACT_PROFILE = {
    **to_exchange_profile(YEAST_AMINO_ACIDS),
    **to_exchange_profile(YEAST_VITAMINS, scale=MEAT_VITAMIN_FACTOR),
    **to_exchange_profile(NUCLEOBASES, scale=MEAT_NUCLEOBASE_FACTOR),
}

PEPTONE_PROFILE = to_exchange_profile(YEAST_AMINO_ACIDS)

# Exchange-id groups, handy for diagnostics / readable output
AMINO_ACID_EXCHANGES = list(to_exchange_profile(YEAST_AMINO_ACIDS))
NUCLEOBASE_EXCHANGES = list(to_exchange_profile(NUCLEOBASES))


# ======================================================================
# DEFINED INGREDIENTS: recipe g/L -> upper bound in mmol/L
#   (ingredient, g/L, MW key used for the conversion)
# ======================================================================
RECIPE_G_PER_L = {
    "glucose":   (27.36, "glc_D"),  # Cheng et al. 2025 optimized recipe
    "K2HPO4":    (2.0,   "pi"),
    "NH4 (triammonium citrate)": (2.0, "nh4"),
    "Na acetate": (5.0,  "ac"),
    "MgSO4":     (0.8,   "mg2"),
    "MnSO4":     (0.09,  "mn2"),
}
UB_MMOL_PER_L = {name: g_per_L_to_mmol_per_L(gl, mw) for name, (gl, mw) in RECIPE_G_PER_L.items()}

# Extract doses (g/L) used as upper bounds of the extract decision variables
EXTRACT_UB_G_PER_L = {"peptone": 10.0, "meat extract": 8.0, "yeast extract": 20.0}


# ======================================================================
# CITED RANGES -- used by the bottleneck scan to say whether a gap can be
# closed WITHOUT leaving the literature range. Same basis as the midpoint
# used for the profile weight. Add rows only when you can cite them.
# ======================================================================
CITED_RANGE = {             # bare_id: (low, high)
    "cobalt2": (0.03, 0.07),     # Tao et al., mg/100 g dw
    "cu2":     (0.221, 0.356),   # Tao et al., mg/100 g dw
    "zn2":     (4.6, 22.6),      # Tao et al., mg/100 g dw
    "ribflv":  (80, 120),        # mg/kg (Sigma A1552 spec)
}
MIDPOINT_USED = {"cobalt2": 0.05, "cu2": 0.3, "zn2": 13.6, "ribflv": 100}


# ----------------------------------------------------------------------
# Human-readable report (what the two old modules printed)
# ----------------------------------------------------------------------
def conversion_report(yeast_dose_g_per_L: float = 19.524) -> None:
    print("Defined ingredients: recipe g/L -> upper bound mmol/L")
    for name, (gl, mw_key) in RECIPE_G_PER_L.items():
        print(f"   {name:28s} {gl:8.3f} g/L  / {MW_G_PER_MOL[mw_key]:7.2f} ({mw_key:5s}) "
              f"-> {UB_MMOL_PER_L[name]:9.3f} mmol/L")

    print(f"\nYeast extract profile ({len(YEAST_EXTRACT_PROFILE)} exchanges), "
          f"mmol/g and supply at {yeast_dose_g_per_L} g/L (Cheng et al.):")
    for ex_id, w in sorted(YEAST_EXTRACT_PROFILE.items(), key=lambda kv: -kv[1]):
        print(f"   {ex_id:16s} {w:14.6e} mmol/g   {w * yeast_dose_g_per_L:14.6e} mmol/L")
    print("\nSanity: amino acids ~0.03-0.8 mmol/g; vitamins / metals many orders lower.\n"
          "That gap is real biology as long as everything is on the same mmol/g basis.")


if __name__ == "__main__":
    conversion_report()
