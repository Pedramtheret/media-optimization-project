"""
diagnostics.py -- "why is growth what it is?" tools (STEP 5, run as needed)

Replaces nine old scripts with one function each:

  old script                         function here
  ---------------------------------  -----------------------------------------
  debug_zero_growth.py               debug_zero_growth()
  check_essential_supply.py          supply_vs_requirement(ev, CRITICAL_SIX)
  nutrient_bottleneck_scan.py        supply_vs_requirement(ev)          (all)
  find_load_bearing_ingredient.py    load_bearing_scan(ev, mode="total")
  find_load_bearing_2.py             load_bearing_scan(ev, mode="share")
  find_missing_from_mrs.py           additions_scan()
  narrow_misc_other.py               narrow_group_report()
  find_additive_essentiality.py      pairwise_removal_scan()
  (new)                              shared_biomass_coefficients()

Two kinds of baseline are used -- they answer different questions:
  * MEDIUM baseline  : your MRS medium at its upper bounds. Answers "does X
                       matter for MY medium?"  (load_bearing, additions)
  * FULL-OPEN        : all 155 exchanges open at 1000. Answers "is X
                       structurally required by the model at all?"
                       (narrow_group, pairwise). Against this backdrop almost
                       anything is replaceable, so "nothing matters" here says
                       little about your medium.

Every function returns a list of rows (so you can put it in a DataFrame or a
figure) and prints a readable table when verbose=True.
"""

import itertools
import re
from collections import defaultdict
from typing import Dict, List, Optional

import composition as comp
import config
from evaluator import bare_id, biomass_coefficient, find_biomass_reaction

# ----------------------------------------------------------------------
# Reference id lists
# ----------------------------------------------------------------------
# The model's own 155-exchange default medium (all exchanges of
# Bifidobacterium_longum_NCC2705.xml). Kept literal so group scans work
# before you trust anything else.
FULL_DEFAULT_MEDIUM_IDS = [
    "EX_12ppd_S(e)", "EX_4abut(e)", "EX_4abz(e)", "EX_4ahmmp(e)", "EX_5fura(e)", "EX_5mthf(e)",
    "EX_7a_czp(e)", "EX_C02528(e)", "EX_HC02191(e)", "EX_HC02192(e)", "EX_HC02193(e)",
    "EX_M01989(e)", "EX_M03134(e)", "EX_ac(e)", "EX_acald(e)", "EX_ade(e)", "EX_adocbl(e)",
    "EX_ala_L(e)", "EX_alaasp(e)", "EX_alagln(e)", "EX_alaglu(e)", "EX_alagly(e)", "EX_alahis(e)",
    "EX_alaleu(e)", "EX_alathr(e)", "EX_anzp(e)", "EX_arab_L(e)", "EX_arabinogal(e)", "EX_arabttr(e)",
    "EX_asn_L(e)", "EX_asp_L(e)", "EX_biomass(e)", "EX_btn(e)", "EX_butam(e)", "EX_ca2(e)",
    "EX_cbl1(e)", "EX_cd2(e)", "EX_cgly(e)", "EX_chlphncl(e)", "EX_cholate(e)", "EX_cl(e)",
    "EX_co2(e)", "EX_cobalt2(e)", "EX_cu2(e)", "EX_cys_L(e)", "EX_czp(e)", "EX_dchac(e)",
    "EX_dextrin(e)", "EX_dgchol(e)", "EX_dhna(e)", "EX_dma(e)", "EX_dpcoa(e)", "EX_drib(e)",
    "EX_etoh(e)", "EX_fcsn(e)", "EX_fe2(e)", "EX_fe3(e)", "EX_fol(e)", "EX_for(e)", "EX_fru(e)",
    "EX_fum(e)", "EX_gal(e)", "EX_galam(e)", "EX_gchola(e)", "EX_glc_D(e)", "EX_glcur(e)",
    "EX_gln_L(e)", "EX_glu_L(e)", "EX_gly(e)", "EX_glyasn(e)", "EX_glyasp(e)", "EX_glyc(e)",
    "EX_glycys(e)", "EX_glygln(e)", "EX_glyglu(e)", "EX_glyleu(e)", "EX_glymet(e)", "EX_glyphe(e)",
    "EX_glypro(e)", "EX_glytyr(e)", "EX_gua(e)", "EX_h(e)", "EX_h2o(e)", "EX_h2s(e)", "EX_hg2(e)",
    "EX_his_L(e)", "EX_hxan(e)", "EX_ile_L(e)", "EX_isomal(e)", "EX_k(e)", "EX_kesto(e)",
    "EX_kestopt(e)", "EX_kestottr(e)", "EX_lac_L(e)", "EX_lactl(e)", "EX_lcts(e)", "EX_leu_L(e)",
    "EX_lys_L(e)", "EX_malt(e)", "EX_malthx(e)", "EX_malttr(e)", "EX_mantr(e)", "EX_melib(e)",
    "EX_met_D(e)", "EX_met_L(e)", "EX_metala(e)", "EX_metsox_S_L(e)", "EX_mg2(e)", "EX_mn2(e)",
    "EX_mqn7(e)", "EX_mqn8(e)", "EX_na1(e)", "EX_nac(e)", "EX_nchlphncl(e)", "EX_nh4(e)",
    "EX_no3(e)", "EX_norval_L(e)", "EX_nzp(e)", "EX_o2(e)", "EX_orot(e)", "EX_pb(e)", "EX_peamn(e)",
    "EX_phe_L(e)", "EX_pi(e)", "EX_pnto_R(e)", "EX_ppi(e)", "EX_pro_L(e)", "EX_pydam(e)",
    "EX_pydx(e)", "EX_pydxn(e)", "EX_raffin(e)", "EX_rib_D(e)", "EX_ribflv(e)", "EX_rmn(e)",
    "EX_ser_L(e)", "EX_so4(e)", "EX_stys(e)", "EX_succ(e)", "EX_sucr(e)", "EX_taur(e)",
    "EX_tchola(e)", "EX_tdchola(e)", "EX_tdechola(e)", "EX_thf(e)", "EX_thm(e)", "EX_thr_L(e)",
    "EX_trp_L(e)", "EX_turan_D(e)", "EX_tyr_L(e)", "EX_urea(e)", "EX_val_L(e)", "EX_xan(e)",
    "EX_xyl_D(e)", "EX_xylottr(e)", "EX_zn2(e)",
]

# The 'misc_other' group as it was when the group scan flagged it (recorded).
MISC_OTHER_IDS = [
    "EX_4abut(e)", "EX_C02528(e)", "EX_HC02191(e)", "EX_HC02192(e)", "EX_HC02193(e)",
    "EX_M01989(e)", "EX_M03134(e)", "EX_butam(e)", "EX_dma(e)", "EX_fcsn(e)",
    "EX_h2s(e)", "EX_met_D(e)", "EX_metsox_S_L(e)", "EX_no3(e)", "EX_norval_L(e)",
    "EX_peamn(e)", "EX_ppi(e)", "EX_taur(e)", "EX_urea(e)",
]

# The six reactions the group/narrow scans isolated (check_essential_supply.py).
CRITICAL_SIX = ["EX_ribflv(e)", "EX_cobalt2(e)", "EX_cu2(e)", "EX_fe2(e)", "EX_zn2(e)", "EX_lys_L(e)"]

# Pantethine / CoA-precursor exchange ids to look for (Schoepping et al. 2021:
# B. animalis BB-12 and B. longum BB-46 need pantethine, not pantothenate).
PANTETHINE_CANDIDATES = ["EX_ptth(e)", "EX_pnto_R(e)", "EX_pan4p(e)", "EX_dpcoa(e)",
                         "EX_4ppan(e)", "EX_4ppcys(e)", "EX_coa(e)"]


# ----------------------------------------------------------------------
# Grouping exchanges into categories
# ----------------------------------------------------------------------
_VITAMINS = {"btn", "fol", "nac", "pnto_R", "pydam", "pydx", "pydxn", "ribflv", "thf", "thm",
             "5mthf", "cbl1", "adocbl", "4abz", "dpcoa", "4ahmmp", "5fura", "7a_czp", "anzp",
             "chlphncl", "nchlphncl", "czp", "nzp"}
_SUGARS_CARBON = {"fru", "gal", "lcts", "sucr", "malt", "dextrin", "raffin", "melib", "arab_L",
                  "xyl_D", "rib_D", "drib", "rmn", "arabinogal", "arabttr", "isomal", "kesto",
                  "kestopt", "kestottr", "malthx", "malttr", "mantr", "stys", "turan_D",
                  "xylottr", "glyc", "glcur", "galam", "ac", "acald", "etoh", "for", "fum",
                  "lac_L", "lactl", "succ", "12ppd_S"}


def categorize_exchange(rxn_id: str) -> str:
    core = bare_id(rxn_id)
    if re.search(r"chol|dchac", core):
        return "bile_acids_and_host_derived"
    if core in {"mqn7", "mqn8", "dhna"}:
        return "menaquinones_and_quinone_precursors"
    if core in {"ca2", "cd2", "cobalt2", "cu2", "fe2", "fe3", "hg2", "mn2", "pb", "zn2"}:
        return "trace_metals"
    if core in {"ade", "gua", "hxan", "xan", "orot"}:
        return "nucleobases_and_related"
    if core in _VITAMINS:
        return "vitamins_and_cofactors_not_in_medium"
    if re.match(r"ala|gly[a-z]|metala|cgly", core) and core not in {"ala_L", "gly"}:
        return "peptides_and_dipeptides"
    if core in _SUGARS_CARBON:
        return "other_sugars_and_carbon"
    return "misc_other"


def build_exchange_groups(medium) -> Dict[str, List[str]]:
    """Exchanges of the default medium NOT covered by `medium`, bucketed by
    category. Built mechanically (a hand-typed version once included
    reactions the medium already covered)."""
    covered = medium.covered_exchange_ids() | {"EX_biomass(e)"}
    groups: Dict[str, List[str]] = {}
    for rid in FULL_DEFAULT_MEDIUM_IDS:
        if rid not in covered:
            groups.setdefault(categorize_exchange(rid), []).append(rid)
    return groups


# ======================================================================
# 1. Zero-growth debugger (staged)
# ======================================================================
def debug_zero_growth(ev) -> None:
    """Use when growth is 0 at the medium's richest point.
      Stage 1  open each uncovered exchange alone           -> single missing nutrient?
      Stage 2  full-open, remove one CATEGORY at a time     -> which category matters?
      Stage 3  full-open, remove one reaction of that group -> exact reaction
      Stage 4  pantethine check (Schoepping et al. 2021)
    """
    growth_ref = ev.measure_reference()
    if 0 < growth_ref < 1e-6:
        print(f"Growth at richest point: {growth_ref!r} -- solver noise, treating as 0.")
        growth_ref = 0.0
    print(f"Growth at richest point: {growth_ref:.4f} g DCW/L")
    if growth_ref > 1e-6:
        print("Nonzero -- not blocked. Move on to the optimization / bottleneck scan.")
        return

    print("\n--- STAGE 1: single uncovered reaction scan ---")
    if ev.find_unlocking_nutrients():
        print("\nAdd the top hit to fixed_open in medium.py and re-run.")
        return

    print("\n--- STAGE 2: group-removal scan (from all 155 open) ---")
    groups = build_exchange_groups(ev.medium)
    group_rows = ev.group_removal_scan(groups)
    damaging = [r for r in group_rows if r[2] < config.ESSENTIAL_PCT]
    if not damaging:
        print("No single group collapses growth -- the requirement is split across categories; "
              "try removing PAIRS of groups.")
        return

    print("\n--- STAGE 3: narrowing flagged group(s) ---")
    for gname, _, pct in damaging:
        print(f"\nNarrowing '{gname}' ({pct:.1f}% of full growth remains without it):")
        ev.narrow_group(groups[gname])

    print("\n--- STAGE 4: pantethine check (Schoepping et al. 2021) ---")
    present = [rid for rid in PANTETHINE_CANDIDATES if rid in ev.model.reactions]
    print(f"   Candidates present: {present or 'none of the guessed ids exist in this model'}")
    if present:
        ev.narrow_group(present)
    else:
        print("   grep the model's reaction list for 'ptth', 'pan4p', 'coa', '4ppan' before "
              "concluding pantethine metabolism is not modeled.")


# ======================================================================
# 2. Supply vs. biomass requirement  (bottleneck scan)
# ======================================================================
def supply_vs_requirement(ev, exchange_ids: Optional[List[str]] = None, x=None, verbose: bool = True):
    """
    For each exchange: what the medium supplies (mmol/L) vs. what the biomass
    equation needs per g DCW (its stoichiometric coefficient -- ground truth).
        max feasible growth from this nutrient alone = supply / need
    The smallest value is the binding bottleneck.

    exchange_ids=None -> first find EVERY individually-essential exchange
    (full-open narrow scan over all exchanges), then compare.

    Guard rail: only says a gap is "closeable" if CITED_RANGE (composition.py)
    holds a literature range for it; otherwise "NEEDS A CITED RANGE".

    Rows: dict(exchange_id, supply, need_per_gDW, max_growth, at_cited_ceiling, status)
    """
    model = ev.model
    biomass = find_biomass_reaction(model)
    if verbose:
        print(f"Biomass reaction: {biomass.id}")

    if exchange_ids is None:
        all_ids = [r.id for r in model.exchanges]
        if verbose:
            print(f"Finding essential exchanges among all {len(all_ids)} (full-open, one at a time) ...")
        exchange_ids = [rid for rid, _, pct in ev.narrow_group(all_ids, verbose=False)
                        if pct < config.ESSENTIAL_PCT]
        if verbose:
            print(f"Found {len(exchange_ids)} individually-essential exchanges.\n")

    x = ev.medium.default_vector() if x is None else x
    totals = ev.medium.aggregate_bounds(x)

    rows = []
    for ex_id in exchange_ids:
        b = bare_id(ex_id)
        supply = totals.get(ex_id, 0.0)
        _, coeff = biomass_coefficient(biomass, b)
        row = dict(exchange_id=ex_id, supply=supply, need_per_gDW=None, max_growth=None,
                   at_cited_ceiling=None, status="not found in biomass equation -- check manually")
        if coeff is not None and coeff > 0:
            # Positive coefficient = the biomass reaction PRODUCES it (e.g. pi from
            # ATP hydrolysis). The old scripts used abs(coeff) and reported pi as
            # the worst bottleneck -- a false alarm.
            row["status"] = f"produced by the biomass reaction (coeff +{coeff:.4g}) -- not a requirement"
        elif coeff is not None:
            need = abs(coeff)
            max_g = supply / need if need else float("inf")
            row.update(need_per_gDW=need, max_growth=max_g)
            if supply <= 0:
                row["status"] = "ZERO SUPPLY -- almost certainly a code bug (id mismatch), not biology"
            elif b in comp.CITED_RANGE and b in comp.MIDPOINT_USED:
                ceiling = max_g * comp.CITED_RANGE[b][1] / comp.MIDPOINT_USED[b]
                row["at_cited_ceiling"] = ceiling
                row["status"] = ("closeable within cited range" if ceiling >= 1.0 else
                                 "STILL SHORT at cited ceiling -- do not exceed the range to force it")
            else:
                row["status"] = "no cited range on file -- find one before changing this weight"
        rows.append(row)
    rows.sort(key=lambda r: r["max_growth"] if r["max_growth"] is not None else float("inf"))

    if verbose:
        print(f"{'exchange id':16s} {'supply':>12s} {'need/gDW':>12s} {'max growth':>12s} {'at ceiling':>12s}  status")
        for r in rows:
            f = lambda v: f"{v:12.4e}" if v is not None else f"{'-':>12s}"
            print(f"{r['exchange_id']:16s} {f(r['supply'])} {f(r['need_per_gDW'])} {f(r['max_growth'])} "
                  f"{f(r['at_cited_ceiling'])}  {r['status']}")
        print("\nIf several unrelated metabolites share the SAME coefficient, it is a templated AGORA2\n"
              "placeholder, not organism-specific data -- see shared_biomass_coefficients().\n"
              "If still short at the cited ceiling: report it as a supplementation requirement beyond\n"
              "plain MRS (same shape as Schoepping et al. 2021's pantethine finding), don't force it.")
    return rows


def shared_biomass_coefficients(model, min_group: int = 3, verbose: bool = True):
    """Groups biomass-equation metabolites by identical coefficient. A big group
    (e.g. 7.8094e-3 for K, Ca, Cl, SO4, Mg, Mn, Zn, Fe, Co, Cu, riboflavin) is the
    signature of a generic cofactor placeholder in the AGORA2 reconstruction."""
    biomass = find_biomass_reaction(model)
    by_coeff = defaultdict(list)
    for met, c in biomass.metabolites.items():
        if c < 0:
            by_coeff[round(abs(c), 10)].append(met.id)
    groups = sorted(((c, ids) for c, ids in by_coeff.items() if len(ids) >= min_group),
                    key=lambda t: -len(t[1]))
    if verbose:
        for c, ids in groups:
            print(f"   coefficient {c:.4e}  shared by {len(ids)}: {', '.join(sorted(ids))}")
    return groups


# ======================================================================
# 3. Which nutrient inside an extract is load-bearing?
# ======================================================================
def load_bearing_scan(ev, component_name: str = "Yeast extract level", mode: str = "share",
                      verbose: bool = True):
    """
    Remove ONE exchange of an extract's profile at a time, on the MEDIUM baseline.

    mode="share" (recommended): remove only THIS extract's contribution to that
        exchange; peptone / meat extract keep theirs. Answers "does yeast
        extract's share of X matter?"
    mode="total": close the whole exchange (all sources). Answers "does X
        matter at all?" -- the older, cruder test.

    Rows: dict(category, exchange_id, growth, pct, share, total)
    """
    medium = ev.medium
    extract = medium.component(component_name)
    x = medium.default_vector()
    i = medium.components.index(extract)
    base = ev.evaluate(x).growth
    if verbose:
        print(f"Baseline growth on the current medium: {base:.4f}  (mode='{mode}')")
    if base <= 1e-9:
        print("Baseline is 0 -- fix that first.")
        return []

    totals = medium.aggregate_bounds(x)
    shares = extract.contribution(x[i])

    def category(rid):
        if rid in comp.AMINO_ACID_EXCHANGES:
            return "amino_acids"
        if rid in comp.NUCLEOBASE_EXCHANGES:
            return "nucleobases"
        return "vitamins_and_trace_metals"

    rows = []
    for rid in extract.profile:
        if rid not in ev.model.reactions:
            continue
        remaining = totals.get(rid, 0.0) - shares[rid] if mode == "share" else 0.0
        g = ev.growth_with_bounds(x, {rid: -remaining if remaining > 0 else 0})
        pct = 100 * g / base
        rows.append(dict(category=category(rid), exchange_id=rid, growth=g, pct=pct,
                         share=shares[rid], total=totals.get(rid, 0.0)))
    rows.sort(key=lambda r: r["pct"])

    if verbose:
        hits = [r for r in rows if r["pct"] < config.LOAD_BEARING_PCT]
        for r in rows:
            if r["pct"] < 99.9:
                flag = "  <-- LOAD-BEARING" if r["pct"] < config.LOAD_BEARING_PCT else ""
                print(f"   [{r['category']}] {r['exchange_id']:18s} -> {r['pct']:5.1f}% of baseline "
                      f"(extract supplied {r['share']:.3e} of {r['total']:.3e}){flag}")
        if not hits:
            print("No single nutrient is load-bearing -- the extract's importance is spread over many\n"
                  "(typically the amino-acid pool), which is a coherent, reportable result.")
    return rows


# ======================================================================
# 4. Would adding something on top of MRS help?
# ======================================================================
def additions_scan(ev, candidate_ids: List[str] = MISC_OTHER_IDS, add_bound: float = 1.0,
                   verbose: bool = True):
    """Add each candidate exchange (at a modest add_bound mmol/L, not 1000) on
    top of the MEDIUM baseline. Rows: dict(exchange_id, name, growth, delta)."""
    x = ev.medium.default_vector()
    base = ev.evaluate(x).growth
    if verbose:
        print(f"Baseline growth on the current medium: {base:.4f}")
    if base <= 1e-9:
        print("Baseline is 0 -- fix that first.")
        return []
    rows = []
    for rid in candidate_ids:
        if rid not in ev.model.reactions:
            continue
        g = ev.growth_with_bounds(x, {rid: -add_bound})
        name = ev.model.reactions.get_by_id(rid).name
        rows.append(dict(exchange_id=rid, name=name, growth=g, delta=g - base))
        if verbose:
            flag = "  <-- HELPS beyond current medium" if g - base > 1e-6 else ""
            print(f"   {rid:20s} ({name:30s}) -> growth = {g:.4f}  (delta = {g - base:+.4f}){flag}")
    if verbose and not any(r["delta"] > 1e-6 for r in rows):
        print("None of these help -- their earlier 'essentiality' was an artifact of the\n"
              "full-open baseline, not a gap in the MRS medium.")
    return rows


# ======================================================================
# 5. Full-open structural checks (model-level, ignores your medium)
# ======================================================================
def narrow_group_report(ev, group_name: str = "misc_other", verbose: bool = True):
    """Which single reaction of a category is essential vs. the FULL-OPEN baseline?"""
    ids = build_exchange_groups(ev.medium).get(group_name, [])
    if verbose:
        print(f"'{group_name}' has {len(ids)} reactions: {ids}\n")
    rows = ev.narrow_group(ids, verbose=verbose)
    for rid, g, pct in rows:
        if pct < config.ESSENTIAL_PCT and verbose:
            rxn = ev.model.reactions.get_by_id(rid)
            print(f"\n   ESSENTIAL: {rid} ({rxn.name}) subsystem={rxn.subsystem!r}\n   {rxn.reaction}")
    return rows


def pairwise_removal_scan(ev, ids: List[str] = MISC_OTHER_IDS, verbose: bool = True):
    """Remove PAIRS of reactions together vs. the FULL-OPEN baseline, looking for
    redundant (additive) essentiality. First tests the sulfur hypothesis
    (h2s + taurine together). Superseded by additions_scan() for questions
    about the MRS medium -- see module docstring."""
    full = ev.growth_full_open()
    if verbose:
        print(f"Full-open baseline growth: {full:.4f}")
    if full <= 1e-9:
        return []
    g = ev.growth_full_open(closed_ids=["EX_h2s(e)", "EX_taur(e)"])
    if verbose:
        print(f"Sulfur hypothesis -- h2s + taurine removed together: {g:.4f} ({100 * g / full:.1f}% of full)\n")
    rows = []
    for pair in itertools.combinations(ids, 2):
        g = ev.growth_full_open(closed_ids=pair)
        rows.append(dict(pair=pair, growth=g, pct=100 * g / full))
    damaging = [r for r in rows if r["pct"] < config.ESSENTIAL_PCT]
    if verbose:
        print(f"{len(rows)} pairs tested, {len(damaging)} collapse growth.")
        for r in damaging:
            print(f"   {r['pair']} -> {r['pct']:.1f}% of full")
    return rows
