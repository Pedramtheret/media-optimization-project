"""
evaluator.py -- model + medium -> growth and cost (STEP 3 of the pipeline)

GEMEvaluator wraps a cobra model and a CultureMedium. Every optimizer and
every diagnostic calls the same `evaluate(x)`.

"growth" here is the FBA objective value. In yield mode (our bounds are in
mmol/L) it is a biomass YIELD in g DCW per litre of medium, NOT a growth
rate in h^-1.
"""

import warnings
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import cobra

import config


def load_model(path=None) -> cobra.Model:
    path = config.MODEL_PATH if path is None else path
    print(f"Loading model: {path}")
    return cobra.io.read_sbml_model(str(path))


# ----------------------------------------------------------------------
# Biomass-equation helpers (used by the supply-vs-requirement scan)
# ----------------------------------------------------------------------
def find_biomass_reaction(model):
    """The objective reaction (biomass525 for this AGORA2 model)."""
    for rxn in model.reactions:
        if rxn.objective_coefficient != 0:
            return rxn
    for rxn in model.reactions:
        if "biomass" in rxn.id.lower():
            return rxn
    raise RuntimeError("No biomass/objective reaction found -- inspect model.objective manually.")


def biomass_coefficient(biomass_rxn, bare_id) -> Tuple[Optional[str], Optional[float]]:
    """Stoichiometric coefficient of a metabolite in the biomass equation
    (= mmol required per g DCW). Tries common compartment suffixes."""
    for suffix in ["_c", "[c]", "_c0", ""]:
        for met, coeff in biomass_rxn.metabolites.items():
            if met.id == f"{bare_id}{suffix}":
                return met.id, coeff
    return None, None


def bare_id(exchange_id: str) -> str:
    """'EX_cobalt2(e)' -> 'cobalt2'"""
    return exchange_id[3:-3]


# ----------------------------------------------------------------------
@dataclass
class EvalResult:
    growth: float
    cost: float
    feasible: bool   # solver status was optimal


class GEMEvaluator:
    def __init__(self, model, medium, growth_ref: float = None):
        """
        growth_ref : reference biomass yield (100 %), normally measured on
                     the richest medium with measure_reference().
        """
        self.model = model
        self.medium = medium
        self.growth_ref = growth_ref

        # Guard rail: catches typos / double-wrapped ids ("EX_EX_ala_L(e)(e)")
        # that would otherwise be silently dropped.
        missing = medium.ids_missing_from(model)
        if missing:
            warnings.warn(f"{len(missing)} medium exchange id(s) are not in the model and will be "
                          f"ignored: {missing}", stacklevel=2)

    # ------------------------------------------------------------------
    # Core
    # ------------------------------------------------------------------
    def _solve(self, m) -> float:
        sol = m.optimize()
        return (sol.objective_value or 0.0) if sol.status == "optimal" else 0.0

    def evaluate(self, x) -> EvalResult:
        """Apply medium x, solve FBA, return growth + cost."""
        with self.model as m:              # bounds revert automatically
            self.medium.apply_to_model(m, x)
            sol = m.optimize()
            feasible = sol.status == "optimal"
            growth = (sol.objective_value or 0.0) if feasible else 0.0
        return EvalResult(growth=growth, cost=self.medium.cost(x), feasible=feasible)

    def measure_reference(self, x=None) -> float:
        """Growth at x (default: richest medium), stored as growth_ref."""
        x = self.medium.default_vector() if x is None else x
        self.growth_ref = self.evaluate(x).growth
        return self.growth_ref

    def growth_fraction(self, x) -> float:
        if not self.growth_ref:
            raise ValueError("growth_ref not set -- call measure_reference() first")
        return self.evaluate(x).growth / self.growth_ref

    def growth_with_bounds(self, x, overrides: Dict[str, float]) -> float:
        """Growth at medium x, with some exchange lower bounds overridden.
        overrides = {exchange_id: lower_bound}  (uptake is negative)."""
        with self.model as m:
            self.medium.apply_to_model(m, x)
            for rid, lb in overrides.items():
                if rid in m.reactions:
                    m.reactions.get_by_id(rid).lower_bound = lb
            return self._solve(m)

    def growth_full_open(self, closed_ids=(), bound: float = config.FULL_OPEN_BOUND) -> float:
        """Growth with EVERY exchange open at `bound`, except closed_ids (set to 0).
        This ignores the medium entirely -- the model's own 155-exchange default."""
        with self.model as m:
            for rxn in m.exchanges:
                rxn.lower_bound = -bound
            for rid in closed_ids:
                if rid in m.reactions:
                    m.reactions.get_by_id(rid).lower_bound = 0
            return self._solve(m)

    # ------------------------------------------------------------------
    # Component essentiality: set one component to its lb, rest at ub
    # ------------------------------------------------------------------
    def essentiality_scan(self) -> List[Tuple[str, float, float]]:
        """(name, growth, % of ref) sorted most damaging first.
        Large drop = essential; ~no drop = not limiting, could be dropped."""
        if not self.growth_ref:
            self.measure_reference()
        base = self.medium.default_vector()
        rows = []
        for i, c in enumerate(self.medium.components):
            x = list(base)
            x[i] = c.lb
            g = self.evaluate(x).growth
            rows.append((c.name, g, 100.0 * g / self.growth_ref))
        rows.sort(key=lambda r: r[2])
        return rows

    # ------------------------------------------------------------------
    # Local sensitivity around a solution (forward finite differences)
    # ------------------------------------------------------------------
    def sensitivity_analysis(self, x_star, rel_step: float = 0.05):
        """(name, d growth/dx, d cost/dx) sorted by |d growth| descending."""
        base = self.evaluate(x_star)
        rows = []
        for i, c in enumerate(self.medium.components):
            step = rel_step * (c.ub - c.lb if c.ub > c.lb else 1.0)
            x = list(x_star)
            x[i] = min(c.ub, x[i] + step)
            pert = self.evaluate(x)
            rows.append((c.name, (pert.growth - base.growth) / step, (pert.cost - base.cost) / step))
        rows.sort(key=lambda r: -abs(r[1]))
        return rows

    # ------------------------------------------------------------------
    # Flux report (+ tryptophan / kynurenine flag for the thesis tie-in)
    # ------------------------------------------------------------------
    def top_flux_report(self, x, n: int = 15, exclude_exchanges: bool = False):
        with self.model as m:
            self.medium.apply_to_model(m, x)
            sol = m.optimize()
            if sol.status != "optimal":
                return [], []
            rows = []
            exchanges = set(m.exchanges)
            for rxn in m.reactions:
                if exclude_exchanges and rxn in exchanges:
                    continue
                f = sol.fluxes.get(rxn.id, 0.0)
                if abs(f) >= 1e-9:
                    rows.append((rxn.id, rxn.name, getattr(rxn, "subsystem", "") or "", f))
        rows.sort(key=lambda r: -abs(r[3]))
        trp = [r for r in rows if "trp" in r[0].lower() or "kyn" in r[0].lower()
               or "trp" in (r[1] or "").lower() or "kynurenine" in (r[1] or "").lower()]
        return rows[:n], trp

    # ------------------------------------------------------------------
    # Zero-growth diagnostics (used by diagnostics.debug_zero_growth)
    # ------------------------------------------------------------------
    def find_unlocking_nutrients(self, x=None, candidate_bound: float = config.FULL_OPEN_BOUND,
                                 verbose: bool = True):
        """Open each exchange the medium does NOT cover, one at a time, on top
        of medium x. Returns [(exchange_id, growth)] for those that raise growth."""
        x = self.medium.default_vector() if x is None else x
        covered = self.medium.covered_exchange_ids()
        all_ids = [r.id for r in self.model.exchanges]
        uncovered = [rid for rid in all_ids if rid not in covered]
        baseline = self.evaluate(x).growth
        if verbose:
            print(f"Baseline growth at the richest medium: {baseline:.4f}")
            print(f"Medium covers {len(covered)} of {len(all_ids)} exchanges -- testing the other "
                  f"{len(uncovered)} one at a time...")
        hits = []
        for rid in uncovered:
            g = self.growth_with_bounds(x, {rid: -candidate_bound})
            if g > baseline + 1e-9:
                hits.append((rid, g))
                if verbose:
                    print(f"   {rid:20s} {self.model.reactions.get_by_id(rid).name:35s} "
                          f"-> growth = {g:.4f}   <-- UNLOCKS GROWTH")
        hits.sort(key=lambda h: -h[1])
        if verbose and not hits:
            print("   No single uncovered reaction unlocks growth -- two or more nutrients are "
                  "probably required together. Use group_removal_scan().")
        return hits

    def group_removal_scan(self, groups: Dict[str, List[str]], candidate_bound: float = config.FULL_OPEN_BOUND,
                           verbose: bool = True):
        """Start from ALL exchanges open, close one GROUP at a time.
        Returns [(group, growth, % of full)] most damaging first."""
        full = self.growth_full_open(bound=candidate_bound)
        if verbose:
            print(f"Full-open baseline (every exchange at {candidate_bound}): growth = {full:.4f}")
        if full <= 1e-9:
            print("   WARNING: growth is ~0 even fully open -- check you loaded the right model file.")
            return []
        grouped = {rid for ids in groups.values() for rid in ids}
        ungrouped = [r.id for r in self.model.exchanges if r.id not in grouped]
        if ungrouped and verbose:
            print(f"   NOTE: {len(ungrouped)} exchanges are in no group and stay open: "
                  f"{ungrouped[:10]}{' ...' if len(ungrouped) > 10 else ''}")
        rows = []
        for gname, ids in groups.items():
            g = self.growth_full_open(closed_ids=ids, bound=candidate_bound)
            pct = 100.0 * g / full
            rows.append((gname, g, pct))
            if verbose:
                flag = "  <-- REMOVING THIS GROUP KILLS GROWTH" if pct < config.ESSENTIAL_PCT else ""
                print(f"   remove '{gname}':  growth = {g:.4f}  ({pct:5.1f}% of full){flag}")
        rows.sort(key=lambda r: r[2])
        return rows

    def narrow_group(self, reaction_ids: List[str], candidate_bound: float = config.FULL_OPEN_BOUND,
                     verbose: bool = True):
        """Start from ALL exchanges open, close ONE reaction at a time.
        Returns [(exchange_id, growth, % of full)] most damaging first."""
        full = self.growth_full_open(bound=candidate_bound)
        if full <= 1e-9:
            print("Full-open baseline is 0 -- check model consistency first.")
            return []
        rows = []
        for rid in reaction_ids:
            g = self.growth_full_open(closed_ids=[rid], bound=candidate_bound)
            pct = 100.0 * g / full
            rows.append((rid, g, pct))
            if verbose:
                name = self.model.reactions.get_by_id(rid).name if rid in self.model.reactions else "?"
                flag = "  <-- ESSENTIAL (on its own)" if pct < config.ESSENTIAL_PCT else ""
                print(f"   remove {rid:18s} ({name:30s}) -> growth = {g:.4f}  ({pct:5.1f}% of full){flag}")
        rows.sort(key=lambda r: r[2])
        return rows
