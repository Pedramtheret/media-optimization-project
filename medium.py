"""
medium.py -- the tunable culture medium (STEP 2 of the pipeline)

Successor of media_converted.py (the last of media_components_4 / _5 /
_updated / media_converted). Decision vector x = one number per component:
    defined ingredient -> mmol/L
    extract            -> g extract / L
CultureMedium turns x into exchange-reaction lower bounds on the model.

Design decisions carried over from the older versions (full reasoning and
sources in MODELING_NOTES.md):
  1. Extract profiles come from real composition data (composition.py),
     converted to mmol/g. Meat extract has NO trace metals (no source names
     them); peptone is amino acids only.
  2. Menaquinone (mqn7, mqn8) and its precursor dhna are NOT supplied: no MRS
     ingredient plausibly contains them (Schoepping et al. 2021 had to add
     menaquinone-4 to a defined medium separately).
  3. Sodium is tied to sodium acetate (1:1) plus a small, explicit background
     allowance; three regimes ("none"/"low"/"unconstrained") can be compared.
     "unconstrained" reproduces an old artifact ON PURPOSE, as a control.
  4. O2 is closed (B. longum is anaerobic).
  5. Several extracts can supply the same exchange (amino acids): their
     contributions are SUMMED, never overwritten.
"""

from abc import ABC, abstractmethod
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Optional

import composition as comp


# ----------------------------------------------------------------------
# Component types
# ----------------------------------------------------------------------
class MediaComponent(ABC):
    def __init__(self, name: str, cost_per_unit: float, lb: float, ub: float, category: str):
        self.name = name
        self.cost_per_unit = cost_per_unit
        self.lb = lb
        self.ub = ub
        self.category = category

    @abstractmethod
    def contribution(self, value: float) -> Dict[str, float]:
        """{exchange_id: amount supplied (mmol/L)} when this component = value."""

    def exchange_ids(self) -> List[str]:
        return list(self.contribution(1.0))

    def __repr__(self):
        return f"<{type(self).__name__} {self.name} [{self.lb}, {self.ub}] cost={self.cost_per_unit}/unit>"


class SimpleComponent(MediaComponent):
    """One ingredient -> one exchange reaction (e.g. glucose)."""

    def __init__(self, name, exchange_id, cost_per_unit, lb, ub, category):
        super().__init__(name, cost_per_unit, lb, ub, category)
        self.exchange_id = exchange_id

    def contribution(self, value):
        return {self.exchange_id: float(value)}


class MultiSimpleComponent(MediaComponent):
    """One ingredient -> several exchanges with exact stoichiometry (a salt)."""

    def __init__(self, name, weights: Dict[str, float], cost_per_unit, lb, ub, category):
        super().__init__(name, cost_per_unit, lb, ub, category)
        self.weights = weights

    def contribution(self, value):
        return {ex: float(value) * w for ex, w in self.weights.items()}


class CompositeComponent(MediaComponent):
    """Undefined mixture (an extract) -> many exchanges, one shared dose.
    profile = {exchange_id: mmol per g extract}."""

    def __init__(self, name, profile: Dict[str, float], cost_per_unit, lb, ub, category):
        super().__init__(name, cost_per_unit, lb, ub, category)
        self.profile = profile

    def contribution(self, value):
        return {ex: float(value) * w for ex, w in self.profile.items()}


@dataclass
class FixedBound:
    """Exchange held at a constant uptake bound, not optimized, not costed."""
    exchange_id: str
    bound: float


# ----------------------------------------------------------------------
# The medium
# ----------------------------------------------------------------------
class CultureMedium:
    def __init__(self, components: List[MediaComponent],
                 fixed_open: Optional[List[FixedBound]] = None,
                 closed: Optional[List[str]] = None):
        self.components = components
        self.fixed_open = fixed_open or []
        self.closed = closed or []

    # --- shape of the decision vector ---
    @property
    def names(self) -> List[str]:
        return [c.name for c in self.components]

    @property
    def bounds(self) -> List[tuple]:
        return [(c.lb, c.ub) for c in self.components]

    def default_vector(self) -> List[float]:
        """Richest medium: every component at its upper bound."""
        return [c.ub for c in self.components]

    def component(self, name: str) -> MediaComponent:
        return next(c for c in self.components if c.name == name)

    # --- x -> exchange bounds ---
    def aggregate_bounds(self, x) -> Dict[str, float]:
        """Total uptake allowed per exchange id (fixed + all components summed)."""
        assert len(x) == len(self.components), "vector length must match number of components"
        totals: Dict[str, float] = defaultdict(float)
        for fb in self.fixed_open:
            totals[fb.exchange_id] += fb.bound
        for c, xi in zip(self.components, x):
            for ex_id, amount in c.contribution(xi).items():
                totals[ex_id] += amount
        for ex_id in self.closed:
            totals[ex_id] = 0.0
        return dict(totals)

    def covered_exchange_ids(self) -> set:
        ids = {fb.exchange_id for fb in self.fixed_open} | set(self.closed)
        for c in self.components:
            ids.update(c.exchange_ids())
        return ids

    def ids_missing_from(self, model) -> List[str]:
        """Exchange ids this medium tries to set that the model does not have.
        Anything listed here is SILENTLY ignored by apply_to_model()."""
        return sorted(i for i in self.covered_exchange_ids() if i not in model.reactions)

    def apply_to_model(self, model, x) -> None:
        """Close every exchange, then open the ones the medium supplies.
        Use inside `with model:` so the change is reverted afterwards."""
        totals = self.aggregate_bounds(x)
        for rxn in model.exchanges:
            rxn.lower_bound = 0
        for ex_id, total in totals.items():
            if ex_id in model.reactions:
                model.reactions.get_by_id(ex_id).lower_bound = -abs(total) if total > 0 else 0

    def cost(self, x) -> float:
        assert len(x) == len(self.components)
        return float(sum(c.cost_per_unit * xi for c, xi in zip(self.components, x)))

    def describe(self, x=None) -> None:
        x = self.default_vector() if x is None else x
        print(f"   {'component':38s} {'value':>10s} {'ub':>10s} {'cost/unit':>10s}")
        for c, xi in zip(self.components, x):
            print(f"   {c.name:38s} {xi:10.4f} {c.ub:10.4f} {c.cost_per_unit:10.4f}")
        print(f"   {'TOTAL COST':38s} {self.cost(x):10.4f}")


# ----------------------------------------------------------------------
# Factory: MRS medium for B. longum NCC2705 (AGORA2)
# ----------------------------------------------------------------------
def build_bifidobacterium_mrs_medium(background_na_level: str = "low") -> CultureMedium:
    """
    background_na_level:
      "none"          Na+ only from sodium acetate (strictest)
      "low"           + 1.0 mmol/L background Na+ (buffer / media water)
      "unconstrained" + 1000 mmol/L -- CONTROL that reproduces the original
                      artifact, to measure how much it inflated growth. Not
                      a production setting.

    Costs are per unit of x (per mmol/L for defined ingredients, per g/L for
    extracts). Values are unchanged from media_converted.py.
    """
    ub = comp.UB_MMOL_PER_L
    ext = comp.EXTRACT_UB_G_PER_L

    components: List[MediaComponent] = [
        SimpleComponent("Glucose", "EX_glc_D(e)", cost_per_unit=0.0148, lb=0.0,
                        ub=ub["glucose"], category="carbon"),
        SimpleComponent("Phosphate (K2HPO4)", "EX_pi(e)", cost_per_unit=0.28, lb=0.0,
                        ub=ub["K2HPO4"], category="ion_major"),
        SimpleComponent("Ammonium (from triammonium citrate)", "EX_nh4(e)", cost_per_unit=0.0950, lb=0.0,
                        ub=ub["NH4 (triammonium citrate)"], category="ion_major"),
        
        
        # CH3COONa -> 1 acetate + 1 Na+
        MultiSimpleComponent("Acetate (sodium acetate)", {"EX_ac(e)": 1.0, "EX_na1(e)": 1.0},
                             cost_per_unit=0.01094, lb=0.0, ub=ub["Na acetate"], category="ion_major"),
        MultiSimpleComponent("Magnesium sulfate (MgSO4)", {"EX_mg2(e)": 1.0, "EX_so4(e)": 1.0},
                             cost_per_unit=0.0137, lb=0.0, ub=ub["MgSO4"], category="ion_major"),
        MultiSimpleComponent("Manganese sulfate (MnSO4)", {"EX_mn2(e)": 1.0, "EX_so4(e)": 1.0},
                             cost_per_unit=0.2301, lb=0.0, ub=ub["MnSO4"], category="ion_trace_expensive"),
        CompositeComponent("Peptone level", comp.PEPTONE_PROFILE,
                           cost_per_unit=0.1640, lb=0.0, ub=ext["peptone"], category="extract"),
        CompositeComponent("Meat extract level", comp.MEAT_EXTRACT_PROFILE,
                           cost_per_unit=0.3952, lb=0.0, ub=ext["meat extract"], category="extract"),
        CompositeComponent("Yeast extract level", comp.YEAST_EXTRACT_PROFILE,
                           cost_per_unit=0.1315, lb=0.0, ub=ext["yeast extract"], category="extract"),
    ]

    fixed_open = [
        FixedBound("EX_h(e)", 1000.0),
        FixedBound("EX_h2o(e)", 1000.0),
        FixedBound("EX_co2(e)", 1000.0),
        FixedBound("EX_k(e)", 1000.0),
        FixedBound("EX_cl(e)", 1000.0),
        FixedBound("EX_ca2(e)", 1000.0),   # left free since early debugging; no evidence it is an artifact
        # Co2+ / Cu2+: fixed allowance instead of the yeast-extract value, because
        # the cited yeast range cannot close the cobalt2 bottleneck. NOT costed --
        # see MODELING_NOTES.md "open issues".
    ]

    if background_na_level == "none":
        pass
    elif background_na_level == "low":
        fixed_open.append(FixedBound("EX_na1(e)", 1.0))
    elif background_na_level == "unconstrained":
        fixed_open.append(FixedBound("EX_na1(e)", 1000.0))
    else:
        raise ValueError("background_na_level must be 'none', 'low', or 'unconstrained'")

    closed = ["EX_o2(e)"]
    return CultureMedium(components, fixed_open=fixed_open, closed=closed)
