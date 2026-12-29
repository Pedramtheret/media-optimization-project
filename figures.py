"""
figures.py -- presentation tables (replaces fdfd.py, fig2.py, fig3.py, fig4.py)

Each figure function takes the data as an argument, so it can be fed LIVE
results from the pipeline. RECORDED_* below are the exact numbers used for
the figures already presented, so those figures can be regenerated as-is.

    python run_pipeline.py figures            # recorded data
    from figures import fig4_supply_vs_requirement
    fig4_supply_vs_requirement(rows)          # live data from diagnostics
"""

import matplotlib
matplotlib.use("Agg")   # works on the server / without a screen
import matplotlib.pyplot as plt
import pandas as pd

import config

HEADER_BG, GRID, ZEBRA, MUTED = "#263238", "#D9DEE3", "#F5F7F8", "#5F6B72"
BAD_BG, GOOD_BG, TOTAL_BG = "#FDECEC", "#EAF6EE", "#EEF2F4"


# ----------------------------------------------------------------------
# Recorded results (what the presented figures showed)
# ----------------------------------------------------------------------
# fig1 -- component essentiality scan (reference growth 0.4994)
RECORDED_ESSENTIALITY = [
    ("Glucose", 0.0000, 0.0), ("Phosphate (K₂HPO₄)", 0.0000, 0.0),
    ("Magnesium sulfate (MgSO₄)", 0.0000, 0.0), ("Yeast extract level", 0.0000, 0.0),
    ("Ammonium (from triammonium citrate)", 0.4994, 100.0), ("Acetate (sodium acetate)", 0.4994, 100.0),
    ("Manganese sulfate (MnSO₄)", 0.4994, 100.0), ("Peptone level", 0.4994, 100.0),
    ("Meat extract level", 0.4994, 100.0),
]
# fig3 -- cheapest feasible medium found by PSO (pymoo)
RECORDED_RECOMMENDED = dict(
    algorithm="PSO (pymoo)", total_cost=17.5500, growth=0.4495, growth_pct=90.0,
    values=[("Glucose", 0.4723), ("Phosphate (K₂HPO₄)", 0.6636),
            ("Ammonium (from triammonium citrate)", 0.0), ("Acetate (sodium acetate)", 0.0),
            ("Magnesium sulfate (MgSO₄)", 0.0035), ("Manganese sulfate (MnSO₄)", 0.0),
            ("Peptone level", 0.0), ("Meat extract level", 0.0), ("Yeast extract level", 0.0)],
)
# fig4 -- supply vs. biomass requirement for the six critical exchanges
RECORDED_SUPPLY = [
    dict(exchange_id="EX_ribflv(e)",  supply=7.439685e-03, need_per_gDW=7.809400e-03, max_growth=9.526577e-01),
    dict(exchange_id="EX_cobalt2(e)", supply=1.696929e-04, need_per_gDW=7.809400e-03, max_growth=2.172931e-02),
    dict(exchange_id="EX_cu2(e)",     supply=9.441385e-04, need_per_gDW=7.809400e-03, max_growth=1.208977e-01),
    dict(exchange_id="EX_fe2(e)",     supply=6.302596e-03, need_per_gDW=7.809400e-03, max_growth=8.070526e-01),
    dict(exchange_id="EX_zn2(e)",     supply=4.160294e-02, need_per_gDW=7.809400e-03, max_growth=5.327290e+00),
    dict(exchange_id="EX_lys_L(e)",   supply=8.810452e+00, need_per_gDW=3.335500e-01, max_growth=2.641419e+01),
]
READABLE_NAMES = {"EX_ribflv(e)": "Riboflavin", "EX_cobalt2(e)": "Cobalt", "EX_cu2(e)": "Copper",
                  "EX_fe2(e)": "Iron (Fe²⁺)", "EX_zn2(e)": "Zinc", "EX_lys_L(e)": "L-Lysine"}


# ----------------------------------------------------------------------
# Shared styling
# ----------------------------------------------------------------------
def _styled_table(ax, cell_text, col_labels, col_widths, bbox, fontsize=11, row_scale=1.8):
    table = ax.table(cellText=cell_text, colLabels=col_labels, cellLoc="left",
                     colLoc="left", bbox=bbox)
    table.auto_set_font_size(False)
    table.set_fontsize(fontsize)
    table.scale(1, row_scale)
    n_rows, n_cols = len(cell_text), len(col_labels)
    for c, w in enumerate(col_widths):
        for r in range(n_rows + 1):
            table[(r, c)].set_width(w)
    for c in range(n_cols):
        cell = table[(0, c)]
        cell.set_facecolor(HEADER_BG)
        cell.set_text_props(color="white", weight="bold")
        cell.set_edgecolor("white")
        cell.set_linewidth(1.2)
    for r in range(1, n_rows + 1):
        for c in range(n_cols):
            cell = table[(r, c)]
            cell.set_edgecolor(GRID)
            cell.set_linewidth(0.7)
            cell.set_facecolor(ZEBRA if r % 2 == 0 else "white")
    return table


def _titles(fig, title=None, subtitle=None, x=0.05):
    if title:
        fig.text(x, 0.94, title, fontsize=21, fontweight="bold", ha="left", va="top")
    if subtitle:
        fig.text(x, 0.895, subtitle, fontsize=11, color=MUTED, ha="left", va="top")


def _save(fig, filename, show=False):
    config.ensure_dirs()
    path = config.FIGURE_DIR / filename
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white", format="jpg")
    if show:
        plt.show()
    plt.close(fig)
    print(f"Saved -> {path}")
    return path


# ----------------------------------------------------------------------
# fig1 -- essentiality scan   (rows from GEMEvaluator.essentiality_scan())
# ----------------------------------------------------------------------
def fig1_essentiality(rows=RECORDED_ESSENTIALITY, filename="fig1.jpg", show=False):
    def effect(pct):
        return "ESSENTIAL" if pct < config.ESSENTIAL_PCT else ("Minor / no effect" if pct > 99 else "Partial")
    text = [[name, f"{g:.4f}", f"{pct:.1f}%", effect(pct)] for name, g, pct in rows]
    fig, ax = plt.subplots(figsize=(14, 6.5))
    ax.axis("off")
    table = _styled_table(ax, text, ["Component removed", "Resulting growth", "% of reference growth", "Effect"],
                          [0.34, 0.18, 0.22, 0.22], bbox=[0.03, 0.08, 0.94, 0.72])
    for r, row in enumerate(text, start=1):
        cell = table[(r, 3)]
        cell.set_facecolor(BAD_BG if row[3] == "ESSENTIAL" else GOOD_BG)
        cell.set_text_props(weight="bold")
    return _save(fig, filename, show)


# ----------------------------------------------------------------------
# fig2 -- exchange bounds of the model's default medium
# ----------------------------------------------------------------------
def fig2_default_bounds(exchange_bounds=None, filename="fig2.jpg", show=False):
    if exchange_bounds is None:
        from diagnostics import FULL_DEFAULT_MEDIUM_IDS
        exchange_bounds = {rid: 1000.0 for rid in FULL_DEFAULT_MEDIUM_IDS}
    s = pd.Series(exchange_bounds, dtype=float)
    summary = [["Exchange reactions", f"{len(s):,}"], ["Unique bound values", f"{s.nunique():,}"],
               ["Minimum bound", f"{s.min():.1f}"], ["Maximum bound", f"{s.max():.1f}"],
               ["Mean bound", f"{s.mean():.1f}"], ["At maximum bound", f"{s.eq(s.max()).mean() * 100:.1f}%"]]
    dist = s.value_counts().sort_index()

    fig = plt.figure(figsize=(13, 7), facecolor="white")
    ax_t = fig.add_axes([0.06, 0.18, 0.43, 0.62])
    ax_t.axis("off")
    table = _styled_table(ax_t, summary, ["Metric", "Value"], [0.5, 0.5], bbox=[0, 0, 1, 1], row_scale=1.7)
    for r in range(1, len(summary) + 1):
        table[(r, 1)].set_text_props(weight="bold")

    ax = fig.add_axes([0.58, 0.25, 0.34, 0.48])
    bars = ax.bar(dist.index.astype(str), dist.values, width=0.55)
    ax.set_title("Distribution of Exchange Upper Bounds", fontsize=13, fontweight="bold", loc="left", pad=12)
    ax.set_xlabel("Upper bound", fontsize=10)
    ax.set_ylabel("Number of reactions", fontsize=10)
    for bar, n in zip(bars, dist.values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(), f"{n:,}",
                ha="center", va="bottom", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    if s.nunique() == 1:
        fig.text(0.54, 0.14, f"All {len(s):,} exchange reactions have an upper bound of {s.max():.0f}.",
                 fontsize=11, fontweight="bold")
    return _save(fig, filename, show)


# ----------------------------------------------------------------------
# fig3 -- recommended (cheapest feasible) medium
# ----------------------------------------------------------------------
def fig3_recommended_medium(values=None, total_cost=None, growth=None, growth_pct=None,
                            algorithm=None, threshold=config.GROWTH_THRESHOLD,
                            filename="fig3.jpg", show=False):
    rec = RECORDED_RECOMMENDED
    values = rec["values"] if values is None else values
    total_cost = rec["total_cost"] if total_cost is None else total_cost
    growth = rec["growth"] if growth is None else growth
    growth_pct = rec["growth_pct"] if growth_pct is None else growth_pct
    algorithm = rec["algorithm"] if algorithm is None else algorithm

    text = [[name, f"{v:.4f}"] for name, v in values]
    text += [["TOTAL COST", f"{total_cost:.4f}"], ["GROWTH", f"{growth:.4f}  ({growth_pct:.1f}% of reference)"]]

    fig, ax = plt.subplots(figsize=(12, 7), facecolor="white")
    ax.axis("off")
    fig.text(0.06, 0.94, "Recommended Culture Medium", fontsize=23, fontweight="bold", ha="left", va="top")
    fig.text(0.06, 0.895, f"Cheapest feasible solution identified by {algorithm}",
             fontsize=11, color=MUTED, ha="left", va="top")
    table = _styled_table(ax, text, ["Component", "Value"], [0.62, 0.38],
                          bbox=[0.06, 0.15, 0.88, 0.67], row_scale=1.65)
    for r, (_, v) in enumerate(values, start=1):
        if v == 0:
            table[(r, 1)].set_text_props(color="#7A858C")
    for r, bg, edge in [(len(values) + 1, TOTAL_BG, "#B8C2C8"), (len(values) + 2, GOOD_BG, "#B8C8BC")]:
        for c in range(2):
            table[(r, c)].set_facecolor(bg)
            table[(r, c)].set_text_props(weight="bold")
            table[(r, c)].set_edgecolor(edge)
    fig.text(0.06, 0.08, f"Target: ≥{threshold * 100:.0f}% of reference growth    |    "
             f"Obtained: {growth_pct:.1f}%    |    Total cost: {total_cost:.2f}",
             fontsize=10, color=MUTED, ha="left")
    return _save(fig, filename, show)


# ----------------------------------------------------------------------
# fig4 -- supply vs. requirement  (rows from diagnostics.supply_vs_requirement())
# ----------------------------------------------------------------------
def fig4_supply_vs_requirement(rows=RECORDED_SUPPLY, filename="fig4.jpg", show=False, limiting_below=1.0):
    rows = [r for r in rows if r.get("need_per_gDW") is not None]
    text = [[READABLE_NAMES.get(r["exchange_id"], r["exchange_id"][3:-3]), r["exchange_id"],
             f"{r['supply']:.6f}", f"{r['need_per_gDW']:.6f}", f"{r['max_growth']:.4f}"] for r in rows]
    fig, ax = plt.subplots(figsize=(14, 6.5), facecolor="white")
    ax.axis("off")
    _titles(fig, "Nutrient Supply and Growth-Limitation Analysis",
            "Maximum feasible biomass growth when each component is supplied individually")
    table = _styled_table(ax, text, ["Component", "Exchange ID", "Your supply", "Biomass needs / gDW",
                                     "Max feasible growth"],
                          [0.25, 0.19, 0.17, 0.21, 0.18], bbox=[0.03, 0.16, 0.94, 0.66], fontsize=10.5)
    for r, row in enumerate(rows, start=1):
        if row["max_growth"] < limiting_below:
            table[(r, 4)].set_facecolor(BAD_BG)
            table[(r, 4)].set_text_props(weight="bold")
    fig.text(0.05, 0.075, "Lower maximum feasible growth indicates a stronger growth limitation "
             "when that component is considered in isolation.", fontsize=9.5, color=MUTED, ha="left")
    return _save(fig, filename, show)


def make_all_recorded_figures():
    fig1_essentiality()
    fig2_default_bounds()
    fig3_recommended_medium()
    fig4_supply_vs_requirement()


if __name__ == "__main__":
    make_all_recorded_figures()
