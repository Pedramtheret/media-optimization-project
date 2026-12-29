"""
run_pipeline.py -- the single entry point.

    python run_pipeline.py units          # STEP 1: print unit conversions / extract profiles
    python run_pipeline.py check          # STEP 2-3: reference growth + component essentiality
    python run_pipeline.py optimize       # STEP 4: all optimizers, plot, sensitivity, fluxes
    python run_pipeline.py bottleneck     # STEP 5: supply vs. requirement (all essential exchanges)
    python run_pipeline.py diagnose       # zero-growth debugger (stages 1-4)
    python run_pipeline.py load-bearing   # which nutrient inside yeast extract matters
    python run_pipeline.py additions      # would any misc_other exchange help on top of MRS?
    python run_pipeline.py figures        # regenerate presentation figures (recorded data)

Settings (model path, threshold, seed, sodium regime) live in config.py.
"""

import argparse
import sys

import config


def _setup():
    from evaluator import GEMEvaluator, load_model
    from medium import build_bifidobacterium_mrs_medium
    model = load_model()
    medium = build_bifidobacterium_mrs_medium(config.BACKGROUND_NA_LEVEL)
    return GEMEvaluator(model, medium)


def cmd_units(_):
    import composition
    composition.conversion_report()


def cmd_check(_):
    ev = _setup()
    ref = ev.measure_reference()
    print(f"\nReference biomass yield (richest medium): {ref:.4f} g DCW/L")
    print("\nComponent essentiality (component set to 0, rest at upper bound):")
    for name, g, pct in ev.essentiality_scan():
        flag = ("  <-- ESSENTIAL" if pct < config.ESSENTIAL_PCT else
                "  <-- no effect, could be dropped from the search" if pct > 99 else "")
        print(f"   {name:38s} growth={g:.4f}  ({pct:5.1f}% of ref){flag}")
    return ev


def cmd_optimize(_):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from optimizers import run_all_optimizers

    ev = cmd_check(None)
    growth_ref, medium, thr = ev.growth_ref, ev.medium, config.GROWTH_THRESHOLD
    if growth_ref <= 0:
        sys.exit("Reference growth is 0 -- run `python run_pipeline.py diagnose` first.")

    print(f"\nRunning random search, GA, PSO, DE (>= {thr * 100:.0f}% growth) + NSGA-II Pareto front ...")
    results, front, rs_history = run_all_optimizers(ev.evaluate, medium.bounds, growth_ref,
                                                    threshold=thr, seed=config.SEED, verbose=True)

    print("\n" + "=" * 72 + "\nCOMPARISON\n" + "=" * 72)
    print(f"   {'Method':32s} {'Feasible':>9s} {'Cost':>10s} {'Growth %ref':>12s}")
    for res in results.values():
        cost = f"{res.cost:.4f}" if res.feasible else "n/a"
        grow = f"{100 * res.growth / growth_ref:.1f}%" if res.feasible else "n/a"
        print(f"   {res.algorithm:32s} {str(res.feasible):>9s} {cost:>10s} {grow:>12s}"
              + (f"   ({res.note})" if res.note else ""))

    feasible = {k: r for k, r in results.items() if r.feasible and k != "random_search"}
    if not feasible:
        sys.exit("\nNo constrained optimizer found a feasible solution: the threshold is not reachable\n"
                 "within the current bounds -- widen upper bounds (especially extracts) and re-run.")
    best = min(feasible.values(), key=lambda r: r.cost)
    print(f"\nBest feasible: {best.algorithm} (cost={best.cost:.4f}, growth={100 * best.growth / growth_ref:.1f}% of ref)")

    # --- plot: cost vs growth ---
    config.ensure_dirs()
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    if rs_history:
        ax.scatter([c for _, c, _ in rs_history], [100 * g / growth_ref for g, _, _ in rs_history],
                   s=8, alpha=0.15, color="gray", label="random search (raw samples)")
    if front:
        ax.plot([p["cost"] for p in front], [100 * p["growth"] / growth_ref for p in front], "-",
                color="#0B4F52", linewidth=2, alpha=0.7, label="NSGA-II Pareto front")
    for key, (marker, color) in {"ga": ("o", "#D9752B"), "pso": ("s", "#3F8C87"),
                                 "de": ("^", "#B5544A"), "nsga2": ("*", "#6A4C93")}.items():
        r = results[key]
        if r.feasible:
            ax.scatter([r.cost], [100 * r.growth / growth_ref], marker=marker, s=140, color=color,
                       edgecolor="black", zorder=5, label=r.algorithm)
    ax.axhline(thr * 100, color="black", linestyle="--", linewidth=1, alpha=0.6,
               label=f"{thr * 100:.0f}% growth threshold")
    ax.set_xlabel("Medium cost")
    ax.set_ylabel("Biomass yield (% of reference)")
    ax.set_title("Yield vs. cost -- B. longum NCC2705 on MRS-derived medium")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    plot_path = config.RESULTS_DIR / "pareto_front.png"
    fig.savefig(plot_path, dpi=150)
    print(f"Saved plot -> {plot_path}")

    # --- sensitivity, recommended medium, fluxes ---
    print(f"\nLocal sensitivity around the best solution ({best.algorithm}):")
    for name, dg, dc in ev.sensitivity_analysis(best.x):
        print(f"   {name:38s} d(growth)/dx = {dg:+.5f}   d(cost)/dx = {dc:+.5f}")

    print(f"\nRecommended medium ({best.algorithm}):")
    medium.describe(best.x)
    print(f"   {'GROWTH':38s} {best.growth:10.4f}  ({100 * best.growth / growth_ref:.1f}% of ref)")
    csv_path = config.RESULTS_DIR / "recommended_medium.csv"
    pd.DataFrame({"component": medium.names, "value": best.x}).to_csv(csv_path, index=False)
    print(f"Saved -> {csv_path}")

    print("\nTop fluxes at the recommended medium:")
    top, trp = ev.top_flux_report(best.x, n=15)
    for rid, name, sub, f in top:
        print(f"   {rid:25s} {f:+9.3f}   {name} [{sub}]")
    print("\nTryptophan/kynurenine-related reactions:" if trp else
          "\nNo tryptophan/kynurenine-labeled reactions among nonzero fluxes.")
    for rid, name, sub, f in trp:
        print(f"   {rid:25s} {f:+9.3f}   {name} [{sub}]")


def cmd_bottleneck(_):
    import diagnostics
    ev = _setup()
    diagnostics.supply_vs_requirement(ev)
    print("\nBiomass coefficients shared by many metabolites (AGORA2 placeholder signature):")
    diagnostics.shared_biomass_coefficients(ev.model)


def cmd_diagnose(_):
    import diagnostics
    diagnostics.debug_zero_growth(_setup())


def cmd_load_bearing(args):
    import diagnostics
    diagnostics.load_bearing_scan(_setup(), mode=args.mode)


def cmd_additions(_):
    import diagnostics
    diagnostics.additions_scan(_setup())


def cmd_figures(_):
    import figures
    figures.make_all_recorded_figures()


def main(argv=None):
    p = argparse.ArgumentParser(description="AGORA2 B. longum medium cost-optimization pipeline")
    sub = p.add_subparsers(dest="command", required=True)
    for name, fn in [("units", cmd_units), ("check", cmd_check), ("optimize", cmd_optimize),
                     ("bottleneck", cmd_bottleneck), ("diagnose", cmd_diagnose),
                     ("additions", cmd_additions), ("figures", cmd_figures)]:
        sub.add_parser(name).set_defaults(func=fn)
    lb = sub.add_parser("load-bearing")
    lb.add_argument("--mode", choices=["share", "total"], default="share")
    lb.set_defaults(func=cmd_load_bearing)
    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
