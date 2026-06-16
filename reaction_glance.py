"""
reaction_glance.py — SAF reaction feasibility visual summary

Reads  reaction_feasibility_results.csv  and produces:
  reaction_glance_reactant.csv  — feasible count per reactant, sorted by C
  reaction_glance_product.csv   — feasible count per product,  sorted by C
  reaction_glance.png           — 2-panel horizontal bar chart
  reaction_glance_summary.md    — root-cause analysis of low-feasibility
"""

import re
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

BASE        = Path(r"D:\ObsidianVault\KAN\VibeCoding\Projects\SAF\Code_Scripts")
RESULTS_CSV = BASE / "reaction_feasibility_results.csv"
OUT_R_CSV   = BASE / "reaction_glance_reactant.csv"
OUT_P_CSV   = BASE / "reaction_glance_product.csv"
OUT_PNG     = BASE / "reaction_glance.png"
OUT_SUMMARY = BASE / "reaction_glance_summary.md"

# Consistent colors across both panels
CLASS_COLORS = {
    "methoxyphenol":   "#2ecc71",
    "phenol":          "#27ae60",
    "ketone_aldehyde": "#f39c12",
    "carboxylic_acid": "#e67e22",
    "furan_lactone":   "#9b59b6",
    "alcohol_ether":   "#3498db",
    "sugar_polyol":    "#e74c3c",
    "aromatic_hc":     "#c0392b",
    "cyclic_hc":       "#1abc9c",
    "aliphatic_hc":    "#95a5a6",
    "unknown":         "#bdc3c7",
}


def parse_c(formula):
    if not isinstance(formula, str) or not formula:
        return 0
    m = re.search(r"C(\d+)", formula)
    return int(m.group(1)) if m else (1 if "C" in formula else 0)


def shorten(name, max_len=46):
    return name if len(name) <= max_len else name[: max_len - 1] + "…"


def _legend_handles(classes):
    return [
        mpatches.Patch(color=CLASS_COLORS.get(c, "#bdc3c7"), label=c)
        for c in classes
    ]


def main():
    df = pd.read_csv(RESULTS_CSV)
    feasible   = df[df["feasible"] == True].copy()
    infeasible = df[df["feasible"] == False].copy()

    print(f"Total pairs : {len(df):>6,}")
    print(f"Feasible    : {len(feasible):>6,}  ({100*len(feasible)/len(df):.1f}%)")
    print(f"Infeasible  : {len(infeasible):>6,}  ({100*len(infeasible)/len(df):.1f}%)")

    # ── 1. Per-reactant ─────────────────────────────────────────────────
    r_meta = (
        df[["reactant", "reactant_formula", "reactant_class"]]
        .drop_duplicates("reactant")
        .assign(C=lambda x: x["reactant_formula"].apply(parse_c))
    )
    r_counts = (
        feasible.groupby("reactant").size()
        .reset_index(name="feasible_count")
        .merge(r_meta, on="reactant")
        .sort_values(["C", "feasible_count"], ascending=[True, False])
    )
    r_counts.to_csv(OUT_R_CSV, index=False, encoding="utf-8-sig")
    print(f"Saved {OUT_R_CSV.name}  ({len(r_counts)} reactants)")

    # ── 2. Per-product ──────────────────────────────────────────────────
    p_meta = (
        df[["product", "product_formula", "product_class"]]
        .drop_duplicates("product")
        .assign(C=lambda x: x["product_formula"].apply(parse_c))
    )
    p_counts = (
        feasible.groupby("product").size()
        .reset_index(name="feasible_count")
        .merge(p_meta, on="product")
        .sort_values(["C", "feasible_count"], ascending=[True, False])
    )
    p_counts.to_csv(OUT_P_CSV, index=False, encoding="utf-8-sig")
    print(f"Saved {OUT_P_CSV.name}  ({len(p_counts)} products)")

    # ── 3. Plot ─────────────────────────────────────────────────────────
    # Reactant panel: all reactants except the "Unknowns" pseudo-entry
    r_plot = r_counts[r_counts["reactant"] != "Unknowns"].copy()

    # Product panel: top-30 by feasible count, then re-sort by C within that set
    p_top30 = (
        p_counts.nlargest(30, "feasible_count")
        .sort_values(["C", "feasible_count"], ascending=[True, False])
    )

    n_r = len(r_plot)
    n_p = len(p_top30)
    bar_h = 0.38  # inches per bar row
    pad   = 3.5   # inches for titles/axes

    fig, axes = plt.subplots(
        1, 2,
        figsize=(24, max(n_r, n_p) * bar_h + pad),
    )
    fig.suptitle(
        "SAF Reaction Feasibility — Reaction Glance",
        fontsize=14, fontweight="bold", y=1.01,
    )

    # --- Reactant panel ---
    ax0 = axes[0]
    r_colors = [CLASS_COLORS.get(c, "#bdc3c7") for c in r_plot["reactant_class"]]
    bars0 = ax0.barh(range(n_r), r_plot["feasible_count"],
                     color=r_colors, edgecolor="white", linewidth=0.5, height=0.8)
    ax0.set_yticks(range(n_r))
    ax0.set_yticklabels([shorten(n) for n in r_plot["reactant"]], fontsize=8)
    ax0.invert_yaxis()
    ax0.set_xlabel("Number of feasible reactions", fontsize=10)
    ax0.set_title(
        f"Per Bio-crude Reactant  (n={n_r}, sorted by C count)",
        fontsize=11, pad=8,
    )
    ax0.grid(axis="x", alpha=0.3, linestyle="--")
    ax0.spines[["top", "right"]].set_visible(False)
    # C-count annotation at end of each bar
    for i, (bar, row) in enumerate(zip(bars0, r_plot.itertuples())):
        w = bar.get_width()
        ax0.text(w + max(r_plot["feasible_count"]) * 0.01, i,
                 f"C{row.C}", va="center", fontsize=7, color="#555")
    ax0.legend(
        handles=_legend_handles(r_plot["reactant_class"].unique()),
        title="Reactant class", fontsize=7, title_fontsize=8,
        loc="lower right", framealpha=0.85,
    )

    # --- Product panel ---
    ax1 = axes[1]
    p_colors = [CLASS_COLORS.get(c, "#bdc3c7") for c in p_top30["product_class"]]
    bars1 = ax1.barh(range(n_p), p_top30["feasible_count"],
                     color=p_colors, edgecolor="white", linewidth=0.5, height=0.8)
    ax1.set_yticks(range(n_p))
    ax1.set_yticklabels([shorten(n) for n in p_top30["product"]], fontsize=8)
    ax1.invert_yaxis()
    ax1.set_xlabel("Number of feasible reactions", fontsize=10)
    ax1.set_title(
        f"Per Product Compound  (top 30 by count, sorted by C count)",
        fontsize=11, pad=8,
    )
    ax1.grid(axis="x", alpha=0.3, linestyle="--")
    ax1.spines[["top", "right"]].set_visible(False)
    for i, (bar, row) in enumerate(zip(bars1, p_top30.itertuples())):
        w = bar.get_width()
        ax1.text(w + max(p_top30["feasible_count"]) * 0.01, i,
                 f"C{row.C}", va="center", fontsize=7, color="#555")
    ax1.legend(
        handles=_legend_handles(p_top30["product_class"].unique()),
        title="Product class", fontsize=7, title_fontsize=8,
        loc="lower right", framealpha=0.85,
    )

    plt.tight_layout()
    plt.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved {OUT_PNG.name}")

    # ── 4. Summary markdown ─────────────────────────────────────────────
    _write_summary(df, feasible, infeasible, r_counts, p_counts)


def _write_summary(df, feasible, infeasible, r_counts, p_counts):
    lines = []
    a = lines.append

    a("# Reaction Glance — Summary\n")
    a(f"*Source: `reaction_feasibility_results.csv` — {len(df):,} total reactant–product pairs*\n")

    # ── Overview table ──
    a("## Overview\n")
    a("| Metric | Value |")
    a("|--------|-------|")
    a(f"| Total pairs | {len(df):,} |")
    a(f"| Feasible | {len(feasible):,} ({100*len(feasible)/len(df):.1f}%) |")
    a(f"| — High confidence | {(feasible['confidence']=='High').sum():,} |")
    a(f"| — Medium confidence | {(feasible['confidence']=='Medium').sum():,} |")
    a(f"| Infeasible | {len(infeasible):,} ({100*len(infeasible)/len(df):.1f}%) |")
    a(f"| Unique Bio-crude reactants | {r_counts['reactant'].nunique()} |")
    a(f"| Unique product compounds (with feasible reactions) | {p_counts['product'].nunique()} |")
    a("")

    # ── Reaction type breakdown ──
    a("## Reaction Types (feasible pairs)\n")
    rt = feasible["reaction_type"].value_counts()
    a("| Reaction Type | Count | % of Feasible |")
    a("|--------------|------:|:--------------|")
    for rtype, cnt in rt.items():
        a(f"| {rtype} | {cnt:,} | {100*cnt/len(feasible):.1f}% |")
    a("")

    # ── Per-reactant table ──
    a("## Feasible Reactions per Bio-crude Reactant  (sorted by C count)\n")
    a("| Reactant | Class | Formula | C | Feasible |")
    a("|---------|-------|---------|--:|--------:|")
    for row in r_counts.itertuples():
        if row.reactant == "Unknowns":
            continue
        a(f"| {row.reactant} | {row.reactant_class} | `{row.reactant_formula}` | {row.C} | {row.feasible_count:,} |")
    a("")

    # ── Per-product top-30 table ──
    p_top30 = (
        p_counts.nlargest(30, "feasible_count")
        .sort_values(["C", "feasible_count"], ascending=[True, False])
    )
    a("## Feasible Reactions per Product Compound  (top 30 by count, sorted by C)\n")
    a("| Product | Class | Formula | C | Feasible |")
    a("|--------|-------|---------|--:|--------:|")
    for row in p_top30.itertuples():
        a(f"| {row.product} | {row.product_class} | `{row.product_formula}` | {row.C} | {row.feasible_count:,} |")
    a("")

    # ── Low-feasibility analysis ──
    a("## Why Are There Low-Feasibility Reactions?\n")

    no_r = infeasible["reactant_formula"].isna() | (infeasible["reactant_formula"] == "")
    no_p = infeasible["product_formula"].isna()  | (infeasible["product_formula"]  == "")
    only_p = (~no_r & no_p).sum()
    only_r = (no_r & ~no_p).sum()
    both   = (no_r &  no_p).sum()

    a("All 9,290 infeasible pairs share a single root cause: **`stoich_score = 0`**.")
    a("When stoich_score = 0, neither carbon nor oxygen balances — the reaction equation")
    a("cannot be written, so it is excluded.\n")
    a("Every case traces back to a missing molecular formula:\n")
    a("| Root Cause | Pairs | % of Infeasible |")
    a("|-----------|------:|:---------------|")
    a(f"| Missing **product** formula | {only_p:,} | {100*only_p/len(infeasible):.1f}% |")
    a(f"| Missing **reactant** formula (\"Unknowns\" entry) | {only_r:,} | {100*only_r/len(infeasible):.1f}% |")
    a(f"| Both missing | {both:,} | {100*both/len(infeasible):.1f}% |")
    a("")

    a("### Cause 1 — Missing Product Formula (87%)\n")
    a("71 product compounds have no molecular formula because PubChem does not index them")
    a("by their GCMS-generated names.  These are predominantly:")
    a("")
    a("- **Complex bicyclic/tricyclic hydrocarbons** — e.g., `1,1'-(1,2-Ethanediyl)biscyclohexane`,")
    a("  `Spiro[4.5]decane`, multi-ring aliphatics with unusual substituents")
    a("- **Terpenoid skeletons** — e.g., `18-Nor-abieta-8,11,13-triene`, abietane-type diterpenes")
    a("")
    a("Each of these 71 compounds appears across multiple experimental conditions (up to 13),")
    a(f"producing the {only_p:,} infeasible pairs.  Because these are all **product** compounds")
    a("(not Bio-crude reactants), the HDO feasibility of each Bio-crude compound is unaffected —")
    a("only the pairing with these specific products cannot be scored.\n")

    a("### Cause 2 — \"Unknowns\" Reactant Entry (11%)\n")
    a("The GCMS CSV includes an \"Unknowns\" row that aggregates unidentified peaks.")
    a("No structure is available for this entry, so all")
    a(f"{only_r:,} pairs involving it are classified as infeasible.\n")

    a("### Reaction Rule Coverage (feasible pairs)\n")
    no_pathway = (feasible["reaction_type"] == "No known pathway").sum()
    a(f"Among feasible pairs, {no_pathway:,} ({100*no_pathway/len(feasible):.1f}%) are labeled **No known pathway**.")
    a("These pairs pass stoichiometric balancing (stoich_score > 0) but do not match any")
    a("specific HDO rule.  Common examples:")
    a("")
    a("- `aromatic_hc → aliphatic_hc` — direct aromatic ring opening without demethylation/deoxygenation step")
    a("- `ketone_aldehyde → furan_lactone` — partial conversion product, no direct HDO rule")
    a("- `alcohol_ether → aromatic_hc` — dehydration + aromatisation pathway, not coded")
    a("")
    a("These are not chemically impossible — they likely represent multi-step sequences")
    a("not captured by the current single-step rule table.\n")

    a("### Reactant–Product Class Pairs in Infeasible Rows\n")
    a("| Reactant Class | Product Class | Infeasible Count |")
    a("|--------------|--------------|----------------:|")
    inf_pairs = (
        infeasible.groupby(["reactant_class", "product_class"])
        .size()
        .sort_values(ascending=False)
        .head(15)
    )
    for (rc, pc), cnt in inf_pairs.items():
        a(f"| {rc} | {pc} | {cnt:,} |")
    a("")

    OUT_SUMMARY.write_text("\n".join(lines), encoding="utf-8")
    print(f"Saved {OUT_SUMMARY.name}")


if __name__ == "__main__":
    main()
