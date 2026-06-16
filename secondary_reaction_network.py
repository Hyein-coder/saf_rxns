"""
secondary_reaction_network.py — secondary reactions among SAF product compounds.

Bio-crude reactants cap at C10; all heavy compounds (C>=11) are PRODUCTS. This
script models how heavy products are transformed into shorter / saturated
products that are ALSO observed in the SAME experimental condition. It does NOT
involve bio-crude (that is handled by reaction_feasibility.py).

Two mechanistic reaction modes (RDKit-based, matched to observed products):
  scission    break a non-aromatic single C-C bond -> shorter fragments  (dC>0, +H2)
  saturation  add H2 across C=C / C#C / aromatic-ring unsaturation, carbon
              skeleton unchanged (dC=0)                                   (+H2)
Combined "crack then saturate" (or vice-versa) emerges as a path in the
per-condition reaction graph.

Confirmed reaction = every product of the step is itself observed in that
condition (all_observed=True). Parents to react: every observed product with
C >= threshold (default 11).

Run in conda env `flower3` (needs rdkit + networkx):
    conda run -n flower3 python Code_Scripts/secondary_reaction_network.py
"""

import sys
import itertools
import argparse
from pathlib import Path
from collections import deque, defaultdict

import pandas as pd

# Reuse existing project utilities (same directory).
CODE_DIR = Path(__file__).parent
sys.path.insert(0, str(CODE_DIR))
from reaction_feasibility import parse_atom_count            # noqa: E402
from classify_reactant_product import compute_membership      # noqa: E402

# ── Constants ─────────────────────────────────────────────────────────────────
DATA_DIR     = CODE_DIR.parent / "Scripts"
GCMS_PATH    = DATA_DIR / "GCMS_matrix_peakarea.csv"
PROPS_PATH   = CODE_DIR / "compound_properties.csv"
RESULTS_PATH = CODE_DIR / "secondary_reaction_results.csv"
SUMMARY_PATH = CODE_DIR / "secondary_reaction_summary.md"
EDGES_STEM   = "secondary_reaction_edges"            # + _<condition>.csv

DEFAULT_C_THRESHOLD = 11


# ── 1. Pre-flight ──────────────────────────────────────────────────────────────

def preflight_check():
    try:
        import rdkit
        import networkx
    except ImportError as e:
        sys.exit(
            f"Missing dependency: {e.name}. Run inside the `flower3` env, e.g.\n"
            f"  conda run -n flower3 python {Path(__file__).name}\n"
            f"  (install if needed: conda run -n flower3 pip install rdkit==2024.3.3 networkx)"
        )
    print(f"rdkit {rdkit.__version__} | networkx {networkx.__version__}")


# ── 2. Data loading ─────────────────────────────────────────────────────────────

def load_compound_properties(path):
    df = pd.read_csv(path)
    props = {}
    for _, r in df.iterrows():
        props[r["Compound"]] = {
            "formula": r["formula"] if isinstance(r["formula"], str) else "",
            "smiles":  r["smiles"]  if isinstance(r["smiles"], str)  else "",
        }
    return props


def load_condition_products(gcms_path):
    """Return (products_by_condition{cond:set}, area_by_condition{cond:{name:area}})."""
    membership = compute_membership(gcms_path)            # reused: authoritative membership
    products_by_condition = defaultdict(set)
    for _, r in membership.iterrows():
        conds = r["product_conditions"]
        if isinstance(conds, str) and conds:
            for cond in conds.split(", "):
                products_by_condition[cond].add(r["Compound"])

    gdf = pd.read_csv(gcms_path)
    product_cols = [c for c in gdf.columns
                    if c not in ("Compound", "Retention time (min)", "Bio-crude")]
    area_by_condition = {}
    for cond in product_cols:
        areas = pd.to_numeric(gdf[cond], errors="coerce").fillna(0)   # undetected -> 0 (not NaN)
        area_by_condition[cond] = dict(zip(gdf["Compound"], areas))
    return dict(products_by_condition), area_by_condition


# ── 3. RDKit helpers ─────────────────────────────────────────────────────────────

_MOL_CACHE = {}
_CANON_CACHE = {}


def get_mol(smiles):
    if not smiles:
        return None
    if smiles in _MOL_CACHE:
        return _MOL_CACHE[smiles]
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    _MOL_CACHE[smiles] = mol
    return mol


def canon(smiles):
    """Stereo-stripped canonical SMILES, or '' if unparseable."""
    if not smiles:
        return ""
    if smiles in _CANON_CACHE:
        return _CANON_CACHE[smiles]
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    out = Chem.MolToSmiles(mol, isomericSmiles=False) if mol else ""
    _CANON_CACHE[smiles] = out
    return out


def _descriptors(mol):
    """(formula, canon_smiles, C, H) for a sanitized mol."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    formula = rdMolDescriptors.CalcMolFormula(mol)
    smi = Chem.MolToSmiles(mol, isomericSmiles=False)
    return {
        "formula": formula,
        "canon":   smi,
        "C":       parse_atom_count(formula, "C"),
        "H":       parse_atom_count(formula, "H"),
    }


def _cap_fragment(frag):
    """Replace FragmentOnBonds dummy atoms with H (hydrocracking cap)."""
    from rdkit import Chem
    rw = Chem.RWMol(frag)
    for atom in rw.GetAtoms():
        if atom.GetAtomicNum() == 0:        # dummy [*]
            atom.SetAtomicNum(1)
            atom.SetIsotope(0)
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m)
        m = Chem.RemoveHs(m)
    except Exception:
        return None
    return m


def _crackable_bonds(mol):
    """Indices of non-aromatic, acyclic, single C-C bonds (true scission sites)."""
    from rdkit import Chem
    idxs = []
    for b in mol.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if (b.GetBondType() == Chem.BondType.SINGLE
                and not b.GetIsAromatic()
                and not b.IsInRing()
                and a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 6
                and not a1.GetIsAromatic() and not a2.GetIsAromatic()):
            idxs.append(b.GetIdx())
    return idxs


# ── 4. Scission enumeration ──────────────────────────────────────────────────────

def enumerate_scissions(smiles, max_cuts=1):
    """Return list of reactions: {mode, detail, fragments:[descriptor,...]}."""
    from rdkit import Chem
    mol = get_mol(smiles)
    if mol is None:
        return []
    bond_idxs = _crackable_bonds(mol)
    reactions, seen = [], set()
    for k in range(1, max_cuts + 1):
        for combo in itertools.combinations(bond_idxs, k):
            try:
                fm = Chem.FragmentOnBonds(mol, list(combo), addDummies=True)
                frags = Chem.GetMolFrags(fm, asMols=True, sanitizeFrags=False)
            except Exception:
                continue
            if len(frags) < 2:
                continue
            capped = [_cap_fragment(f) for f in frags]
            if any(c is None for c in capped):
                continue
            descs = [_descriptors(c) for c in capped]
            key = tuple(sorted(d["canon"] for d in descs))    # symmetric dedup
            if key in seen:
                continue
            seen.add(key)
            reactions.append({
                "mode":      "scission",
                "detail":    f"{k} C-C cut" + ("s" if k > 1 else ""),
                "fragments": descs,
            })
    return reactions


# ── 5. Saturation enumeration ────────────────────────────────────────────────────

def _fully_saturate(mol):
    """Reduce all C-C double/triple/aromatic bonds to single. Returns mol or None."""
    from rdkit import Chem
    rw = Chem.RWMol(mol)
    try:
        Chem.Kekulize(rw, clearAromaticFlags=True)
    except Exception:
        return None
    for b in rw.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if (a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 6
                and b.GetBondType() in (Chem.BondType.DOUBLE,
                                        Chem.BondType.TRIPLE,
                                        Chem.BondType.AROMATIC)):
            b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in rw.GetAtoms():
        a.SetIsAromatic(False)
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m)
    except Exception:
        return None
    return m


def enumerate_saturations(smiles):
    """Return list of saturation reactions (carbon skeleton unchanged, +H2)."""
    from rdkit import Chem
    mol = get_mol(smiles)
    if mol is None:
        return []
    parent_canon = canon(smiles)
    targets = []

    full = _fully_saturate(mol)
    if full is not None:
        targets.append(("full saturation", full))

    # single-site reduction of each non-aromatic C=C / C#C bond
    for b in mol.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if (not b.GetIsAromatic()
                and a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 6
                and b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)):
            rw = Chem.RWMol(mol)
            bb = rw.GetBondBetweenAtoms(a1.GetIdx(), a2.GetIdx())
            bb.SetBondType(Chem.BondType.DOUBLE
                           if b.GetBondType() == Chem.BondType.TRIPLE
                           else Chem.BondType.SINGLE)
            m = rw.GetMol()
            try:
                Chem.SanitizeMol(m)
            except Exception:
                continue
            targets.append(("partial saturation", m))

    reactions, seen = [], set()
    for detail, tm in targets:
        d = _descriptors(tm)
        if d["canon"] == parent_canon or not d["canon"]:
            continue                          # no actual change
        if d["canon"] in seen:
            continue
        seen.add(d["canon"])
        reactions.append({"mode": "saturation", "detail": detail, "fragments": [d]})
    return reactions


# ── 6. Matching to observed products ─────────────────────────────────────────────

def build_product_indices(products_by_condition, props):
    formula_index, smiles_index = {}, {}
    for cond, names in products_by_condition.items():
        fi, si = defaultdict(list), defaultdict(list)
        for nm in names:
            p = props.get(nm, {})
            if p.get("formula"):
                fi[p["formula"]].append(nm)
            c = canon(p.get("smiles", ""))
            if c:
                si[c].append(nm)
        formula_index[cond] = dict(fi)
        smiles_index[cond] = dict(si)
    return formula_index, smiles_index


def match_fragment(frag, cond, formula_index, smiles_index, area_map):
    """Tiered match: structural > formula > none. Tie-break by peak area."""
    def best(names):
        return max(names, key=lambda n: area_map.get(n, 0) or 0)

    si = smiles_index.get(cond, {})
    fi = formula_index.get(cond, {})
    if frag["canon"] and frag["canon"] in si:
        names = si[frag["canon"]]
        nm = best(names)
        return {"name": nm, "level": "structural", "peak_area": area_map.get(nm, 0) or 0}
    if frag["formula"] in fi:
        names = fi[frag["formula"]]
        nm = best(names)
        return {"name": nm, "level": "formula", "peak_area": area_map.get(nm, 0) or 0}
    return {"name": "", "level": "none", "peak_area": 0}


# ── 7. Scoring ───────────────────────────────────────────────────────────────────

def score_reaction(matches):
    levels = [m["level"] for m in matches]
    n_obs = sum(1 for lv in levels if lv != "none")
    obs_score = 4 if n_obs == len(levels) else (2 if n_obs > 0 else 0)
    n_struct = sum(1 for lv in levels if lv == "structural")
    struct_bonus = 2 if n_struct == len(levels) else (1 if n_struct > 0 else 0)
    confidence_score = obs_score + struct_bonus
    confidence = "High" if obs_score == 4 else ("Medium" if obs_score == 2 else "Low")
    return {
        "n_observed":       n_obs,
        "all_observed":     obs_score == 4,
        "obs_score":        obs_score,
        "struct_bonus":     struct_bonus,
        "confidence_score": confidence_score,
        "confidence":       confidence,
    }


# ── 8. Per-condition reaction graph ──────────────────────────────────────────────

def build_reaction_graph(cond, cond_products, props, formula_index, smiles_index, area_map,
                         threshold, max_cuts, include_saturation, weight_by_area):
    import networkx as nx

    # observed products in this condition (authoritative membership) with a known formula
    observed = {nm for nm in cond_products if props.get(nm, {}).get("formula")}
    parent_C = {nm: parse_atom_count(props[nm]["formula"], "C") for nm in observed}

    G = nx.DiGraph()
    rows, seen_keys = [], set()
    queue = deque(sorted(nm for nm in observed if parent_C[nm] >= threshold))
    visited = set()

    while queue:
        name = queue.popleft()
        if name in visited:
            continue
        visited.add(name)
        p = props.get(name, {})
        smiles, p_formula = p.get("smiles", ""), p.get("formula", "")
        if not smiles or get_mol(smiles) is None:
            continue
        p_H = parse_atom_count(p_formula, "H")
        p_C = parse_atom_count(p_formula, "C")

        reactions = enumerate_scissions(smiles, max_cuts=max_cuts)
        if include_saturation:
            reactions += enumerate_saturations(smiles)

        for rxn in reactions:
            frags = rxn["fragments"]
            matches = [match_fragment(f, cond, formula_index, smiles_index, area_map)
                       for f in frags]
            prod_canons = tuple(sorted(f["canon"] for f in frags))
            rkey = (name, rxn["mode"], prod_canons)
            if rkey in seen_keys:
                continue
            seen_keys.add(rkey)

            total_frag_H = sum(f["H"] for f in frags)
            h2_total = (total_frag_H - p_H) // 2
            if rxn["mode"] == "scission":
                h2_scission = int(rxn["detail"].split()[0])   # "1 C-C cut" -> 1
                h2_saturation = 0
            else:
                h2_scission = 0
                h2_saturation = h2_total
            score = score_reaction(matches)

            row = {
                "parent": name, "parent_formula": p_formula, "parent_C": p_C,
                "condition": cond, "reaction_mode": rxn["mode"], "detail": rxn["detail"],
                "n_products": len(frags), "n_observed": score["n_observed"],
                "all_observed": score["all_observed"],
                "h2_scission": h2_scission, "h2_saturation": h2_saturation,
                "h2_consumed": h2_total,
                "obs_score": score["obs_score"], "struct_bonus": score["struct_bonus"],
                "confidence_score": score["confidence_score"],
                "confidence": score["confidence"],
            }
            for i, (f, m) in enumerate(zip(frags, matches), 1):
                row[f"frag{i}_formula"]     = f["formula"]
                row[f"frag{i}_smiles"]      = f["canon"]
                row[f"frag{i}_match"]       = m["name"]
                row[f"frag{i}_match_level"] = m["level"]
                row[f"frag{i}_peak_area"]   = m["peak_area"]
            if weight_by_area:
                areas = [m["peak_area"] for m in matches if m["level"] != "none"]
                row["area_weight"] = min(areas) if (areas and score["all_observed"]) else 0
            row["reaction_key"] = f"{cond}|{name}|{rxn['mode']}|{'+'.join(prod_canons)}"
            rows.append(row)

            # graph edges + enqueue observed heavy products for further reaction
            for m, f in zip(matches, frags):
                if m["level"] == "none":
                    continue
                G.add_edge(name, m["name"], mode=rxn["mode"],
                           h2=h2_total, level=m["level"], detail=rxn["detail"])
                if parent_C.get(m["name"], 0) >= threshold and m["name"] not in visited:
                    queue.append(m["name"])
    return G, rows


# ── 9. Export ────────────────────────────────────────────────────────────────────

def export_results(rows):
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values(
            ["condition", "all_observed", "parent_C", "confidence_score"],
            ascending=[True, False, False, False],
        )
    df.to_csv(RESULTS_PATH, index=False, encoding="utf-8-sig")
    print(f"Results saved -> {RESULTS_PATH}  ({len(df)} reactions)")
    return df


def export_edges(graphs):
    import networkx as nx
    for cond, G in graphs.items():
        if G.number_of_edges() == 0:
            continue
        rows = [{"source": u, "target": v, "condition": cond,
                 "mode": d["mode"], "h2": d["h2"],
                 "match_level": d["level"], "detail": d["detail"]}
                for u, v, d in G.edges(data=True)]
        out = CODE_DIR / f"{EDGES_STEM}_{cond.replace('/', '-')}.csv"
        pd.DataFrame(rows).to_csv(out, index=False, encoding="utf-8-sig")
    print("Edge lists saved (per condition).")


def export_summary(df, graphs):
    import networkx as nx
    lines = ["# Secondary Reaction Network — Summary\n"]
    lines.append("*Reactions among product compounds (C–C scission + saturation). "
                 "Bio-crude is not involved — see `reaction_feasibility.py` for that.*\n")

    total = len(df)
    confirmed = df[df["all_observed"]] if total else df
    lines += [
        "## Overview\n",
        "| Metric | Value |",
        "|--------|-------|",
        f"| Total reactions enumerated | {total:,} |",
        f"| Confirmed (all products observed) | {len(confirmed):,} |",
        f"| — scission | {len(confirmed[confirmed['reaction_mode']=='scission']):,} |",
        f"| — saturation | {len(confirmed[confirmed['reaction_mode']=='saturation']):,} |",
        f"| Conditions with confirmed reactions | {confirmed['condition'].nunique() if total else 0} |",
        "",
    ]

    if total:
        lines += ["## Confirmed reactions by condition\n",
                  "| Condition | Scission | Saturation |",
                  "|-----------|---------:|-----------:|"]
        for cond in sorted(confirmed["condition"].unique()):
            sub = confirmed[confirmed["condition"] == cond]
            lines.append(f"| {cond} | "
                         f"{(sub['reaction_mode']=='scission').sum()} | "
                         f"{(sub['reaction_mode']=='saturation').sum()} |")
        lines.append("")

        lines += ["## Confirmed reactions (top 60 by parent C, then confidence)\n",
                  "| Condition | Parent | Mode | Products | h2 |",
                  "|-----------|--------|------|----------|---:|"]
        for _, r in confirmed.head(60).iterrows():
            prods = " + ".join(
                r[f"frag{i}_match"] for i in (1, 2, 3)
                if isinstance(r.get(f"frag{i}_match"), str) and r[f"frag{i}_match"]
            )
            lines.append(f"| {r['condition']} | {r['parent']} | {r['reaction_mode']} "
                         f"| {prods} | {r['h2_consumed']} |")
        lines.append("")

        # longest cracking/reaction chains per condition
        lines += ["## Longest reaction chains (per condition)\n",
                  "| Condition | Length | Path |",
                  "|-----------|-------:|------|"]
        for cond in sorted(graphs):
            G = graphs[cond]
            if G.number_of_edges() == 0 or not nx.is_directed_acyclic_graph(G):
                continue
            try:
                path = nx.dag_longest_path(G)
            except Exception:
                continue
            if len(path) >= 2:
                lines.append(f"| {cond} | {len(path)} | {' → '.join(path)} |")
        lines.append("")

    lines.append("\n---\n*[[SAF_Reaction_Analysis_Plan]] · [[Sustainable Aviation Fuel]]*")
    SUMMARY_PATH.write_text("\n".join(lines), encoding="utf-8")
    print(f"Summary saved -> {SUMMARY_PATH}")


# ── 10. Main ─────────────────────────────────────────────────────────────────────

def main(c_threshold=DEFAULT_C_THRESHOLD, max_cuts=1, include_saturation=True,
         emit_edges=False, weight_by_area=False):
    preflight_check()

    print("Loading compound properties + condition membership...")
    props = load_compound_properties(PROPS_PATH)
    products_by_condition, area_by_condition = load_condition_products(GCMS_PATH)
    formula_index, smiles_index = build_product_indices(products_by_condition, props)
    print(f"  {len(props)} compounds, {len(products_by_condition)} product conditions")

    all_rows, graphs = [], {}
    for cond in sorted(products_by_condition):
        G, rows = build_reaction_graph(
            cond, products_by_condition[cond], props, formula_index, smiles_index,
            area_by_condition.get(cond, {}),
            c_threshold, max_cuts, include_saturation, weight_by_area,
        )
        graphs[cond] = G
        all_rows.extend(rows)
        n_conf = sum(1 for r in rows if r["all_observed"])
        if rows:
            print(f"  {cond:<12} reactions={len(rows):>4}  confirmed={n_conf:>3}")

    df = export_results(all_rows)
    if emit_edges:
        export_edges(graphs)
    export_summary(df, graphs)

    if len(df):
        conf = df[df["all_observed"]]
        print(f"\nConfirmed reactions: {len(conf)}  "
              f"(scission={int((conf['reaction_mode']=='scission').sum())}, "
              f"saturation={int((conf['reaction_mode']=='saturation').sum())})")
    print("Done.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Secondary reaction network among SAF products.")
    ap.add_argument("--c-threshold", type=int, default=DEFAULT_C_THRESHOLD,
                    help="minimum carbon count for a crackable parent (default 11)")
    ap.add_argument("--max-cuts", type=int, default=1,
                    help="max simultaneous C-C scissions (default 1 -> 2 fragments)")
    ap.add_argument("--no-saturation", action="store_true",
                    help="disable double-bond / ring saturation reactions")
    ap.add_argument("--emit-edges", action="store_true",
                    help="also write per-condition edge lists")
    ap.add_argument("--weight-by-area", action="store_true",
                    help="add an area_weight column for ranking confirmed reactions")
    args = ap.parse_args()
    main(c_threshold=args.c_threshold, max_cuts=args.max_cuts,
         include_saturation=not args.no_saturation,
         emit_edges=args.emit_edges, weight_by_area=args.weight_by_area)
