"""
classify_reactant_product.py — split GCMS compounds into reactants vs products.

Membership is decided from the raw GCMS matrix (peak area > 0):
  reactant  → detected in the  Bio-crude  column            (feedstock)
  product   → detected in ANY other condition column        (Pd/C, A1-A5, B1-B4, C1-C2, Bench-scale)
  both      → detected in Bio-crude AND in >= 1 product column

Each compound in compound_properties.csv is tagged and written to an Excel
workbook with three tabs:
  Reactants  — every compound with Bio-crude > 0          (includes "both")
  Products   — every compound with any product column > 0 (includes "both")
  Both       — the overlap (survives feedstock -> product)

The original compound_properties.csv is left untouched.
"""

import pandas as pd
from pathlib import Path

# ── Constants ─────────────────────────────────────────────────────────────────
CODE_DIR   = Path(__file__).parent                       # Code_Scripts/
DATA_DIR   = CODE_DIR.parent / "Scripts"                 # Scripts/ (raw data)
GCMS_PATH  = DATA_DIR / "GCMS_matrix_peakarea.csv"
PROPS_PATH = CODE_DIR / "compound_properties.csv"
OUT_PATH   = CODE_DIR / "compound_properties.xlsx"

REACTANT_COL = "Bio-crude"
NON_PRODUCT_COLS = {"Compound", "Retention time (min)", REACTANT_COL}


# ── 1. Membership from the GCMS matrix ─────────────────────────────────────────

def compute_membership(gcms_path):
    """Return a DataFrame: Compound, in_biocrude, product_conditions, n_product_conditions, role."""
    df = pd.read_csv(gcms_path)

    numeric_cols = [c for c in df.columns if c not in ("Compound", "Retention time (min)")]
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    product_cols = [c for c in df.columns if c not in NON_PRODUCT_COLS]

    rows = []
    for _, r in df.iterrows():
        in_bio = bool(pd.notna(r.get(REACTANT_COL)) and r.get(REACTANT_COL) > 0)
        hits = [c for c in product_cols if pd.notna(r[c]) and r[c] > 0]
        in_prod = len(hits) > 0

        if in_bio and in_prod:
            role = "both"
        elif in_bio:
            role = "reactant"
        elif in_prod:
            role = "product"
        else:
            role = "absent"   # listed but not detected anywhere (peak area all empty/0)

        rows.append({
            "Compound":             r["Compound"],
            "in_biocrude":          in_bio,
            "in_products":          in_prod,
            "product_conditions":   ", ".join(hits),
            "n_product_conditions": len(hits),
            "role":                 role,
        })
    return pd.DataFrame(rows)


# ── 2. Merge membership onto compound properties ──────────────────────────────

def build_tagged(props_path, membership):
    props = pd.read_csv(props_path)
    merged = props.merge(membership, on="Compound", how="left")

    # Compounds in properties but absent from the matrix (shouldn't happen) → mark explicitly
    missing = merged["role"].isna()
    if missing.any():
        merged.loc[missing, ["in_biocrude", "in_products"]] = False
        merged.loc[missing, "product_conditions"] = ""
        merged.loc[missing, "n_product_conditions"] = 0
        merged.loc[missing, "role"] = "not_in_matrix"

    merged["in_biocrude"] = merged["in_biocrude"].astype(bool)
    merged["in_products"] = merged["in_products"].astype(bool)
    merged["n_product_conditions"] = merged["n_product_conditions"].fillna(0).astype(int)
    return merged


# ── 3. Write the workbook ─────────────────────────────────────────────────────

def write_workbook(tagged, out_path):
    reactants = tagged[tagged["in_biocrude"]].copy()
    products  = tagged[tagged["in_products"]].copy()
    both      = tagged[tagged["in_biocrude"] & tagged["in_products"]].copy()

    for d in (reactants, products, both):
        d.sort_values(["C", "Compound"], inplace=True, na_position="last")

    with pd.ExcelWriter(out_path, engine="openpyxl") as xl:
        reactants.to_excel(xl, sheet_name="Reactants", index=False)
        products.to_excel(xl,  sheet_name="Products",  index=False)
        both.to_excel(xl,      sheet_name="Both",      index=False)

    return reactants, products, both


# ── 4. Main ───────────────────────────────────────────────────────────────────

def main():
    print("Computing membership from GCMS matrix...")
    membership = compute_membership(GCMS_PATH)

    print("Tagging compound_properties.csv...")
    tagged = build_tagged(PROPS_PATH, membership)

    reactants, products, both = write_workbook(tagged, OUT_PATH)

    print(f"\nTagged {len(tagged)} compounds:")
    print(tagged["role"].value_counts().to_string())
    print(f"\nWorkbook tabs written -> {OUT_PATH}")
    print(f"  Reactants : {len(reactants):>4}  (Bio-crude > 0, includes 'both')")
    print(f"  Products  : {len(products):>4}  (any product column > 0, includes 'both')")
    print(f"  Both      : {len(both):>4}  (overlap)")
    print("\nDone.")


if __name__ == "__main__":
    main()
