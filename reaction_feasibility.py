"""
Reaction feasibility analysis: Bio-crude HDO reactants vs product fraction compounds.

Scoring (0-5, stoichiometry dominant):
  stoich_score  4 = C-balanced AND O-balanced (after post-editing)
                2 = only one balanced
                0 = neither balanced
  rule_score    1 = specific HDO rule match
                0 = general HDO or no pathway
  confidence    High ≥ 4 | Medium ≥ 2 | Low < 2
  feasible      stoich_score > 0 AND confidence_score >= 1

Post-editing balances C/O before scoring:
  excess C  → exits as CO2 / light HC byproduct        (c_ok = True)
  deficit C → hard fail                                  (c_ok = False)
  excess O  → exits as H2O byproduct                    (o_ok = True)
  deficit O (|delta| <= 2) → H2O added as co-reactant  (o_ok = True)
  deficit O (|delta| >  2) → hard fail                  (o_ok = False)
"""

import re
import json
import time
import warnings
import pandas as pd
import requests
import urllib3
from pathlib import Path
from urllib.parse import quote

# KIST network uses an SSL-intercepting proxy with a self-signed cert.
# Disable verification for outbound PubChem calls (read-only public API, low risk).
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

# ── Constants ─────────────────────────────────────────────────────────────────
CODE_DIR     = Path(__file__).parent                      # Code_Scripts/
DATA_DIR     = CODE_DIR.parent / "Scripts"                # Scripts/ (raw data)
CSV_PATH     = DATA_DIR  / "GCMS_matrix_peakarea.csv"
CACHE_PATH   = CODE_DIR  / "compound_properties_cache.json"
RESULTS_PATH = CODE_DIR  / "reaction_feasibility_results.csv"
SUMMARY_PATH = CODE_DIR  / "reaction_summary.md"

OXYGENATE_CLASSES   = {
    "methoxyphenol", "phenol", "carboxylic_acid",
    "ketone_aldehyde", "alcohol_ether", "furan_lactone", "sugar_polyol",
}
HYDROCARBON_CLASSES = {"aromatic_hc", "cyclic_hc", "aliphatic_hc"}

REACTION_RULES = {
    ("methoxyphenol",   "phenol"):          "Demethylation",
    ("methoxyphenol",   "aromatic_hc"):     "HDO + demethylation",
    ("methoxyphenol",   "cyclic_hc"):       "Full HDO + ring saturation",
    ("phenol",          "aromatic_hc"):     "Hydrogenolysis",
    ("phenol",          "cyclic_hc"):       "HDO + hydrogenation",
    ("carboxylic_acid", "aliphatic_hc"):    "Decarboxylation",
    ("ketone_aldehyde", "aliphatic_hc"):    "Hydrogenation + dehydration",
    ("ketone_aldehyde", "cyclic_hc"):       "Ring-forming aldol + HDO",
    ("furan_lactone",   "cyclic_hc"):       "Ring HDO + ring-opening",
    ("furan_lactone",   "aliphatic_hc"):    "Ring HDO + opening",
    ("alcohol_ether",   "aliphatic_hc"):    "Dehydration + hydrogenation",
    ("alcohol_ether",   "cyclic_hc"):       "Dehydration + cyclization",
    ("sugar_polyol",    "aliphatic_hc"):    "Retro-aldol + HDO",
    ("sugar_polyol",    "cyclic_hc"):       "Cyclization + HDO",
}


# ── 1. Data loading ───────────────────────────────────────────────────────────

def load_data(csv_path):
    df = pd.read_csv(csv_path)
    numeric_cols = [c for c in df.columns if c not in ("Compound", "Retention time (min)")]
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    reactants_df = df[df["Bio-crude"].notna() & (df["Bio-crude"] > 0)].copy()

    product_conditions = [
        c for c in df.columns
        if c not in ("Compound", "Retention time (min)", "Bio-crude")
    ]
    products = {}
    for cond in product_conditions:
        mask = df[cond].notna() & (df[cond] > 0)
        products[cond] = df.loc[mask, "Compound"].tolist()

    return reactants_df, products, df


# ── 2. PubChem lookup with cache ──────────────────────────────────────────────

def _pubchem_fetch_raw(name):
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{quote(name)}/property/IsomericSMILES,CanonicalSMILES,MolecularFormula,MolecularWeight/JSON"
    )
    try:
        resp = requests.get(url, timeout=15, verify=False)
        if resp.status_code != 200:
            print(f"  [PubChem] HTTP {resp.status_code} for '{name}'", flush=True)
            return None
        props = resp.json()["PropertyTable"]["Properties"][0]
        # PubChem (or KIST proxy) may return "SMILES"/"ConnectivitySMILES" instead of
        # "IsomericSMILES"/"CanonicalSMILES" — check all variants
        smiles = (props.get("IsomericSMILES")
                  or props.get("CanonicalSMILES")
                  or props.get("SMILES")
                  or props.get("ConnectivitySMILES")
                  or "")
        return {
            "smiles":  smiles,
            "formula": props.get("MolecularFormula", ""),
            "mw":      str(props.get("MolecularWeight", "")),
        }
    except Exception as e:
        print(f"  [PubChem] Error for '{name}': {type(e).__name__}: {e}", flush=True)
        return None


_HYDRO_LEVELS = (
    "Tetradecahydro", "Dodecahydro", "Decahydro", "Octahydro",
    "Hexahydro", "Tetrahydro", "Dihydro",
)
_HYDRO_BASES = (
    "naphthalene", "indene", "indane", "anthracene",
    "phenanthrene", "fluorene", "azulene",
)


def _simplify_name(name):
    prefixes = ("Cis-", "Trans-", "cis-", "trans-", "(E)-", "(Z)-", "E-", "Z-",
                "(R)-", "(S)-", "(+)-", "(-)-", "dl-", "DL-", "meso-",
                "Anti-", "anti-", "Syn-", "syn-", "Endo-", "endo-",
                "Exo-", "exo-", "Erythro-", "erythro-", "Threo-", "threo-")
    for p in prefixes:
        if name.startswith(p):
            return name[len(p):]

    # Strip garbled/Unicode stereo prefix: "(1慣,2棺,3慣)-name" → "name"
    no_unicode_prefix = re.sub(r'^\([^)]*[^\x00-\x7F][^)]*\)-?', '', name).strip()
    if no_unicode_prefix and no_unicode_prefix != name and len(no_unicode_prefix) > 3:
        return no_unicode_prefix

    # Strip trailing common alias "(o-Xylene)" from "1,2-Dimethylbenzene (o-Xylene)"
    alt = re.sub(r'\s+\([^)]+\)\s*$', '', name).strip()
    if alt and alt != name and len(alt) > 3:
        return alt

    # GCMS puts hydrogenation positions first:
    #   "1,2,3,4-Tetrahydro-1-methylnaphthalene"
    # PubChem wants substituent first:
    #   "1-methyl-1,2,3,4-tetrahydronaphthalene"
    _hydro_pat = re.compile(
        r'^([\d,]+)-(' + '|'.join(_HYDRO_LEVELS) + r')-(.+)$', re.IGNORECASE
    )
    m = _hydro_pat.match(name)
    if m:
        positions, hydro_level, rest = m.group(1), m.group(2), m.group(3)
        for base in _HYDRO_BASES:
            idx = rest.lower().find(base)
            if idx >= 0:
                substituent = rest[:idx].rstrip('-')
                base_part   = rest[idx:]
                if substituent:
                    return f"{substituent}-{positions}-{hydro_level.lower()}{base_part}"
                else:
                    return f"{positions}-{hydro_level.lower()}{base_part}"

    # Normalise "1-Methyl-decalin" → "1-methyldecalin"
    # (extra hyphen before base name, capitalised first letter)
    decalin_fix = re.sub(r'-([Dd]ecalin|[Tt]etralin)\b', lambda m: m.group(1).lower(), name)
    if decalin_fix != name:
        return decalin_fix

    # Strip embedded stereo descriptors: "1-Trans-2-cis-3-trans-X" → "1,2,3-X"
    _STEREO_WORDS = r'(?:cis|trans|syn|anti|alpha|beta|endo|exo|erythro|threo)'
    stripped = name
    prev = None
    while prev != stripped:
        prev = stripped
        stripped = re.sub(r'-' + _STEREO_WORDS + r'-', r'-',
                          stripped, flags=re.IGNORECASE)
    stripped = re.sub(r'(\d)-(?=\d)', r'\1,', stripped)
    if stripped != name and len(stripped) > 3:
        return stripped

    simplified = re.sub(r'^[0-9]+-', '', name)
    return simplified if simplified != name else None


# Common-name synonyms for GCMS compound names that PubChem doesn't index directly
_SYNONYMS = {
    "Homo-vanillin":                                "homovanillin",
    "3-Methoxy-4-hydroxyphenone":                   "acetovanillone",
    "3-(4-Hydroxy-3-methoxyphenyl)propenal":        "coniferaldehyde",
    "3,4-Dimethyl-2-butenoic acid gamma lactone":   "3,4-dimethylfuran-2(5H)-one",
    "1-Methylnaphthalene, 1,2,3,4-tetrahydro":      "1-methyltetralin",
}

_SKIP_LOOKUP = {"Unknowns", "Unknown", "unknowns", "unknown"}


def fetch_pubchem(name, cache):
    # Skip non-compound entries
    if name in _SKIP_LOOKUP:
        return {"smiles": "", "formula": "", "mw": ""}

    cached = cache.get(name)
    # Require both smiles AND formula; re-fetch if either is missing
    if cached and cached.get("smiles") and cached.get("formula"):
        return cached
    time.sleep(0.2)
    result = _pubchem_fetch_raw(name) or {}
    if not result:
        alt = _simplify_name(name)
        if alt and alt != name:
            time.sleep(0.2)
            result = _pubchem_fetch_raw(alt) or {}
    if not result:
        syn = _SYNONYMS.get(name)
        if syn:
            time.sleep(0.2)
            result = _pubchem_fetch_raw(syn) or {}
    if not result:
        result = {"smiles": "", "formula": "", "mw": ""}
    cache[name] = result
    return result


def load_cache():
    if CACHE_PATH.exists():
        with open(CACHE_PATH, "r", encoding="utf-8") as f:
            return json.load(f)
    return {}


def save_cache(cache):
    with open(CACHE_PATH, "w", encoding="utf-8") as f:
        json.dump(cache, f, ensure_ascii=False, indent=2)


# ── 3. Formula parsing ────────────────────────────────────────────────────────

def parse_atom_count(formula, atom):
    if not formula:
        return 0
    tokens = re.findall(r'([A-Z][a-z]?)(\d*)', formula)
    counts = {}
    for sym, cnt in tokens:
        if sym:
            counts[sym] = counts.get(sym, 0) + (int(cnt) if cnt else 1)
    return counts.get(atom, 0)


# ── 4. Compound classification ────────────────────────────────────────────────

def classify_by_name(name):
    """Name-based fallback when SMILES is unavailable (e.g. PubChem lookup failed)."""
    n = name.lower()
    if any(x in n for x in ["methoxyphenol", "guaiacol", "syringol"]):
        return "methoxyphenol"
    if "methoxy" in n and ("phenol" in n or "benzene" in n):
        return "methoxyphenol"
    if any(x in n for x in ["phenol", "cresol", "catechol", "hydroquinone", "resorcinol", "xylenol"]):
        return "phenol"
    if any(x in n for x in ["furanone", "furfural", "furfuryl", "lactone", "butyrolactone"]):
        return "furan_lactone"
    if "furan" in n:
        return "furan_lactone"
    if any(x in n for x in ["vanillin", "syringaldehyde", "benzaldehyde", "cinnamaldehyde"]):
        return "ketone_aldehyde"
    if "acid" in n or "anhydride" in n:
        return "carboxylic_acid"
    # Esters (methyl acetate, ethyl formate, etc.) → treated as acid class for HDO
    if any(n.endswith(s) for s in ["acetate", "formate", "propanoate", "butyrate",
                                    "valerate", "hexanoate", "benzoate", "lactate",
                                    "acrylate", "crotonate"]):
        return "carboxylic_acid"
    if any(x in n for x in ["aldehyde", "acetaldehyde", "oxobutanal"]) or n.endswith("al"):
        return "ketone_aldehyde"
    if any(x in n for x in ["ketone", "acetone"]) or n.endswith("one") or "anone" in n:
        return "ketone_aldehyde"
    if any(x in n for x in ["glucose", "fructose", "xylose", "mannose", "galactose", "allose",
                              "levoglucosan", "mannosan", "glucopyranose", "dianhydro", "sorbitol",
                              "mannitol", "glycerol", "erythritol"]):
        return "sugar_polyol"
    if any(x in n for x in ["glycol", "diol", "triol", "polyol"]):
        return "sugar_polyol"
    if any(x in n for x in ["alcohol", "methanol", "ethanol", "propanol", "butanol", "pentanol", "ether"]):
        return "alcohol_ether"
    if n.endswith("ol") and "phenol" not in n:
        return "alcohol_ether"
    # Partially saturated aromatics are cyclic_hc, not aromatic_hc.
    # Check BEFORE the aromatic_hc catch-all.
    _PARTIAL_SAT = ("tetrahydro", "dihydro", "hexahydro", "octahydro",
                    "decahydro", "dodecahydro", "tetradecahydro", "perhydro")
    _AROM_BASES  = ("naphth", "indene", "indane", "anthrac", "phenanthr", "fluoren")
    if any(p in n for p in _PARTIAL_SAT) and any(b in n for b in _AROM_BASES):
        return "cyclic_hc"
    if any(x in n for x in ["tetralin"]):
        return "cyclic_hc"
    if any(x in n for x in ["benzene", "toluene", "xylene", "naphthalene", "indene", "indane",
                              "styrene", "cumene", "cymene"]):
        return "aromatic_hc"
    if any(x in n for x in ["cyclohex", "cyclopent", "cyclooct", "decalin", "decahydro",
                              "perhydro", "bicyclo", "spiro", "norbornane"]):
        return "cyclic_hc"
    if any(x in n for x in ["methane", "ethane", "propane", "butane", "pentane", "hexane",
                              "heptane", "octane", "nonane", "decane", "undecane", "dodecane",
                              "tridecane", "tetradecane", "pentadecane", "hexadecane", "heptadecane",
                              "methylbutane", "methylpentane", "methylhexane", "methylheptane",
                              "dimethylpentane", "dimethylhexane", "dimethylheptane",
                              "trimethylpentane", "trimethylbutane"]):
        return "aliphatic_hc"
    return "unknown"


def classify_compound(smiles, formula, mw="", name=""):
    # Name-based is primary — more reliable than SMILES for human-readable names.
    # KIST proxy returns Kekulé SMILES (uppercase C, explicit =) which breaks the
    # aromatic-ring and ring-O detectors, so prefer name when it gives a result.
    if name:
        name_class = classify_by_name(name)
        if name_class != "unknown":
            return name_class

    if not smiles:
        return "unknown"

    o_count = parse_atom_count(formula, "O")
    try:
        mw_f = float(mw) if mw else 0.0
    except (ValueError, TypeError):
        mw_f = 0.0

    if o_count >= 3 and mw_f > 150:
        return "sugar_polyol"

    # Aromatic detection: lowercase atoms (aromatic SMILES) OR Kekulé benzene pattern
    has_aromatic = (
        bool(re.search(r'c', smiles)) or
        bool(re.search(r'=CC=CC=C', smiles))
    )
    # Ring-O (furan/THF): lowercase 'o' (aromatic) OR uppercase O in ring (Kekulé)
    has_furan_o  = (
        bool(re.search(r'(?<![A-Z])o', smiles)) or
        bool(re.search(r'O\d|\dO', smiles))
    )
    has_methoxy  = bool(re.search(r'COc|COC(?![(=])', smiles))
    has_ring     = bool(re.search(r'[A-Za-z]\d', smiles))
    has_carbonyl = "C(=O)" in smiles or bool(re.search(r'[A-Za-z]=O|O=[A-Za-z]', smiles))

    if o_count > 0:
        if has_furan_o and not has_methoxy and not has_aromatic:
            return "furan_lactone"
        if has_methoxy and has_aromatic:
            return "methoxyphenol"
        if has_aromatic:
            return "phenol"
        if "C(=O)O" in smiles or "OC(=O)" in smiles or "C(=O)[O-]" in smiles:
            return "carboxylic_acid"
        if has_carbonyl:
            return "furan_lactone" if (has_ring and not has_aromatic) else "ketone_aldehyde"
        return "alcohol_ether"
    else:
        if has_aromatic:
            return "aromatic_hc"
        if has_ring:
            return "cyclic_hc"
        return "aliphatic_hc"


# ── 5. Post-editing: balance C and O, record byproducts / co-reactants ────────

def combine_formula(f1, f2):
    """Return the molecular formula for f1 + f2 (sum of all atoms)."""
    atoms = {}
    for formula in (f1, f2):
        for sym, cnt in re.findall(r'([A-Z][a-z]?)(\d*)', formula):
            if sym:
                atoms[sym] = atoms.get(sym, 0) + (int(cnt) if cnt else 1)
    result = ""
    for atom in ["C", "H"]:
        n = atoms.pop(atom, 0)
        if n > 0:
            result += atom + (str(n) if n > 1 else "")
    for atom in sorted(atoms):
        n = atoms[atom]
        if n > 0:
            result += atom + (str(n) if n > 1 else "")
    return result

def post_edit_balance(r_formula, p_formula):
    """
    Attempt to balance the reaction equation by adding standard species.
    Returns (c_ok, o_ok, delta_C, delta_O, h2_consumed, byproducts, coreactants, notes).
    H2 is a reactant in HDO (consumed), never a byproduct.
    """
    if not r_formula or not p_formula:
        return False, False, 0, 0, 0, [], [], "Missing formula — stoichiometry not evaluated"

    r_C = parse_atom_count(r_formula, "C")
    r_H = parse_atom_count(r_formula, "H")
    r_O = parse_atom_count(r_formula, "O")
    p_C = parse_atom_count(p_formula, "C")
    p_H = parse_atom_count(p_formula, "H")
    p_O = parse_atom_count(p_formula, "O")

    delta_C = r_C - p_C
    delta_O = r_O - p_O

    # Degree of unsaturation: DoU = (2C + 2 - H) / 2  (O does not affect DoU)
    r_dou = max(0, (2 * r_C + 2 - r_H) // 2)
    p_dou = max(0, (2 * p_C + 2 - p_H) // 2)
    delta_dou = r_dou - p_dou  # positive = unsaturation removed (bonds/rings saturated)

    # H2 consumed (reactant, not byproduct):
    h2_deoxy = max(0, delta_O)     # 1 H2 per O removed as H2O
    h2_unsat = max(0, delta_dou)   # 1 H2 per double bond / aromatic ring saturated
    h2_crack = max(0, delta_C)     # 1 H2 per C removed via C-C scission (upper bound)
    h2_consumed = h2_deoxy + h2_unsat + h2_crack

    byproducts  = []
    coreactants = []
    notes       = []

    # Carbon balance
    if delta_C > 0:
        c_ok = True
        byproducts.append(f"CO2 or C{delta_C} light HC")
        notes.append(f"+{delta_C}C exits as CO2/light HC")
    elif delta_C == 0:
        c_ok = True
    else:
        c_ok = False
        notes.append(f"FAIL: product needs {-delta_C} extra C (impossible)")

    # Oxygen balance
    if delta_O > 0:
        o_ok = True
        byproducts.append(f"{delta_O} H2O")
        notes.append(f"{delta_O} O removed -> {delta_O} H2O byproduct")
    elif delta_O == 0:
        o_ok = True
        if r_O == 0 and p_O == 0:
            notes.append("No O in either compound (HC->HC)")
        else:
            notes.append("No net deoxygenation (ring saturation / isomerisation)")
    elif -2 <= delta_O < 0:
        o_ok = True
        n_water = -delta_O
        coreactants.append(f"{n_water} H2O")
        notes.append(f"{n_water} O added via H2O co-reactant (hydration)")
    else:
        o_ok = False
        notes.append(f"FAIL: product needs {-delta_O} extra O (exceeds hydration limit)")

    return c_ok, o_ok, delta_C, delta_O, h2_consumed, byproducts, coreactants, "; ".join(notes)


# ── 6. Reaction rule lookup ───────────────────────────────────────────────────

def check_rule(r_class, p_class):
    key = (r_class, p_class)
    if key in REACTION_RULES:
        return REACTION_RULES[key], 1
    if r_class in OXYGENATE_CLASSES and p_class in HYDROCARBON_CLASSES:
        return "General HDO", 0
    return "No known pathway", 0


# ── 7. Confidence scoring ─────────────────────────────────────────────────────

def score_confidence(c_ok, o_ok, rule_score, h2_consumed=0):
    stoich_score = 4 if (c_ok and o_ok) else (2 if (c_ok or o_ok) else 0)
    hydrogenation_score = 3 if h2_consumed > 0 else 0
    total = stoich_score + rule_score + hydrogenation_score
    label = "High" if total >= 6 else ("Medium" if total >= 3 else "Low")
    return stoich_score, hydrogenation_score, total, label


# ── 8. Matrix builder ─────────────────────────────────────────────────────────

def _find_co_product(delta_C, prod_list, p_name, all_props, area_map):
    """Return (name, formula, class) of the product in prod_list with exactly delta_C carbons.
    Prefers the compound with the highest peak area; ignores the primary product itself.
    Returns (None, None, None) if no match found.
    """
    candidates = []
    for cp_name in prod_list:
        if cp_name == p_name:
            continue
        cp_props  = all_props.get(cp_name, {})
        cp_formula = cp_props.get("formula", "")
        if not cp_formula:
            continue
        if parse_atom_count(cp_formula, "C") == delta_C:
            peak = area_map.get(cp_name, 0) or 0
            candidates.append((cp_name, cp_formula, cp_props, peak))
    if not candidates:
        return None, None, None
    # Pick highest peak area
    cp_name, cp_formula, cp_props, _ = max(candidates, key=lambda x: x[3])
    cp_class = classify_compound(cp_props.get("smiles", ""), cp_formula,
                                 cp_props.get("mw", ""), cp_name)
    return cp_name, cp_formula, cp_class


def build_matrix(reactants_df, products, all_props, df):
    reactant_area_map = dict(zip(df["Compound"], df["Bio-crude"]))
    condition_area_maps = {
        cond: dict(zip(df["Compound"], df[cond])) for cond in products
    }

    rows = []
    for _, r_row in reactants_df.iterrows():
        r_name    = r_row["Compound"]
        r_props   = all_props.get(r_name, {})
        r_smiles  = r_props.get("smiles", "")
        r_formula = r_props.get("formula", "")
        r_mw      = r_props.get("mw", "")
        r_class   = classify_compound(r_smiles, r_formula, r_mw, r_name)
        r_C       = parse_atom_count(r_formula, "C") if r_formula else None

        for cond, prod_list in products.items():
            area_map = condition_area_maps[cond]
            for p_name in prod_list:
                p_props   = all_props.get(p_name, {})
                p_smiles  = p_props.get("smiles", "")
                p_formula = p_props.get("formula", "")
                p_mw      = p_props.get("mw", "")
                p_class   = classify_compound(p_smiles, p_formula, p_mw, p_name)
                p_C       = parse_atom_count(p_formula, "C") if p_formula else None

                # Pre-filter: skip products with MORE carbons than reactant (impossible in HDO)
                if r_C is not None and p_C is not None and r_C > 0 and p_C > r_C:
                    continue

                # Co-product: if delta_C > 0, look for another product that absorbs the excess C
                co_product_name    = ""
                co_product_formula = ""
                co_product_class   = ""
                balance_formula    = p_formula  # use combined formula for balance

                if r_formula and p_formula and r_C and p_C is not None and r_C > p_C:
                    delta_C_raw = r_C - p_C
                    cp_name, cp_formula, cp_class = _find_co_product(
                        delta_C_raw, prod_list, p_name, all_props, area_map
                    )
                    if cp_name:
                        co_product_name    = cp_name
                        co_product_formula = cp_formula
                        co_product_class   = cp_class
                        balance_formula    = combine_formula(p_formula, cp_formula)

                c_ok, o_ok, delta_C, delta_O, h2_consumed, byproducts, coreactants, notes = \
                    post_edit_balance(r_formula, balance_formula)

                reaction_type, rule_score = check_rule(r_class, p_class)
                stoich_score, hydro_score, conf_score, confidence = \
                    score_confidence(c_ok, o_ok, rule_score, h2_consumed)
                feasible = stoich_score > 0 and conf_score >= 1

                rows.append({
                    "reactant":             r_name,
                    "reactant_class":       r_class,
                    "reactant_formula":     r_formula,
                    "product":              p_name,
                    "product_class":        p_class,
                    "product_formula":      p_formula,
                    "co_product":           co_product_name,
                    "co_product_formula":   co_product_formula,
                    "co_product_class":     co_product_class,
                    "condition":            cond,
                    "reaction_type":        reaction_type,
                    "delta_C":              delta_C,
                    "delta_O":              delta_O,
                    "h2_consumed":          h2_consumed,
                    "byproducts":           ", ".join(byproducts),
                    "coreactants":          ", ".join(coreactants),
                    "balance_notes":        notes,
                    "stoich_score":         stoich_score,
                    "rule_score":           rule_score,
                    "hydrogenation_score":  hydro_score,
                    "confidence_score":     conf_score,
                    "confidence":           confidence,
                    "feasible":             feasible,
                })

    return pd.DataFrame(rows)


# ── 9. Export ─────────────────────────────────────────────────────────────────

def export_results(df):
    df.to_csv(RESULTS_PATH, index=False)
    print(f"Full matrix saved -> {RESULTS_PATH}")

    feasible = df[df["feasible"]]

    lines = [
        "# SAF Reaction Feasibility — Summary\n",
        f"**Total pairs evaluated:** {len(df):,}  ",
        f"**Feasible pairs:** {len(feasible):,}  ",
        f"**High confidence:** {(feasible['confidence']=='High').sum():,}  ",
        f"**Medium confidence:** {(feasible['confidence']=='Medium').sum():,}  ",
        f"**Low confidence:** {(feasible['confidence']=='Low').sum():,}  \n",
        "## Feasible pairs by reaction type\n",
        "| Reaction type | Confidence | Pairs |",
        "|--------------|-----------|-------|",
    ]
    by_type = (
        feasible.groupby(["reaction_type", "confidence"])
        .size().reset_index(name="count")
        .sort_values(["confidence", "count"], ascending=[True, False])
    )
    for _, row in by_type.iterrows():
        lines.append(f"| {row['reaction_type']} | {row['confidence']} | {row['count']} |")

    lines += [
        "\n## Water byproduct (delta_O > 0, top 30 by delta_O)\n",
        "| Reactant | Product | Condition | delta_O | H2O produced |",
        "|---------|---------|-----------|---------|-------------|",
    ]
    for _, row in feasible[feasible["delta_O"] > 0].nlargest(30, "delta_O").iterrows():
        lines.append(
            f"| {row['reactant']} | {row['product']} | {row['condition']} "
            f"| {row['delta_O']} | {row['delta_O']} H2O |"
        )

    lines += [
        "\n## Hydration pairs (H2O co-reactant, delta_O < 0)\n",
        "| Reactant | Product | Condition | delta_O | H2O needed |",
        "|---------|---------|-----------|---------|-----------|",
    ]
    for _, row in feasible[feasible["delta_O"] < 0].iterrows():
        lines.append(
            f"| {row['reactant']} | {row['product']} | {row['condition']} "
            f"| {row['delta_O']} | {-row['delta_O']} H2O |"
        )

    lines.append("\n---\n*[[SAF_Reaction_Analysis_Plan]] · [[Sustainable Aviation Fuel]]*")

    with open(SUMMARY_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"Summary saved -> {SUMMARY_PATH}")


# ── 10. Main ──────────────────────────────────────────────────────────────────

def main(test_n=None):
    print("Loading GCMS data...")
    reactants_df, products, df = load_data(CSV_PATH)
    if test_n:
        reactants_df = reactants_df.head(test_n)
        print(f"  TEST MODE: limiting to first {test_n} reactants")
    print(f"  Reactants (Bio-crude > 0): {len(reactants_df)}")
    print(f"  Product conditions: {len(products)}")

    cache = load_cache()
    print(f"  Cache: {len(cache)} entries loaded")

    all_names = sorted(
        set(reactants_df["Compound"].tolist()) |
        {name for lst in products.values() for name in lst}
    )
    print(f"  Unique compounds to fetch: {len(all_names)}")

    all_props = {}
    newly_fetched = 0
    for i, name in enumerate(all_names, 1):
        # Check for valid cached data: require both smiles and formula
        cached_valid = (name in cache
                        and cache[name].get("smiles")
                        and cache[name].get("formula"))
        all_props[name] = fetch_pubchem(name, cache)
        if not cached_valid:
            newly_fetched += 1
            if newly_fetched % 50 == 0:
                save_cache(cache)
                print(f"  [{i}/{len(all_names)}] cache saved ({newly_fetched} fetched so far)")
    save_cache(cache)
    print(f"PubChem fetch complete. {newly_fetched} new lookups, {len(all_names) - newly_fetched} from cache.")

    # Export supplementary compound properties CSV
    props_rows = []
    for name in sorted(all_names):
        props   = all_props.get(name, {})
        formula = props.get("formula", "")
        smiles  = props.get("smiles", "")
        c_count = parse_atom_count(formula, "C") if formula else ""
        h_count = parse_atom_count(formula, "H") if formula else ""
        o_count = parse_atom_count(formula, "O") if formula else ""
        props_rows.append({
            "Compound": name,
            "formula":  formula,
            "smiles":   smiles,
            "C":        c_count,
            "H":        h_count,
            "O":        o_count,
        })
    pd.DataFrame(props_rows).to_csv(CODE_DIR / "compound_properties.csv", index=False)
    print(f"Compound properties saved -> {CODE_DIR / 'compound_properties.csv'}")

    print("Building feasibility matrix...")
    result_df = build_matrix(reactants_df, products, all_props, df)
    print(f"  Pairs generated: {len(result_df):,}")
    print(f"  Feasible: {result_df['feasible'].sum():,}")

    export_results(result_df)

    print("\n=== Confidence breakdown (feasible pairs) ===")
    feasible = result_df[result_df["feasible"]]
    print(feasible.groupby("confidence").size().to_string())
    print("\n=== Top reaction types ===")
    print(
        feasible.groupby("reaction_type")
        .size().sort_values(ascending=False).head(10).to_string()
    )
    print("\nDone.")


if __name__ == "__main__":
    main()
