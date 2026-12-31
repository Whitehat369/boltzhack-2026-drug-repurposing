#!/usr/bin/env python3
"""Step 1 - fetch the global approved-drug library from ChEMBL and clean it with RDKit.

Note: ChEMBL max_phase=4 covers globally approved small molecules (FDA, EMA, PMDA, etc.),
not strictly FDA-only. The default output filename data/fda_clean.csv is kept for compatibility.

Online:   python scripts/01_clean_library.py
Offline:  python scripts/01_clean_library.py --input some_file.csv   (needs a 'smiles' column; optional 'name','id')

Writes data/fda_clean.csv (one row per unique stereo-insensitive parent structure, aggregating
safety/route flags across duplicate salts/forms) and results/funnel_counts.json.
"""
import argparse
import os
import sys
from collections import Counter, defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import canon, describe, standardize, structure_key, update_json  # noqa: E402


def _truthy_scalar(val):
    return str(val).strip().lower() in ("true", "1", "1.0", "yes")


def _clean_name(val):
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def fetch_chembl_approved(out_csv):
    from chembl_webresource_client.new_client import new_client
    q = new_client.molecule.filter(max_phase=4, molecule_type="Small molecule").only([
        "molecule_chembl_id", "pref_name", "molecule_structures", "first_approval", "oral", "parenteral",
        "topical", "black_box_warning", "withdrawn_flag", "prodrug", "natural_product"])
    rows = []
    for m in q:
        s = (m.get("molecule_structures") or {}).get("canonical_smiles")
        rows.append({"id": m["molecule_chembl_id"], "name": m.get("pref_name"), "smiles": s,
                     "first_approval": m.get("first_approval"), "oral": m.get("oral"),
                     "parenteral": m.get("parenteral"), "topical": m.get("topical"),
                     "black_box_warning": m.get("black_box_warning"), "withdrawn": m.get("withdrawn_flag"),
                     "prodrug": m.get("prodrug"), "natural_product": m.get("natural_product")})
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    return df


def merge_duplicate_group(group):
    """Pick the most informative representative row and OR-aggregate safety/route flags.

    Prevents losing a withdrawn flag, black-box warning, oral route, or preferred name when
    two ChEMBL salt/form entries collapse to the same stereo-insensitive parent key.
    """
    rep = sorted(
        group,
        key=lambda r: (
            0 if _clean_name(r.get("name")) else 1,
            0 if r.get("smiles") and "." not in str(r.get("smiles")) else 1,
        ),
    )[0]
    merged = {k: v for k, v in rep.items() if k != "_mol"}
    for flag in ("withdrawn", "black_box_warning", "oral", "parenteral", "topical", "prodrug", "natural_product"):
        if any(flag in r for r in group):
            merged[flag] = any(_truthy_scalar(r.get(flag)) for r in group if flag in r)
    merged["duplicate_records_merged"] = len(group)
    merged["_mol"] = rep["_mol"]
    return merged


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", help="offline CSV with a 'smiles' column instead of querying ChEMBL")
    ap.add_argument("--out", default="data/fda_clean.csv")
    args = ap.parse_args()
    os.makedirs("data", exist_ok=True)
    os.makedirs("results", exist_ok=True)

    if args.input:
        raw = pd.read_csv(args.input)
        for col in ("id", "name"):
            if col not in raw.columns:
                raw[col] = raw.index.astype(str) if col == "id" else None
    else:
        raw = fetch_chembl_approved("data/chembl_approved_raw.csv")
    n_raw = len(raw)
    print(f"[1/4] raw entries (global max_phase=4 small molecules): {n_raw}")

    keep, rejected = [], Counter()
    for r in raw.to_dict("records"):
        mol, why = standardize(r.get("smiles"))
        if mol is None:
            rejected[why] += 1
            continue
        r["_mol"] = mol
        keep.append(r)
    print(f"[2/4] valid organic parents after salt-stripping / neutralising: {len(keep)}  (rejected: {dict(rejected)})")

    groups = defaultdict(list)
    for r in keep:
        groups[structure_key(r["_mol"])].append(r)
    uniq = [merge_duplicate_group(g) for g in groups.values()]
    print(f"[3/4] after de-duplication (stereo-insensitive, flags aggregated): {len(uniq)}")

    out = []
    for r in uniq:
        row = {k: v for k, v in r.items() if k != "_mol"}
        row["smiles"] = canon(r["_mol"])
        row.update(describe(r["_mol"]))
        out.append(row)
    df = pd.DataFrame(out)
    df.to_csv(args.out, index=False)
    print(f"[4/4] properties + PAINS/Brenk flags computed -> {args.out}")
    print(f"      PAINS-flagged: {int(df['PAINS_flag'].sum())} | Brenk-flagged: {int(df['Brenk_flag'].sum())} | "
          f"Lipinski violations <=1: {int((df['Lipinski_violations'] <= 1).sum())} | "
          f"boron-containing: {int(df['has_boron'].sum())}")
    update_json("results/funnel_counts.json", raw_approved=n_raw, valid_parents=len(keep), deduplicated=len(df),
                rejected_reasons=dict(rejected))


if __name__ == "__main__":
    main()
