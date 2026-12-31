#!/usr/bin/env python3
"""Step 5 - integrity check before submission (the playbook's "never submit an unverified citation").

For any CSV you pass it (controls_benchmark.csv, final_top_shortlist.csv, ...), this script:
  * checks every SMILES parses in RDKit,
  * looks up every PMID in PubMed (E-utilities) and prints title / year / first author,
  * looks up every DOI in Crossref and prints the title,
  * looks up every NCT ID on ClinicalTrials.gov and prints the title + status.
It confirms the identifiers EXIST and shows what they point to. YOU still have to open each one and confirm
it supports the claim you make with it. Needs internet (run in Colab).

  python scripts/05_verify_citations.py data/controls_benchmark.csv results/final_top_shortlist.csv
"""
import argparse
import os
import re
import sys
import time
from urllib.parse import quote

import pandas as pd
import requests

S = requests.Session()
S.headers["User-Agent"] = "boltzhack-2026-verifier/1.1"


def extract_pmids(series):
    """Safely extract PMIDs even if pandas cast an integer column with NaNs to float64 (e.g. '16246553.0')."""
    found = set()
    for val in series.dropna():
        s = str(val).strip()
        if not s or s.lower() == "nan":
            continue
        # Strip trailing .0 from float-formatted single or separated integers
        s = re.sub(r"(\d+)\.0(?=\D|$)", r"\1", s)
        for tok in re.findall(r"\b\d{4,10}\b", s):
            found.add(tok)
    return sorted(found)


def normalize_doi(raw):
    s = str(raw).strip()
    if not s or s.lower() == "nan":
        return ""
    s = re.sub(r"^https?://(?:dx\.)?doi\.org/", "", s, flags=re.I)
    s = re.sub(r"^doi:\s*", "", s, flags=re.I)
    return s.strip()


def pubmed(pmids):
    out = {}
    pmids = [p for p in pmids if p]
    for k in range(0, len(pmids), 100):
        batch = pmids[k:k + 100]
        try:
            r = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                      params={"db": "pubmed", "id": ",".join(batch), "retmode": "json"}, timeout=30)
            r.raise_for_status()
            res = r.json().get("result", {})
        except Exception as exc:
            for p in batch:
                out[p] = f"LOOKUP_ERROR: {str(exc)[:80]}"
            continue
        for p in batch:
            e = res.get(p)
            out[p] = (f"{e.get('title', '')[:110]} | {e.get('pubdate', '')[:4]} | {(e.get('authors') or [{}])[0].get('name', '')}"
                      if e and "error" not in e else "NOT FOUND")
        time.sleep(0.4)
    return out


def crossref(doi):
    clean = normalize_doi(doi)
    if not clean:
        return "EMPTY"
    try:
        r = S.get(f"https://api.crossref.org/works/{quote(clean, safe='')}", timeout=30)
        if r.status_code == 404:
            return "NOT FOUND"
        r.raise_for_status()
        m = r.json()["message"]
        return f"{(m.get('title') or [''])[0][:110]} | {(m.get('issued', {}).get('date-parts') or [['']])[0][0]}"
    except Exception as exc:
        return f"LOOKUP_ERROR: {str(exc)[:80]}"


def nct(n):
    try:
        r = S.get(f"https://clinicaltrials.gov/api/v2/studies/{quote(n, safe='')}", timeout=30)
        if r.status_code == 404:
            return "NOT FOUND"
        r.raise_for_status()
        p = r.json()["protocolSection"]
        return f"{p['identificationModule'].get('briefTitle', '')[:100]} | {p['statusModule'].get('overallStatus')}"
    except Exception as exc:
        return f"LOOKUP_ERROR: {str(exc)[:80]}"


def main(paths, out_csv="results/citation_check.csv"):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    rows = []
    for path in paths:
        df = pd.read_csv(path, dtype=str, keep_default_na=True)
        print(f"\n=== {path} ({len(df)} rows)")
        for col in df.columns:
            if col.lower() in ("smiles", "docked_smiles", "canonical_smiles"):
                blank = int(df[col].isna().sum() + (df[col].dropna().str.strip() == "").sum())
                bad = [i for i, s in df[col].dropna().items() if s.strip() and Chem.MolFromSmiles(s) is None]
                ok = len(df) - blank - len(bad)
                print(f"SMILES column '{col}': {ok} parse OK, {blank} blank, {len(bad)} FAIL {bad[:10] if bad else ''}")
        pm_cols = [c for c in df.columns if c.lower() in ("pmid", "pubmed_id", "verified_pmid", "pmids")]
        ids = sorted({p for c in pm_cols for p in extract_pmids(df[c])})
        if ids:
            for k, v in pubmed(ids).items():
                rows.append((path, "PMID", k, v)); print(f"PMID {k}: {v}")
        for c in [c for c in df.columns if c.lower() == "doi"]:
            dois = sorted({normalize_doi(x) for x in df[c].dropna() if normalize_doi(x)})
            for d in dois:
                v = crossref(d); rows.append((path, "DOI", d, v)); print(f"DOI {d}: {v}"); time.sleep(0.2)
        for c in df.columns:
            for n in sorted({m for x in df[c].dropna().astype(str) for m in re.findall(r"NCT\d{8}", x)}):
                v = nct(n); rows.append((path, "NCT", n, v)); print(f"{n}: {v}")
    os.makedirs(os.path.dirname(out_csv) or ".", exist_ok=True)
    pd.DataFrame(rows, columns=["file", "type", "id", "resolves_to"]).to_csv(out_csv, index=False)
    print(f"\nWrote {out_csv} - now OPEN each link and confirm it supports your claim.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csvs", nargs="+", help="one or more CSV files to verify")
    ap.add_argument("--out", default="results/citation_check.csv")
    args = ap.parse_args()
    main(args.csvs, args.out)
