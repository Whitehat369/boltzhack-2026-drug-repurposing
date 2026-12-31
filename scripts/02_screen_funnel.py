#!/usr/bin/env python3
"""Step 2 - calibrate on controls, then run the Stage-1 triage funnel on the cleaned drug library.

1. For every control and every library drug compute ECFP4 Tanimoto similarity to the Known Actives
   (actives are scored leave-one-out, so an active never "finds itself").
2. Compute a cationic-pharmacophore feature (basic centres, as NS2B-NS3 substrates are dibasic).
3. Measure how well each feature separates Known Actives from Known Inactives (ROC-AUC).
   Reports BOTH all-control AUC and measured-only AUC when property-matched decoys are used.
   >>> If the AUC is ~0.5, the feature is uninformative - report it honestly. <<<
4. Filter the library (not withdrawn -> PAINS-free -> drug-like) and keep the top N by combined score.

Outputs: results/stage1_top<N>.csv, results/stage1_control_scores.csv, results/stage1_aucs.json,
         results/stage1_rejected_examples.csv, results/funnel_counts.json (updated),
         and results/controls_with_decoys.csv (only when --add-decoys > 0; never mutates input CSV).
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import (canon, describe, fingerprint, pct_vs_library, standardize,  # noqa: E402
                   structure_key, tanimoto_to_many, update_json)


def truthy(series):
    return series.astype(str).str.lower().isin(["true", "1", "1.0", "yes"])


def top3(sims):
    sims = np.sort(sims)[::-1]
    return float(sims[:3].mean()) if len(sims) else 0.0


def safe_auc(y, scores):
    y = np.asarray(y, dtype=bool)
    s = np.asarray(scores, dtype=float)
    mask = np.isfinite(s)
    y, s = y[mask], s[mask]
    if y.sum() < 2 or (~y).sum() < 2:
        return None
    return round(float(roc_auc_score(y, s)), 3)


def prepare_controls(path):
    ctrl = pd.read_csv(path)
    rows, seen_keys = [], {}
    for r in ctrl.to_dict("records"):
        mol, why = standardize(r.get("smiles"))
        if mol is None:
            print(f"  dropped control {r.get('compound_id')}: {why}")
            continue
        key = structure_key(mol)
        lbl = str(r.get("label", "")).strip().lower()
        if key in seen_keys:
            if seen_keys[key] != lbl:
                sys.exit(f"ERROR: control leakage detected - structure_key {key} appears as both '{seen_keys[key]}' and '{lbl}'.")
            continue
        seen_keys[key] = lbl
        r.update(describe(mol))
        r["smiles"] = canon(mol)
        r["structure_key"] = key
        r["label"] = lbl
        if "control_class" not in r or pd.isna(r.get("control_class")):
            r["control_class"] = f"measured_{lbl}"
        r["_fp"] = fingerprint(mol)
        rows.append(r)
    return pd.DataFrame(rows)


def add_decoys(ctrl, lib, n, seed):
    """Property-matched decoys from non-withdrawn, PAINS-free library drugs. NOT proven inactives.

    Supports multiple rounds so requesting n > len(actives) can still fill n decoys when candidates exist.
    """
    rng = np.random.default_rng(seed)
    acts = ctrl[ctrl["label"] == "active"]
    act_fps = list(acts["_fp"])
    pool = lib.copy()
    if "withdrawn" in pool.columns:
        pool = pool[~truthy(pool["withdrawn"])]
    if "PAINS_flag" in pool.columns:
        pool = pool[~pool["PAINS_flag"].astype(bool)]
    used = set(ctrl["smiles"])
    new = []
    # Multiple passes across actives so we can satisfy n > len(acts)
    max_rounds = max(1, (n + max(len(acts), 1) - 1) // max(len(acts), 1) + 2)
    for _ in range(max_rounds):
        added_this_round = 0
        for _, a in acts.iterrows():
            if len(new) >= n:
                break
            cand = pool[
                (pool["MW"].between(a["MW"] - 60, a["MW"] + 60))
                & (pool["cLogP"].between(a["cLogP"] - 1.5, a["cLogP"] + 1.5))
                & ~pool["smiles"].isin(used)
            ]
            if cand.empty:
                continue
            cand = cand.sample(frac=1.0, random_state=int(rng.integers(1e9)))
            for _, c in cand.iterrows():
                mol, _ = standardize(c["smiles"])
                if mol is None:
                    continue
                fp = fingerprint(mol)
                if tanimoto_to_many(fp, act_fps).max() >= 0.35:
                    continue
                used.add(c["smiles"])
                row = {
                    "compound_id": c["id"],
                    "structure_key": structure_key(mol),
                    "label": "inactive",
                    "smiles": c["smiles"],
                    "control_class": "property_matched_decoy",
                    "_fp": fp,
                }
                row.update(describe(mol))
                new.append(row)
                added_this_round += 1
                break
        if len(new) >= n or added_this_round == 0:
            break
    print(f"added {len(new)}/{n} property-matched decoys (label them as decoys, not measured inactives!)")
    return pd.concat([ctrl, pd.DataFrame(new)], ignore_index=True) if new else ctrl


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--controls", default="data/controls_benchmark.csv")
    ap.add_argument("--library", default="data/fda_clean.csv")
    ap.add_argument("--topn", type=int, default=120)
    ap.add_argument("--w-sim", type=float, default=0.5)
    ap.add_argument("--w-cat", type=float, default=0.3)
    ap.add_argument("--w-qed", type=float, default=0.2)
    ap.add_argument("--max-lipinski", type=int, default=1, help="max Lipinski violations allowed")
    ap.add_argument("--min-mw", type=float, default=150)
    ap.add_argument("--max-mw", type=float, default=700)
    ap.add_argument("--add-decoys", type=int, default=0, help="add N property-matched decoys to a separate CSV in --outdir")
    ap.add_argument("--decoys-out", help="output path when --add-decoys > 0 (default: <outdir>/controls_with_decoys.csv)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    lib = pd.read_csv(args.library)
    ctrl = prepare_controls(args.controls)
    n_decoys_added = 0
    if args.add_decoys:
        before = len(ctrl)
        ctrl = add_decoys(ctrl, lib, args.add_decoys, args.seed)
        n_decoys_added = len(ctrl) - before
        dec_path = args.decoys_out or os.path.join(args.outdir, "controls_with_decoys.csv")
        ctrl.drop(columns=["_fp"]).to_csv(dec_path, index=False)
        print(f"wrote decoy-augmented controls -> {dec_path} (original {args.controls} was NOT modified)")

    is_act = (ctrl["label"] == "active").values
    is_decoy = (ctrl["control_class"].astype(str) == "property_matched_decoy").values
    n_act = int(is_act.sum())
    n_inact = int((~is_act).sum())
    n_meas_inact = int((~is_act & ~is_decoy).sum())
    n_decoys = int(is_decoy.sum())
    print(f"controls: {n_act} actives, {n_meas_inact} measured inactives, {n_decoys} decoys | library: {len(lib)} drugs")
    if n_act < 3 or n_inact < 3:
        sys.exit("Need at least 3 actives and 3 inactives/decoys to calibrate. Re-run step 0 or use --add-decoys.")

    act_fps = list(ctrl.loc[is_act, "_fp"])
    act_index = {i: k for k, i in enumerate(np.where(is_act)[0])}

    # ---- controls (leave-one-out for actives)
    sim_max, sim_top3 = [], []
    for i, fp in enumerate(ctrl["_fp"]):
        s = tanimoto_to_many(fp, act_fps)
        if i in act_index:
            s = np.delete(s, act_index[i])
        sim_max.append(float(s.max()) if len(s) else 0.0)
        sim_top3.append(top3(s))
    ctrl["sim_max"], ctrl["sim_top3"] = sim_max, sim_top3

    # ---- library
    lib_mols = [standardize(s)[0] for s in lib["smiles"]]
    lib = lib[[m is not None for m in lib_mols]].reset_index(drop=True)
    lib_fps = [fingerprint(m) for m in lib_mols if m is not None]
    sims = [tanimoto_to_many(fp, act_fps) for fp in lib_fps]
    lib["sim_max"] = [float(s.max()) for s in sims]
    lib["sim_top3"] = [top3(s) for s in sims]

    # ---- combined score (midpoint percentile vs library) for both groups
    for df in (lib, ctrl):
        df["pct_sim"] = pct_vs_library(df["sim_top3"], lib["sim_top3"])
        df["pct_qed"] = pct_vs_library(df["QED"], lib["QED"])
        df["cationic_score"] = np.minimum(df["cationic_groups"], 3) / 3.0
        df["combined"] = args.w_sim * df["pct_sim"] + args.w_cat * df["cationic_score"] + args.w_qed * df["pct_qed"]

    # ---- benchmark: all controls + measured-only (if decoys present)
    feats = ["sim_top3", "sim_max", "cationic_score", "QED", "MW", "combined"]
    aucs = {feat: safe_auc(is_act, ctrl[feat]) for feat in feats}
    meas_mask = ~is_decoy
    measured_aucs = {}
    if n_decoys > 0 and n_meas_inact >= 2:
        for feat in feats:
            measured_aucs[f"measured_only_{feat}"] = safe_auc(is_act[meas_mask], ctrl.loc[meas_mask, feat])
    print("\nBenchmark ROC-AUC (actives vs inactives; 0.5 = random, 1.0 = perfect):")
    for k, v in aucs.items():
        m_txt = f"  (measured-only: {measured_aucs[f'measured_only_{k}']:.3f})" if measured_aucs.get(f"measured_only_{k}") is not None else ""
        print(f"  {k:15s} {v:.3f}{m_txt}" if v is not None else f"  {k:15s} NA")
    if aucs["MW"] is not None and (aucs["MW"] > 0.75 or aucs["MW"] < 0.25):
        print("  NOTE: molecular weight alone separates your classes - the controls are size-biased, "
              "so a good AUC may just mean 'actives are bigger'. Say this in your limitations slide.")
    if aucs["combined"] is not None and aucs["combined"] < 0.6:
        print("  WARNING: combined Stage-1 score is barely better than random on your controls. "
              "Do not claim it enriches actives; report the AUC honestly and rely on docking + safety audit instead.")
    update_json(
        os.path.join(args.outdir, "stage1_aucs.json"),
        n_actives=n_act, n_inactives=n_inact, n_measured_inactives=n_meas_inact, n_decoys=n_decoys,
        **aucs, **measured_aucs,
    )
    ctrl.drop(columns=["_fp"]).to_csv(os.path.join(args.outdir, "stage1_control_scores.csv"), index=False)

    # ---- funnel filters with counts
    counts = {"library_scored": len(lib)}
    removed = []
    stage = lib.copy()
    if "withdrawn" in stage.columns:
        bad = truthy(stage["withdrawn"])
        removed.append(stage[bad].assign(reject_reason="withdrawn from market"))
        stage = stage[~bad]
    counts["after_not_withdrawn"] = len(stage)
    bad = stage["PAINS_flag"].astype(bool)
    removed.append(stage[bad].assign(reject_reason="PAINS alert: " + stage[bad]["PAINS_alerts"].astype(str)))
    stage = stage[~bad]
    counts["after_pains_free"] = len(stage)
    bad = (stage["Lipinski_violations"] > args.max_lipinski) | ~stage["MW"].between(args.min_mw, args.max_mw)
    removed.append(stage[bad].assign(reject_reason="not drug-like (Lipinski/MW window)"))
    stage = stage[~bad]
    counts["after_druglike"] = len(stage)
    top = stage.sort_values("combined", ascending=False).head(args.topn)
    counts["stage1_selected"] = len(top)
    update_json(os.path.join(args.outdir, "funnel_counts.json"), **counts)

    if n_decoys > 0:
        dec_ids = set(ctrl.loc[is_decoy, "compound_id"].astype(str))
        overlap = int(top["id"].astype(str).isin(dec_ids).sum())
        if overlap:
            print(f"  NOTE: {overlap} property-matched decoy(s) also appear in stage1_top{args.topn}.csv.")

    keep_cols = [c for c in ["id", "name", "smiles", "combined", "sim_top3", "sim_max", "cationic_groups", "QED", "MW", "cLogP",
                             "TPSA", "HBD", "HBA", "RotB", "Lipinski_violations", "Brenk_flag", "Brenk_alerts", "has_boron",
                             "oral", "parenteral", "topical", "black_box_warning", "prodrug", "first_approval"] if c in top.columns]
    top[keep_cols].to_csv(os.path.join(args.outdir, f"stage1_top{args.topn}.csv"), index=False)
    if removed:
        rej = pd.concat(removed).sort_values("combined", ascending=False).head(15)
        rej[[c for c in ["id", "name", "smiles", "combined", "sim_top3", "reject_reason"] if c in rej.columns]].to_csv(
            os.path.join(args.outdir, "stage1_rejected_examples.csv"), index=False)
    print("\nFunnel:", counts)
    print(f"Wrote {args.outdir}/stage1_top{args.topn}.csv (+ control scores, AUCs, rejected examples)")
    print(top[["name", "combined", "sim_top3", "cationic_groups"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
