#!/usr/bin/env python3
"""Step 4 - publication-style figures from the pipeline outputs.

  figures/funnel_diagram.png     counts at every filter
  figures/control_benchmark.png  Known Actives vs Measured Inactives vs Decoys (if any) + library hits
  figures/top_candidates_2d.png  RDKit 2D structures of the final shortlist (or stage-2 top N)

3D pose images are made in Mol* / PyMOL (see README) - or screenshot the py3Dmol cell in the Colab notebook.
"""
import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import Draw  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import load_json  # noqa: E402

TEAL, INDIGO, AMBER, SLATE, GREY = "#0f766e", "#4f46e5", "#d97706", "#64748b", "#9ca3af"


def funnel(res, out):
    c = load_json(os.path.join(res, "funnel_counts.json"))
    final = os.path.join(res, "final_top_shortlist.csv")
    stages = [("Approved small molecules (ChEMBL, max phase 4)", c.get("raw_approved")),
              ("Valid organic parents (salts stripped)", c.get("valid_parents")),
              ("Unique structures (stereo-insensitive)", c.get("deduplicated")),
              ("Not withdrawn", c.get("after_not_withdrawn")),
              ("PAINS-free", c.get("after_pains_free")),
              ("Drug-like (Lipinski / MW window)", c.get("after_druglike")),
              ("Stage 1 triage (similarity + pharmacophore + QED)", c.get("stage1_selected")),
              ("Docked (Vina, calibrated on controls)", c.get("docked")),
              ("Top candidates sent to safety audit", c.get("stage2_top")),
              ("Final audited shortlist", len(pd.read_csv(final)) if os.path.exists(final) else None)]
    stages = [(n, int(v)) for n, v in stages if v is not None]
    if not stages or max(v for _, v in stages) == 0:
        print("no funnel counts yet - skipping funnel diagram")
        return
    top = max(v for _, v in stages)
    fig, ax = plt.subplots(figsize=(9, 0.62 * len(stages) + 1))
    cmap = plt.get_cmap("viridis")
    for i, (name, v) in enumerate(stages):
        w = max(v / top, 0.06)
        ax.barh(len(stages) - i, w, left=(1 - w) / 2, height=0.8, color=cmap(0.15 + 0.7 * i / max(len(stages) - 1, 1)))
        ax.text(0.5, len(stages) - i, f"{v:,}", ha="center", va="center", color="white", fontweight="bold", fontsize=10)
        ax.text(1.02, len(stages) - i, name, ha="left", va="center", fontsize=9)
    ax.set_xlim(0, 1.0); ax.axis("off")
    ax.set_title("Screening & safety funnel", loc="left", fontsize=13, fontweight="bold")
    fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


def strip(ax, groups, colors, ylabel, title):
    for i, (name, vals) in enumerate(groups):
        vals = np.asarray(vals, dtype=float)
        vals = vals[np.isfinite(vals)]
        if len(vals) == 0:
            continue
        x = np.random.default_rng(1).normal(i, 0.06, len(vals))
        ax.scatter(x, vals, s=26, alpha=0.8, color=colors[i], edgecolor="white", linewidth=0.4, zorder=3)
        ax.hlines(np.median(vals), i - 0.28, i + 0.28, color="black", linewidth=2, zorder=4)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{n}\n(n={len(v)})" for n, v in groups], fontsize=8.5)
    ax.set_ylabel(ylabel); ax.set_title(title, fontsize=9.8, loc="left"); ax.grid(axis="y", alpha=0.25)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def _split_controls(df, score_col):
    act = df[df["label"] == "active"][score_col].dropna()
    inact_all = df[df["label"] == "inactive"]
    if "control_class" in df.columns:
        is_decoy = inact_all["control_class"].astype(str) == "property_matched_decoy"
        meas_inact = inact_all[~is_decoy][score_col].dropna()
        decoys = inact_all[is_decoy][score_col].dropna()
    else:
        meas_inact = inact_all[score_col].dropna()
        decoys = pd.Series(dtype=float)
    groups, colors = [("Known Actives", act)], [TEAL]
    if len(meas_inact):
        groups.append(("Measured Inactives", meas_inact)); colors.append(GREY)
    if len(decoys):
        groups.append(("Decoys (untested)", decoys)); colors.append(SLATE)
    return groups, colors


def benchmark(res, out):
    sc = os.path.join(res, "stage1_control_scores.csv")
    dk = os.path.join(res, "control_docking.csv")
    panels = []
    if os.path.exists(sc):
        panels.append("sim")
    if os.path.exists(dk):
        panels.append("dock")
    if not panels:
        print("no control data yet - skipping benchmark plot")
        return
    aucs1, aucs2 = load_json(os.path.join(res, "stage1_aucs.json")), load_json(os.path.join(res, "docking_benchmark.json"))
    fig, axes = plt.subplots(1, len(panels), figsize=(6.2 * len(panels), 4.7), squeeze=False)
    k = 0
    if "sim" in panels:
        d = pd.read_csv(sc)
        groups, colors = _split_controls(d, "combined")
        auc_txt = f"AUC={aucs1.get('combined', float('nan')):.2f}"
        if "measured_only_combined" in aucs1:
            auc_txt += f" (meas={aucs1['measured_only_combined']:.2f})"
        strip(axes[0][k], groups, colors, "Stage-1 combined score (0-1)", f"A. Stage-1 triage  |  {auc_txt}")
        k += 1
    if "dock" in panels:
        d = pd.read_csv(dk).dropna(subset=["vina_score"])
        groups, colors = _split_controls(d, "vina_score")
        lib = os.path.join(res, "stage2_all_docked_ranked.csv")
        if os.path.exists(lib):
            L = pd.read_csv(lib)
            groups.append(("Library: all docked", L["vina_score"].dropna())); colors.append(INDIGO)
            groups.append(("Library: top 20", L.head(20)["vina_score"].dropna())); colors.append(AMBER)
        auc_txt = f"AUC={aucs2.get('auc_vina', float('nan')):.2f}"
        if "measured_only_auc_vina" in aucs2:
            auc_txt += f" (meas={aucs2['measured_only_auc_vina']:.2f})"
        strip(axes[0][k], groups, colors, "Vina score (kcal/mol, more negative = better)", f"B. Docking calibration  |  {auc_txt}")
        axes[0][k].invert_yaxis()
    fig.suptitle("Benchmark validation: does the pipeline beat random guessing?", fontsize=12, fontweight="bold", x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


def _find_shortlist(res):
    final = os.path.join(res, "final_top_shortlist.csv")
    if os.path.exists(final):
        return final
    top20 = os.path.join(res, "stage2_top20.csv")
    if os.path.exists(top20):
        return top20
    matches = sorted(glob.glob(os.path.join(res, "stage2_top*.csv")))
    return matches[0] if matches else None


def grid(res, out):
    src = _find_shortlist(res)
    if not src:
        print("no shortlist yet - skipping 2D grid")
        return
    d = pd.read_csv(src)
    smi_col = "smiles" if "smiles" in d else "docked_smiles"
    if smi_col not in d.columns:
        print(f"no SMILES column in {src} - skipping 2D grid")
        return
    mols, legends = [], []
    for _, r in d.head(12).iterrows():
        smi = r.get(smi_col)
        if not isinstance(smi, str) or not smi.strip():
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        mols.append(m)
        lbl = str(r.get("name", r.get("id", "")))
        legends.append(f"{lbl}  ({r['vina_score']:.1f})" if "vina_score" in d and pd.notna(r.get("vina_score")) else lbl)
    if not mols:
        print(f"no valid molecules to draw in {src} - skipping 2D grid")
        return
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(320, 260), legends=legends)
    img.save(out)
    print("wrote", out, "from", src)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="results")
    ap.add_argument("--figdir", default="figures")
    a = ap.parse_args()
    os.makedirs(a.figdir, exist_ok=True)
    funnel(a.results, os.path.join(a.figdir, "funnel_diagram.png"))
    benchmark(a.results, os.path.join(a.figdir, "control_benchmark.png"))
    grid(a.results, os.path.join(a.figdir, "top_candidates_2d.png"))
