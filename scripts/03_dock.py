#!/usr/bin/env python3
"""Step 3 - AutoDock Vina docking: controls first (calibration), then the Stage-1 candidates.

Why controls first: the absolute Vina score means nothing until you know whether YOUR setup scores
Known Actives better than Known Inactives. The script prints that ROC-AUC (and measured-only AUC
when decoys are present) before the library run.

Pipeline per ligand: SMILES -> protonate at pH 7.4 (Open Babel) -> 3D conformer (RDKit ETKDG + MMFF)
-> PDBQT (Meeko) -> Vina dock in the box -> chain-aware pose analysis (key-residue contacts, polar
contacts, overlap with the native ligand footprint).

Resumable with a FIXED CSV schema (failed ligands no longer corrupt header/column alignment).

  python scripts/03_dock.py --receptor data/receptor_3U1I.pdb --native data/native_ligand_3U1I.pdb \
         --key-residues 51 75 135 151 153
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

OUT_COLS = [
    "compound_id", "id", "name", "label", "control_class", "smiles", "docked_smiles",
    "status", "vina_score", "heavy_atoms", "heavy_atoms_source", "ligand_efficiency",
    "n_pocket_residues", "key_contacts", "n_key_contacts", "polar_contacts", "n_polar_contacts",
    "dist_to_box_centre_A", "native_footprint_overlap", "pose_file",
]


# ----------------------------------------------------------------------------- preparation
def sh(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True)


def validate_receptor_pdbqt(pdbqt_path):
    """Strip non-coordinate records (e.g. MODEL/ENDMDL/CONECT/TER emitted by Open Babel)
    and confirm the receptor contains coordinates with zero flexible torsion tags."""
    bad_tags = []
    kept = []
    stripped = []
    with open(pdbqt_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")):
                bad_tags.append(line.strip())
            elif line.startswith(("ATOM  ", "HETATM")):
                kept.append(line)
            elif line.strip():
                stripped.append(line.split()[0])
    if not kept:
        sys.exit("Receptor PDBQT is empty - check that Open Babel (obabel) is installed.")
    if bad_tags:
        sys.exit(f"Receptor PDBQT contains illegal flexible torsion tag(s) ({bad_tags[0]}). "
                 "Verify -xr rigid export before running Vina.")
    if stripped:
        from collections import Counter
        with open(pdbqt_path, "w", encoding="utf-8") as fh:
            fh.writelines(kept)
        print(f"  stripped non-coordinate receptor PDBQT tags: {dict(Counter(stripped))}")
    return len(kept)


def prep_receptor(pdb, pdbqt):
    """Convert cleaned receptor PDB to rigid PDBQT and verify integrity.

    Separates protonation (-p 7.4 -> intermediate PDB) from rigid PDBQT export (-xr)
    to reduce known Open Babel PDB->PDBQT formatting bugs when both flags are combined.
    Note: for production runs, Meeko mk_prepare_receptor.py or PDB2PQR + Reduce is preferred.
    """
    with tempfile.TemporaryDirectory() as d:
        prot_pdb = os.path.join(d, "receptor_ph74.pdb")
        try:
            sh(["obabel", pdb, "-O", prot_pdb, "-p", "7.4"])
            src = prot_pdb
        except Exception:
            print("  NOTE: Open Babel two-step protonation failed; falling back to single-step -xr -p 7.4.")
            src = pdb
        if src == prot_pdb:
            sh(["obabel", prot_pdb, "-O", pdbqt, "-xr"])
        else:
            sh(["obabel", pdb, "-O", pdbqt, "-xr", "-p", "7.4"])
    n = validate_receptor_pdbqt(pdbqt)
    print(f"receptor prepared & verified rigid: {pdbqt} ({n} atoms)")


def protonate(smiles_by_name, ph=7.4):
    """Assign pH-7.4 protonation states with Open Babel; fall back to the input SMILES on any problem."""
    with tempfile.TemporaryDirectory() as d:
        inp, out = os.path.join(d, "in.smi"), os.path.join(d, "out.smi")
        with open(inp, "w", encoding="utf-8") as fh:
            for k, s in smiles_by_name.items():
                fh.write(f"{s}\t{k}\n")
        try:
            sh(["obabel", inp, "-O", out, "-p", str(ph)])
            got = {}
            with open(out, encoding="utf-8") as fh:
                for line in fh:
                    parts = line.split()
                    if len(parts) >= 2:
                        got[parts[1]] = parts[0]
        except Exception:
            got = {}
    return {k: got.get(k, s) for k, s in smiles_by_name.items()}


def ligand_pdbqt(smiles, seed=42):
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "smiles_parse_failed"
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None, "3d_embedding_failed"
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    try:
        setups = MoleculePreparation().prepare(mol)
        if not setups:
            return None, "meeko_failed:no_setup_returned"
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    except Exception as exc:  # unsupported chemistry
        return None, f"meeko_failed:{str(exc)[:50]}"
    return (pdbqt, "ok") if ok else (None, f"meeko_failed:{str(err)[:50]}")


# ----------------------------------------------------------------------------- pose analysis (pure numpy/scipy)
def read_pdb_heavy(path):
    import numpy as np
    xyz, info, polar = [], [], []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                el = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
                if el == "H":
                    continue
                xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                info.append((line[17:20].strip(), int(line[22:26]), line[21]))
                polar.append(el in ("N", "O"))
    return np.array(xyz, dtype=float), info, np.array(polar, dtype=bool)


def read_pose(pdbqt_text):
    import numpy as np
    xyz, polar = [], []
    for line in pdbqt_text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            t = line[77:79].strip()
            if t in ("H", "HD"):
                continue
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            polar.append(t.startswith(("N", "O")))
        if line.startswith("ENDMDL"):
            break  # first (best) model only
    return np.array(xyz, dtype=float).reshape(-1, 3), np.array(polar, dtype=bool)


def analyse_pose_arrays(lxyz, lpolar, rxyz, rinfo, rpolar, key_res, center, key_chain=None, native_xyz=None):
    """Chain-aware contact analysis (fixes NS2B LEU51/MET75 colliding with NS3 HIS51/ASP75)."""
    import math
    if len(lxyz) == 0:
        raise ValueError("Empty ligand pose coordinates")

    def _dist(a, b):
        return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)

    close_res = set()
    polar_res = set()
    for li, lp in enumerate(lxyz):
        is_lp = bool(lpolar[li])
        for ri, rp in enumerate(rxyz):
            d = _dist(lp, rp)
            if d <= 4.0:
                close_res.add(rinfo[ri])
            if is_lp and bool(rpolar[ri]) and d <= 3.5:
                polar_res.add(rinfo[ri])

    # Match key residues strictly by (chain, resnum) when key_chain is known
    key_hit = sorted({
        f"{c}:{n}{i}" for (n, i, c) in close_res
        if i in key_res and (key_chain is None or c == key_chain)
    })
    polar_hit = sorted({f"{c}:{n}{i}" for (n, i, c) in polar_res})

    lmean = [sum(p[k] for p in lxyz) / len(lxyz) for k in range(3)]
    out = {
        "n_pocket_residues": len({(n, i, c) for (n, i, c) in close_res}),
        "key_contacts": " ".join(key_hit),
        "n_key_contacts": len(key_hit),
        "polar_contacts": " ".join(polar_hit),
        "n_polar_contacts": len(polar_hit),
        "dist_to_box_centre_A": round(_dist(lmean, center), 2),
    }
    if native_xyz is not None and len(native_xyz):
        overlap = sum(1 for lp in lxyz if min(_dist(lp, np_) for np_ in native_xyz) <= 4.0) / len(lxyz)
        out["native_footprint_overlap"] = round(overlap, 2)
    return out


def analyse_pose(pose_text, rec, key_res, native_xyz, center, key_chain=None):
    from scipy.spatial.distance import cdist
    import numpy as np
    lxyz, lpolar = read_pose(pose_text)
    if len(lxyz) == 0:
        raise ValueError("Empty ligand pose coordinates")
    rxyz, rinfo, rpolar = rec
    d = cdist(lxyz, rxyz)
    close = np.where((d <= 4.0).any(axis=0))[0]
    contacts = {(rinfo[j][0], rinfo[j][1], rinfo[j][2]) for j in close}
    key_hit = sorted({
        f"{c}:{n}{i}" for (n, i, c) in contacts
        if i in key_res and (key_chain is None or c == key_chain)
    })
    hb = set()
    if lpolar.any() and rpolar.any():
        sub = d[np.ix_(lpolar, rpolar)]
        ridx = np.where(rpolar)[0]
        for col in np.where((sub <= 3.5).any(axis=0))[0]:
            n, i, c = rinfo[ridx[col]]
            hb.add(f"{c}:{n}{i}")
    out = {
        "n_pocket_residues": len(contacts),
        "key_contacts": " ".join(key_hit),
        "n_key_contacts": len(key_hit),
        "polar_contacts": " ".join(sorted(hb)),
        "n_polar_contacts": len(hb),
        "dist_to_box_centre_A": round(float(np.linalg.norm(lxyz.mean(axis=0) - center)), 2),
    }
    if native_xyz is not None and len(native_xyz):
        out["native_footprint_overlap"] = round(float((cdist(lxyz, native_xyz).min(axis=1) <= 4.0).mean()), 2)
    return out


def append_result_row(out_csv, row_dict, columns=OUT_COLS):
    """Append a row using a FIXED column order so failed rows never corrupt CSV schema."""
    import csv
    file_exists = os.path.exists(out_csv) and os.path.getsize(out_csv) > 0
    if file_exists:
        with open(out_csv, newline="", encoding="utf-8") as fh:
            header = next(csv.reader(fh), [])
        if header != columns:
            raise ValueError(
                f"Existing CSV {out_csv} has incompatible columns {header}; remove or move it before resuming."
            )
    ordered = {c: row_dict.get(c) for c in columns}
    with open(out_csv, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns)
        if not file_exists:
            w.writeheader()
        w.writerow(ordered)


def safe_heavy_atoms(docked_smiles, fallback_smiles):
    from rdkit import Chem
    m = Chem.MolFromSmiles(docked_smiles) if isinstance(docked_smiles, str) else None
    if m is not None:
        return m.GetNumHeavyAtoms(), "docked_smiles"
    m2 = Chem.MolFromSmiles(fallback_smiles) if isinstance(fallback_smiles, str) else None
    if m2 is not None:
        return m2.GetNumHeavyAtoms(), "input_smiles"
    return None, "unavailable"


class _VinaCLIRunner:
    """Fallback wrapper around the official AutoDock Vina CLI binary (e.g. v1.2.7 static Linux binary).

    Used automatically when the Python `vina` bindings are not installed (such as Google Colab
    running Python 3.13 where PyPI `vina` has no prebuilt wheel).
    """
    def __init__(self, binary, seed=42):
        self.binary = binary
        self.seed = seed
        self.receptor = None
        self.center = None
        self.box_size = None
        self._last_pose = ""
        self._last_score = None

    def set_receptor(self, rigid_pdbqt_filename):
        self.receptor = rigid_pdbqt_filename

    def compute_vina_maps(self, center, box_size):
        self.center = [float(x) for x in center]
        self.box_size = [float(x) for x in box_size]

    def set_ligand_from_string(self, pdbqt_text):
        self._lig_pdbqt = pdbqt_text

    def dock(self, exhaustiveness=8, n_poses=5):
        with tempfile.TemporaryDirectory() as d:
            lig_path = os.path.join(d, "lig.pdbqt")
            out_path = os.path.join(d, "out.pdbqt")
            with open(lig_path, "w", encoding="utf-8") as fh:
                fh.write(self._lig_pdbqt)
            cmd = [
                self.binary,
                "--receptor", self.receptor,
                "--ligand", lig_path,
                "--center_x", f"{self.center[0]:.3f}",
                "--center_y", f"{self.center[1]:.3f}",
                "--center_z", f"{self.center[2]:.3f}",
                "--size_x", f"{self.box_size[0]:.1f}",
                "--size_y", f"{self.box_size[1]:.1f}",
                "--size_z", f"{self.box_size[2]:.1f}",
                "--exhaustiveness", str(int(exhaustiveness)),
                "--num_modes", str(int(n_poses)),
                "--seed", str(int(self.seed)),
                "--out", out_path,
            ]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0 or not os.path.exists(out_path):
                raise RuntimeError((r.stderr or r.stdout or "vina CLI failed").strip()[:180])
            with open(out_path, encoding="utf-8") as fh:
                self._last_pose = fh.read()
        self._last_score = parse_vina_result_score(self._last_pose)
        if self._last_score is None:
            raise RuntimeError("No REMARK VINA RESULT found in Vina CLI output")

    def energies(self, n_poses=1):
        return [[self._last_score, 0.0, 0.0]]

    def poses(self, n_poses=1):
        return self._last_pose.split("ENDMDL")[0] + "ENDMDL\n" if "ENDMDL" in self._last_pose else self._last_pose


def parse_vina_result_score(pdbqt_text):
    import re
    m = re.search(r"REMARK\s+VINA\s+RESULT:\s*([+-]?\d+(?:\.\d+)?)", pdbqt_text or "")
    return float(m.group(1)) if m else None


def init_vina(seed=42):
    """Use Python `vina` bindings if available, else fall back to the `vina` CLI binary on PATH."""
    import shutil
    try:
        from vina import Vina
        return Vina(sf_name="vina", seed=seed, verbosity=0), "python-vina"
    except ImportError:
        vina_bin = shutil.which("vina")
        if not vina_bin:
            sys.exit(
                "Neither Python package 'vina' nor the 'vina' CLI binary was found.\n"
                "On Linux/Colab Python 3.13, install the official static binary:\n"
                "  wget -q https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64 -O /usr/local/bin/vina && chmod +x /usr/local/bin/vina"
            )
        return _VinaCLIRunner(vina_bin, seed=seed), f"vina-cli ({vina_bin})"


# ----------------------------------------------------------------------------- docking loop
def dock_table(rows, name_key, v, args, rec, key_res, key_chain, native_xyz, center, out_csv, pose_dir, tag):
    import pandas as pd
    done = set(pd.read_csv(out_csv, dtype={name_key: str})[name_key].astype(str)) if os.path.exists(out_csv) and os.path.getsize(out_csv) > 0 else set()
    todo = [r for r in rows if str(r[name_key]) not in done]
    print(f"\n[{tag}] {len(rows)} ligands, {len(done)} already finished, {len(todo)} to dock")
    if not todo:
        return pd.read_csv(out_csv)
    names = {f"L{i:04d}": r for i, r in enumerate(todo)}
    prot = protonate({k: r["smiles"] for k, r in names.items()})
    t0 = time.time()
    for n, (k, r) in enumerate(names.items(), 1):
        res = {c: None for c in OUT_COLS}
        for c in args.keep_cols:
            if c in r:
                res[c] = r.get(c)
        res[name_key] = r[name_key]
        res["docked_smiles"] = prot[k]
        pdbqt, status = ligand_pdbqt(prot[k], args.seed)
        res["status"] = status
        if pdbqt is not None:
            try:
                v.set_ligand_from_string(pdbqt)
                v.dock(exhaustiveness=args.exhaustiveness, n_poses=args.n_poses)
                e = v.energies(n_poses=1)[0]
                pose = v.poses(n_poses=1)
                score = float(e[0])
                heavy, h_src = safe_heavy_atoms(prot[k], r["smiles"])
                res["vina_score"] = round(score, 3)
                res["heavy_atoms"] = heavy
                res["heavy_atoms_source"] = h_src
                res["ligand_efficiency"] = round(-score / heavy, 4) if heavy else None
                res.update(analyse_pose(pose, rec, key_res, native_xyz, center, key_chain=key_chain))
                safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in str(r[name_key]))
                pose_path = os.path.join(pose_dir, f"{tag}_{safe}.pdbqt")
                with open(pose_path, "w", encoding="utf-8") as fh:
                    fh.write(pose)
                res["pose_file"] = pose_path
            except Exception as exc:
                res["status"] = f"vina_failed:{str(exc)[:180]}"
        append_result_row(out_csv, res, OUT_COLS)
        el = time.time() - t0
        print(f"  {n}/{len(todo)} {str(r[name_key])[:28]:28s} {res.get('vina_score', 'NA')!s:>7} {res['status']}  "
              f"(ETA {el / n * (len(todo) - n) / 60:.0f} min)", flush=True)
    return pd.read_csv(out_csv)


def _safe_auc(y, scores):
    import numpy as np
    from sklearn.metrics import roc_auc_score
    y = np.asarray(y, dtype=bool)
    s = np.asarray(scores, dtype=float)
    mask = np.isfinite(s)
    y, s = y[mask], s[mask]
    if y.sum() < 2 or (~y).sum() < 2:
        return None
    return round(float(roc_auc_score(y, s)), 3)


def main():
    import numpy as np
    import pandas as pd
    from rdkit import Chem
    from utils import standardize, update_json

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--receptor", required=True, help="cleaned receptor PDB (protein only)")
    ap.add_argument("--native", help="native ligand PDB (for footprint-overlap check)")
    ap.add_argument("--box", nargs=4, type=float, metavar=("X", "Y", "Z", "SIZE"), help="default: read data/box.txt")
    ap.add_argument("--key-residues", nargs="*", type=int, default=[51, 75, 135, 151, 153])
    ap.add_argument("--key-chain", help="chain ID holding --key-residues (auto-read from data/box_meta.json if present)")
    ap.add_argument("--controls", default="data/controls_benchmark.csv")
    ap.add_argument("--library", default="results/stage1_top120.csv")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--n-poses", type=int, default=5)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--w-score", type=float, default=0.5, help="weight of Vina-score percentile in rank_score")
    ap.add_argument("--w-le", type=float, default=0.3, help="weight of ligand-efficiency percentile (set 0 if LE-AUC < 0.5)")
    ap.add_argument("--w-contacts", type=float, default=0.2, help="weight of key-residue-contact percentile")
    ap.add_argument("--skip-controls", action="store_true")
    ap.add_argument("--skip-library", action="store_true")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()
    args.keep_cols = ["compound_id", "id", "name", "label", "control_class", "smiles"]

    os.makedirs(os.path.join(args.outdir, "poses"), exist_ok=True)
    pose_dir = os.path.join(args.outdir, "poses")
    box_meta = {}
    if os.path.exists("data/box_meta.json"):
        with open("data/box_meta.json", encoding="utf-8") as fh:
            box_meta = json.load(fh)
    box = args.box or [float(x) for x in open("data/box.txt", encoding="utf-8").read().split()]
    center, size = np.array(box[:3], dtype=float), float(box[3])
    key_chain = args.key_chain or box_meta.get("key_chain")
    print(f"box centre {center.tolist()}, edge {size} A, key_chain={key_chain or 'any'}, exhaustiveness {args.exhaustiveness}")

    rec_pdbqt = os.path.join(args.outdir, "receptor.pdbqt")
    prep_receptor(args.receptor, rec_pdbqt)
    rec = read_pdb_heavy(args.receptor)
    native_xyz = read_pdb_heavy(args.native)[0] if args.native and os.path.exists(args.native) else None
    key_res = set(args.key_residues)

    v, vina_backend = init_vina(seed=args.seed)
    print(f"docking backend: {vina_backend}")
    v.set_receptor(rigid_pdbqt_filename=rec_pdbqt)
    v.compute_vina_maps(center=center.tolist(), box_size=[size] * 3)

    # ---------------- controls
    if not args.skip_controls:
        ctrl = pd.read_csv(args.controls).to_dict("records")
        std = []
        for r in ctrl:
            mol, _ = standardize(r.get("smiles"))
            if mol is not None:
                r["smiles"] = Chem.MolToSmiles(mol)
                std.append(r)
        cdf = dock_table(std, "compound_id", v, args, rec, key_res, key_chain, native_xyz, center,
                         os.path.join(args.outdir, "control_docking.csv"), pose_dir, "ctrl")
        ok = cdf.dropna(subset=["vina_score"])
        y = (ok["label"] == "active").values
        is_decoy = (ok["control_class"].astype(str) == "property_matched_decoy").values if "control_class" in ok.columns else np.zeros(len(ok), dtype=bool)
        if y.sum() >= 2 and (~y).sum() >= 2:
            auc = {
                "vina": _safe_auc(y, -ok["vina_score"]),
                "ligand_efficiency": _safe_auc(y, ok["ligand_efficiency"]),
                "key_contacts": _safe_auc(y, ok["n_key_contacts"]) if "n_key_contacts" in ok else None,
            }
            meas_extra = {}
            if is_decoy.any() and (~y & ~is_decoy).sum() >= 2:
                mm = ~is_decoy
                meas_extra = {
                    "measured_only_auc_vina": _safe_auc(y[mm], -ok.loc[mm, "vina_score"]),
                    "measured_only_auc_le": _safe_auc(y[mm], ok.loc[mm, "ligand_efficiency"]),
                    "measured_only_auc_key_contacts": _safe_auc(y[mm], ok.loc[mm, "n_key_contacts"]),
                }
            update_json(
                os.path.join(args.outdir, "docking_benchmark.json"),
                n_actives=int(y.sum()),
                n_inactives=int((~y).sum()),
                n_measured_inactives=int((~y & ~is_decoy).sum()),
                n_decoys=int(is_decoy.sum()),
                box_center=center.tolist(), box_size=size, key_chain=key_chain,
                **{f"auc_{k}": x for k, x in auc.items()},
                **meas_extra,
            )
            print(f"\nDOCKING BENCHMARK (ROC-AUC, 0.5 = random): {auc}")
            if meas_extra:
                print(f"  measured-only (excluding decoys): {meas_extra}")
            print(ok.groupby("label")["vina_score"].describe()[["count", "mean", "min", "max"]].round(2).to_string())
            if auc["ligand_efficiency"] is not None and auc["ligand_efficiency"] < 0.45:
                print("NOTE: ligand efficiency ranks your Known Actives LOWER than inactives (actives are larger). "
                      "Consider --w-le 0 --w-score 0.7 --w-contacts 0.3 for the library ranking and say why on a slide.")
            if auc["vina"] is not None and auc["vina"] < 0.6:
                print("WARNING: docking scores do not separate actives from inactives on this target/box. "
                      "That is a real result - report it. Consider a different box size, exhaustiveness 16, or another PDB entry.")

    # ---------------- library
    if not args.skip_library:
        lib_df = pd.read_csv(args.library)
        ldf = dock_table(lib_df.to_dict("records"), "id", v, args, rec, key_res, key_chain, native_xyz, center,
                         os.path.join(args.outdir, "stage2_all_docked.csv"), pose_dir, "lib")
        d = ldf.dropna(subset=["vina_score"]).copy()
        d["pct_score"] = (-d["vina_score"]).rank(pct=True)
        d["pct_le"] = d["ligand_efficiency"].rank(pct=True)
        d["pct_contacts"] = d["n_key_contacts"].rank(pct=True)
        d["rank_score"] = (args.w_score * d["pct_score"] + args.w_le * d["pct_le"] + args.w_contacts * d["pct_contacts"]).round(4)
        meta = lib_df.drop(columns=["smiles"], errors="ignore").copy()
        d["id"] = d["id"].astype(str)
        meta["id"] = meta["id"].astype(str)
        d = d.drop(columns=[c for c in meta.columns if c in d.columns and c != "id"]).merge(meta, on="id", how="left")
        d = d.sort_values("rank_score", ascending=False)
        d.to_csv(os.path.join(args.outdir, "stage2_all_docked_ranked.csv"), index=False)
        top_csv = os.path.join(args.outdir, f"stage2_top{args.top}.csv")
        d.head(args.top).to_csv(top_csv, index=False)
        update_json(os.path.join(args.outdir, "funnel_counts.json"), docked=int(len(d)), stage2_top=int(min(args.top, len(d))))
        print(f"\nWrote {top_csv} - rank_score = {args.w_score} pct(Vina) + {args.w_le} pct(ligand efficiency) + {args.w_contacts} pct(key-residue contacts)")
        print(d[["name", "vina_score", "ligand_efficiency", "key_contacts", "rank_score"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
