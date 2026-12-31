#!/usr/bin/env python3
"""Step 0 - lock the target structure and build the positive/negative control benchmark.

NEEDS INTERNET (RCSB PDB + ChEMBL). Run it in Google Colab (see the notebook).

Part A (always): download the PDB entry, isolate ONE complete receptor-ligand complex when the
asymmetric unit contains multiple copies (e.g. PDB 3U1I has A/B+F and C/D+E), compute the docking
box strictly from the selected native ligand, check catalytic residues WITH chain ID and box
containment, and write data/target_pdb_info.md, data/box.txt, and data/box_meta.json.

Part B (when --chembl-target is given): pull measured IC50/Ki/Kd records for the target from ChEMBL,
filter polyprotein non-protease assays (e.g. helicase/methyltransferase), drop invalid/duplicate
records, check cross-class leakage by parent structure_key, and build data/controls_benchmark.csv.

Usage
  python scripts/00_prepare_target_and_controls.py --search "dengue NS3 protease" --check-counts
  python scripts/00_prepare_target_and_controls.py --pdb 3U1I --chembl-target CHEMBL5980
"""
import argparse
import json
import math
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

SOLVENT_IONS = {"HOH", "WAT", "GOL", "EDO", "PEG", "PGE", "PG4", "PGO", "SO4", "PO4", "CL", "NA", "K", "MG",
                "ZN", "CA", "MN", "FMT", "ACT", "DMS", "BME", "MPD", "TRS", "IOD", "BR", "NO3", "CIT", "TLA"}
MODIFIED_RES = {"MSE", "SEP", "TPO", "PTR", "CSO", "HYP", "KCX", "CME", "MLY"}  # keep modified protein residues in receptor
STANDARD_AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
               "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
EXPECTED_DENGUE_CAT = {51: "HIS", 75: "ASP", 135: "SER", 151: "GLY", 153: "GLY"}
DEFAULT_POLYPROTEIN_INCLUDE = r"protease|ns3pro|ns2b"
DEFAULT_POLYPROTEIN_EXCLUDE = r"helicase|methyltransferase|mtase|rdrp|polymerase|unwinding|atpase"


# ----------------------------------------------------------------------------- PDB handling
def parse_pdb(path):
    atoms, header = [], {"title": [], "resolution": None}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("TITLE"):
                header["title"].append(line[10:].strip())
            elif line.startswith("REMARK   2 RESOLUTION"):
                m = re.search(r"([\d.]+)\s+ANGSTROMS", line)
                header["resolution"] = m.group(1) if m else None
            elif line.startswith(("ATOM  ", "HETATM")):
                if line[16] not in (" ", "A"):
                    continue  # keep first alternate location only
                atoms.append({
                    "rec": line[:6].strip(), "name": line[12:16].strip(), "resname": line[17:20].strip(),
                    "chain": line[21], "resnum": int(line[22:26]), "line": line.rstrip("\n"),
                    "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                    "elem": (line[76:78].strip() or line[12:16].strip()[0]).upper(),
                })
    header["title"] = " ".join(header["title"])
    return atoms, header


def _min_dist(atoms_a, atoms_b):
    best = float("inf")
    for a in atoms_a:
        ax, ay, az = a["xyz"]
        for b in atoms_b:
            dx, dy, dz = ax - b["xyz"][0], ay - b["xyz"][1], az - b["xyz"][2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < best:
                best = d2
    return math.sqrt(best)


def split_structure(atoms, ligand_chains=None, ligand_resnames=None, receptor_chains=None,
                    min_chain_res=20, keep_all_chains=False, partner_cutoff=6.0):
    """Split PDB into ONE receptor complex and ONE native ligand.

    Fixes the multi-copy asymmetric-unit bug (e.g. PDB 3U1I has A/B+F and C/D+E):
    - Filters HETATM ligand atoms by chain when a chain is selected or specified.
    - Auto-selects the single most complete ligand chain when multiple exist.
    - Retains only protein chains belonging to that complex unless keep_all_chains=True.
    """
    chain_res = defaultdict(set)
    for a in atoms:
        if a["rec"] == "ATOM":
            chain_res[a["chain"]].add((a["resnum"], a["resname"]))

    auto_pep_chains = {c for c, r in chain_res.items() if len(r) < min_chain_res}
    all_het_names = {
        a["resname"] for a in atoms
        if a["rec"] == "HETATM" and a["resname"] not in (SOLVENT_IONS | MODIFIED_RES)
    }
    resname_filter = set(ligand_resnames) if ligand_resnames else all_het_names
    explicit_lig_chains = set(ligand_chains) if ligand_chains else None

    # Gather all candidate ligand atoms (peptide ATOM chains + non-solvent HETATM) grouped by chain
    cand_by_chain = defaultdict(list)
    for a in atoms:
        is_pep = (a["rec"] == "ATOM") and (a["chain"] in (explicit_lig_chains or auto_pep_chains))
        is_het = (a["rec"] == "HETATM") and (a["resname"] in resname_filter)
        if explicit_lig_chains is not None:
            if (is_pep or is_het) and a["chain"] in explicit_lig_chains:
                cand_by_chain[a["chain"]].append(a)
        elif ligand_resnames is not None:
            if is_het:
                cand_by_chain[a["chain"]].append(a)
        else:
            if is_pep or is_het:
                cand_by_chain[a["chain"]].append(a)

    warnings = []
    if explicit_lig_chains is not None:
        selected_lig_chains = sorted(c for c in explicit_lig_chains if c in cand_by_chain)
    elif cand_by_chain:
        ranked = sorted(
            cand_by_chain.items(),
            key=lambda kv: (sum(1 for a in kv[1] if a["elem"] != "H"), kv[0]),
            reverse=True,
        )
        selected_lig_chains = [ranked[0][0]]
        if len(ranked) > 1:
            summary = ", ".join(f"{c} ({sum(1 for a in lst if a['elem'] != 'H')} heavy atoms)" for c, lst in ranked)
            warnings.append(
                f"Multiple native ligand chains found [{summary}]. Auto-selected most complete chain "
                f"'{selected_lig_chains[0]}' so the docking box targets a single active site. "
                f"Override with --ligand-chains if you want another copy."
            )
    else:
        selected_lig_chains = []

    ligand = [a for c in selected_lig_chains for a in cand_by_chain[c]]
    heavy_lig = [a for a in ligand if a["elem"] != "H"]

    # Candidate protein chains (exclude peptide inhibitor chains)
    pep_excluded = explicit_lig_chains if explicit_lig_chains is not None else auto_pep_chains
    prot_by_chain = defaultdict(list)
    for a in atoms:
        is_prot_atom = (a["rec"] == "ATOM" and a["chain"] not in pep_excluded)
        is_modres = (a["rec"] == "HETATM" and a["resname"] in MODIFIED_RES and a["chain"] not in pep_excluded)
        if is_prot_atom or is_modres:
            prot_by_chain[a["chain"]].append(a)

    if receptor_chains:
        selected_rec_chains = sorted(c for c in receptor_chains if c in prot_by_chain)
    elif keep_all_chains or not heavy_lig:
        selected_rec_chains = sorted(prot_by_chain)
    else:
        # Keep only protein chains directly contacting the chosen ligand (avoids pulling
        # crystal-packing neighbor copies, e.g. 3U1I C/D touching A/B via crystal contacts)
        direct = {c for c, lst in prot_by_chain.items()
                  if _min_dist([a for a in lst if a["elem"] != "H"], heavy_lig) <= partner_cutoff}
        selected_rec_chains = sorted(direct) if direct else sorted(prot_by_chain)
        dropped = sorted(set(prot_by_chain) - set(selected_rec_chains))
        if dropped:
            warnings.append(
                f"Isolated complex around ligand chain(s) {','.join(selected_lig_chains)}: "
                f"kept receptor chain(s) {','.join(selected_rec_chains)}, excluded distant copy chain(s) "
                f"{','.join(dropped)}. Override with --receptor-chains or --keep-all-chains if a cofactor "
                f"does not directly contact the ligand."
            )

    receptor = [a for c in selected_rec_chains for a in prot_by_chain[c]]
    report = []
    for c, r in sorted(chain_res.items()):
        if c in selected_lig_chains:
            role = "selected native ligand/peptide"
        elif c in pep_excluded:
            role = "ignored alternate ligand/peptide"
        elif c in selected_rec_chains:
            role = "selected protein chain"
        else:
            role = "excluded distant protein chain"
        report.append((c, len(r), role))

    het_names = sorted({a["resname"] for a in ligand if a["rec"] == "HETATM"})
    meta = {
        "selected_ligand_chains": selected_lig_chains,
        "selected_receptor_chains": selected_rec_chains,
        "ignored_ligand_chains": sorted(c for c in cand_by_chain if c not in selected_lig_chains),
        "warnings": warnings,
    }
    return receptor, ligand, report, het_names, meta


def compute_box(heavy_lig, pad=10.0, min_edge=24.0, max_edge=28.0, override_size=None, override_center=None):
    if override_center is not None:
        center = [float(x) for x in override_center]
    else:
        n = len(heavy_lig)
        center = [sum(a["xyz"][i] for a in heavy_lig) / n for i in range(3)]
    xs = [a["xyz"][0] for a in heavy_lig]
    ys = [a["xyz"][1] for a in heavy_lig]
    zs = [a["xyz"][2] for a in heavy_lig]
    extent = [max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)] if heavy_lig else [0.0, 0.0, 0.0]
    if override_size is not None:
        size = float(override_size)
    else:
        size = float(min(max(max(extent) + pad, min_edge), max_edge))
    return center, extent, size


def inside_box(xyz, center, size):
    half = size / 2.0
    return all(abs(xyz[i] - center[i]) <= half for i in range(3))


def detect_key_chain(receptor, expected_map, override_chain=None):
    if override_chain:
        return override_chain
    by_chain = defaultdict(set)
    for a in receptor:
        if a["name"] == "CA":
            by_chain[a["chain"]].add((a["resnum"], a["resname"]))
    best_chain, best_hits = None, -1
    for c, resset in sorted(by_chain.items()):
        hits = sum(1 for num, name in expected_map.items() if (num, name) in resset)
        if hits > best_hits:
            best_chain, best_hits = c, hits
    return best_chain if best_hits > 0 else None


def check_catalytic_residues(receptor, center, size, expected_map, key_chain=None):
    """Verify catalytic residue presence (chain-aware) AND containment inside the docking box."""
    ca_lookup = {}
    for a in receptor:
        if a["name"] == "CA":
            ca_lookup[(a["chain"], a["resnum"], a["resname"])] = a["xyz"]
    lines, all_ok = [], True
    for num, resname in sorted(expected_map.items()):
        if key_chain:
            xyz = ca_lookup.get((key_chain, num, resname))
            label = f"{key_chain}:{resname}{num}"
        else:
            matches = [v for (c, n, r), v in ca_lookup.items() if n == num and r == resname]
            xyz = matches[0] if matches else None
            label = f"{resname}{num}"
        if xyz is None:
            lines.append(f"- {label}: NOT FOUND (check chain/numbering in Mol*)")
            all_ok = False
            continue
        dist = math.sqrt(sum((xyz[i] - center[i]) ** 2 for i in range(3)))
        in_b = inside_box(xyz, center, size)
        status = "OK (inside box)" if in_b else "WARNING: OUTSIDE BOX!"
        if not in_b:
            all_ok = False
        lines.append(f"- {label}: {status} (CA dist to center = {dist:.2f} A, half-box = {size / 2.0:.1f} A)")
    return lines, all_ok


def write_pdb(path, atoms):
    with open(path, "w", encoding="utf-8") as fh:
        prev_chain = None
        for a in atoms:
            if prev_chain is not None and a["chain"] != prev_chain:
                fh.write("TER\n")
            fh.write(a["line"] + "\n")
            prev_chain = a["chain"]
        if atoms:
            fh.write("TER\n")
        fh.write("END\n")


def part_a(args):
    os.makedirs("data", exist_ok=True)
    pdb_id = args.pdb.upper()
    raw = f"data/{pdb_id}.pdb"
    if not os.path.exists(raw):
        import requests
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=60)
        r.raise_for_status()
        with open(raw, "w", encoding="utf-8") as fh:
            fh.write(r.text)
    atoms, header = parse_pdb(raw)
    receptor, ligand, report, het_names, split_meta = split_structure(
        atoms,
        ligand_chains=args.ligand_chains,
        ligand_resnames=args.ligand_resnames,
        receptor_chains=args.receptor_chains,
        keep_all_chains=args.keep_all_chains,
    )
    write_pdb(f"data/receptor_{pdb_id}.pdb", receptor)
    heavy_lig = [a for a in ligand if a["elem"] != "H"]
    if heavy_lig:
        write_pdb(f"data/native_ligand_{pdb_id}.pdb", ligand)
        center, extent, size = compute_box(
            heavy_lig, pad=10.0, min_edge=24.0, max_edge=28.0,
            override_size=args.box_size, override_center=args.center,
        )
    elif args.center:
        center, extent, size = [float(x) for x in args.center], [0.0, 0.0, 0.0], float(args.box_size or 24.0)
    else:
        sys.exit("No native ligand found in this PDB entry - pass --center X Y Z (pocket centre) yourself.")

    key_chain = None
    if not args.skip_catalytic_check:
        key_chain = detect_key_chain(receptor, EXPECTED_DENGUE_CAT, args.key_chain)
        checks, all_ok = check_catalytic_residues(receptor, center, size, EXPECTED_DENGUE_CAT, key_chain)
    else:
        checks, all_ok = ["- (skipped via --skip-catalytic-check)"], True

    lines = [
        f"# Target structure: {pdb_id}", "",
        f"**Title:** {header['title']}",
        f"**Resolution:** {header['resolution']} A", "",
        "## Chains", "",
        "| chain | residues | role |", "|---|---|---|",
    ]
    lines += [f"| {c} | {n} | {role} |" for c, n, role in report]
    if split_meta["warnings"]:
        lines += ["", "## Multi-copy handling notes", ""] + [f"- {w}" for w in split_meta["warnings"]]
    lines += [
        "",
        f"**Selected native ligand chain(s):** {', '.join(split_meta['selected_ligand_chains']) or 'none'}",
        f"**Native ligand non-standard HETATM groups:** {', '.join(het_names) or 'none'}",
        f"**Native ligand heavy atoms:** {len(heavy_lig)}", "",
        "## Docking box (from the selected native ligand)", "",
        f"- centre (x, y, z): {center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}",
        f"- cubic box edge: {size:.1f} A (native ligand extent: {extent[0]:.1f} x {extent[1]:.1f} x {extent[2]:.1f} A)", "",
        f"## Catalytic residue check (chain {key_chain or 'any'})", "",
    ] + checks
    with open("data/target_pdb_info.md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    with open("data/box.txt", "w", encoding="utf-8") as fh:
        fh.write(f"{center[0]:.3f} {center[1]:.3f} {center[2]:.3f} {size:.1f}\n")
    box_meta = {
        "pdb_id": pdb_id,
        "center": [round(x, 3) for x in center],
        "size": round(size, 1),
        "key_chain": key_chain,
        "selected_ligand_chains": split_meta["selected_ligand_chains"],
        "selected_receptor_chains": split_meta["selected_receptor_chains"],
        "all_catalytic_in_box": all_ok,
    }
    with open("data/box_meta.json", "w", encoding="utf-8") as fh:
        json.dump(box_meta, fh, indent=2)
    print("\n".join(lines))
    print(f"\nWrote data/receptor_{pdb_id}.pdb, data/native_ligand_{pdb_id}.pdb, data/box.txt, data/box_meta.json, data/target_pdb_info.md")
    if not all_ok:
        print("WARNING: One or more expected catalytic residues were missing or OUTSIDE the docking box. "
              "Increase --box-size or inspect data/target_pdb_info.md before docking!", file=sys.stderr)


# ----------------------------------------------------------------------------- ChEMBL controls
def search_targets(query, check_counts=False):
    from chembl_webresource_client.new_client import new_client
    print(f"ChEMBL targets matching '{query}':\n")
    hits = list(new_client.target.search(query))[:30]
    for t in hits:
        tid = t["target_chembl_id"]
        extra = ""
        if check_counts:
            n = new_client.activity.filter(
                target_chembl_id=tid, standard_type__in=["IC50", "Ki", "Kd"], assay_type="B"
            ).only(["activity_id"]).count()
            extra = f"  [n_biochem={n}]"
        print(f"  {tid:14s} {t['target_type']:18s} {str(t['organism']):35s} {t['pref_name']}{extra}")
    print("\nIMPORTANT NOTE FOR DENGUE:")
    print("  - Targets named 'NS3 protease' (e.g. CHEMBL5705862/3/4) may have 0 biochemical IC50/Ki/Kd records.")
    print("  - 'Genome polyprotein' targets can contain DIFFERENT enzymes: CHEMBL5980 is mostly DENV-2 NS2B-NS3")
    print("    protease (with a few NS3 helicase rows filtered out by Step 0), whereas CHEMBL3308998 is NS5 methyltransferase!")
    print("  - Re-run with --check-counts to see which targets actually have biochemical records.")


def detect_serotype(desc):
    dl = str(desc or "").lower()
    hits = []
    for num, pats in (("1", ("serotype 1", "dengue 1", "dengue-1", "denv-1", "denv1", "dengue1")),
                      ("2", ("serotype 2", "dengue 2", "dengue-2", "denv-2", "denv2", "dengue2")),
                      ("3", ("serotype 3", "dengue 3", "dengue-3", "denv-3", "denv3", "dengue3")),
                      ("4", ("serotype 4", "dengue 4", "dengue-4", "denv-4", "denv4", "dengue4"))):
        if any(p in dl for p in pats):
            hits.append(f"DENV-{num}")
    return ";".join(hits) if hits else "unspecified"


def _fmt_pmid(val):
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() == "nan":
        return ""
    return re.sub(r"\.0$", "", s)


def part_b(args):
    import pandas as pd
    from chembl_webresource_client.new_client import new_client
    from utils import canon, describe, has_element, standardize, structure_key

    target_info = new_client.target.get(args.chembl_target) or {}
    pref_name = str(target_info.get("pref_name") or "")
    target_org = str(target_info.get("organism") or "")
    print(f"\nChEMBL target {args.chembl_target}: {pref_name} ({target_org})")

    fields = ["molecule_chembl_id", "canonical_smiles", "standard_type", "standard_relation", "standard_value",
              "standard_units", "assay_chembl_id", "assay_description", "document_chembl_id",
              "target_organism", "data_validity_comment", "potential_duplicate"]
    acts = new_client.activity.filter(
        target_chembl_id=args.chembl_target, standard_type__in=args.activity_types, assay_type="B"
    ).only(fields)
    raw_df = pd.DataFrame(list(acts))
    if raw_df.empty:
        sys.exit(f"No biochemical {args.activity_types} records for {args.chembl_target}. "
                 "Try --search 'dengue NS3 protease' --check-counts (for dengue, try CHEMBL5980).")
    os.makedirs("data", exist_ok=True)
    raw_df.to_csv("data/chembl_target_activities_raw.csv", index=False)
    print(f"{len(raw_df)} truly raw activity records saved to data/chembl_target_activities_raw.csv")

    df = raw_df.copy()
    # Apply assay description filtering automatically for polyprotein targets (unless disabled)
    assay_inc = args.assay_include
    assay_exc = args.assay_exclude
    if "polyprotein" in pref_name.lower() and not args.no_assay_filter:
        if assay_inc is None:
            assay_inc = DEFAULT_POLYPROTEIN_INCLUDE
        if assay_exc is None:
            assay_exc = DEFAULT_POLYPROTEIN_EXCLUDE
        print(f"Polyprotein target detected: applying assay filter include='{assay_inc}', exclude='{assay_exc}'")
    if assay_inc:
        before = len(df)
        df = df[df["assay_description"].fillna("").str.contains(assay_inc, case=False, regex=True)]
        print(f"  after --assay-include: {len(df)} (dropped {before - len(df)})")
    if assay_exc:
        before = len(df)
        df = df[~df["assay_description"].fillna("").str.contains(assay_exc, case=False, regex=True)]
        print(f"  after --assay-exclude: {len(df)} (dropped {before - len(df)})")

    if not args.keep_flagged and "data_validity_comment" in df.columns:
        before = len(df)
        df = df[df["data_validity_comment"].isna() | (df["data_validity_comment"].astype(str).str.strip() == "")]
        print(f"  dropped {before - len(df)} record(s) with data_validity_comment (use --keep-flagged to retain)")

    if "potential_duplicate" in df.columns:
        df = df.sort_values(by=["potential_duplicate"], na_position="first")

    df = df[df["standard_units"] == "nM"].copy()
    df["standard_value"] = pd.to_numeric(df["standard_value"], errors="coerce")
    df = df.dropna(subset=["standard_value", "canonical_smiles"])
    df = df[df["standard_value"] > 0].copy()
    df["value_uM"] = df["standard_value"] / 1000.0
    if df.empty:
        sys.exit("No valid positive nM records remain after filtering. Adjust filters or check target ID.")

    # Standardize first so cross-class conflict checking uses parent structure_key (not just molecule_chembl_id)
    keys, canon_smis, mws, borons = [], [], [], []
    keep_idx = []
    for idx, smi in df["canonical_smiles"].items():
        mol, _ = standardize(smi)
        if mol is None:
            continue
        mw = describe(mol)["MW"]
        if mw > args.max_mw:
            continue
        b = has_element(mol, {"B"})
        if args.exclude_boron and b:
            continue
        keep_idx.append(idx)
        keys.append(structure_key(mol))
        canon_smis.append(canon(mol))
        mws.append(mw)
        borons.append(b)
    df = df.loc[keep_idx].copy()
    df["structure_key"] = keys
    df["clean_smiles"] = canon_smis
    df["MW"] = mws
    df["has_boron"] = borons

    act = df[df["standard_relation"].isin(["=", "<", "<="]) & (df["value_uM"] <= args.active_max_um)]
    inact = df[df["standard_relation"].isin(["=", ">", ">="]) & (df["value_uM"] >= args.inactive_min_um)]
    # Exclude ANY parent structure_key that is active in ANY record (even across salt forms)
    all_active_keys = set(act["structure_key"])
    act = act.sort_values("value_uM").drop_duplicates("structure_key")
    inact = inact[~inact["structure_key"].isin(all_active_keys)]
    inact = inact.sort_values("value_uM", ascending=False).drop_duplicates("structure_key")

    def prepare(frame, label, cap):
        from rdkit import Chem
        from rdkit.Chem.Scaffolds import MurckoScaffold
        rows, per_scaffold = [], defaultdict(int)
        for _, r in frame.iterrows():
            mol = Chem.MolFromSmiles(r["clean_smiles"])
            if mol is None:
                continue
            scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "acyclic"
            if per_scaffold[scaf] >= args.per_scaffold:
                continue
            per_scaffold[scaf] += 1
            rows.append({
                "compound_id": r["molecule_chembl_id"],
                "structure_key": r["structure_key"],
                "label": label,
                "smiles": r["clean_smiles"],
                "MW": r["MW"],
                "has_boron": bool(r["has_boron"]),
                "activity_type": r["standard_type"],
                "activity_relation": r["standard_relation"],
                "activity_uM": round(float(r["value_uM"]), 4),
                "assay_chembl_id": r["assay_chembl_id"],
                "serotype_hint": detect_serotype(r.get("assay_description")),
                "assay_description": r.get("assay_description"),
                "document_chembl_id": r["document_chembl_id"],
                "control_class": "measured_" + label,
            })
            if len(rows) >= cap:
                break
        return pd.DataFrame(rows)

    a, i = prepare(act, "active", args.max_actives), prepare(inact, "inactive", args.max_inactives)
    ctrl = pd.concat([a, i], ignore_index=True)
    if ctrl.empty:
        sys.exit("No controls passed standardization/MW/scaffold filtering. Raise --max-mw or adjust thresholds.")

    docs = sorted(set(ctrl["document_chembl_id"].dropna()))
    meta = []
    for k in range(0, len(docs), 40):
        meta += list(new_client.document.filter(document_chembl_id__in=docs[k:k + 40]).only(
            ["document_chembl_id", "pubmed_id", "doi", "title", "year", "journal"]))
    if meta:
        meta_df = pd.DataFrame(meta).rename(columns={"pubmed_id": "pmid", "title": "doc_title", "year": "doc_year"})
        meta_df["pmid"] = meta_df["pmid"].map(_fmt_pmid)
        ctrl = ctrl.merge(meta_df, on="document_chembl_id", how="left")
    ctrl.to_csv("data/controls_benchmark.csv", index=False)

    n_boron = int(ctrl["has_boron"].sum())
    serotypes = ctrl["serotype_hint"].value_counts().to_dict()
    print(f"\ncontrols_benchmark.csv: {len(a)} actives (<= {args.active_max_um} uM), {len(i)} inactives (>= {args.inactive_min_um} uM)")
    print(f"  activity types: {ctrl['activity_type'].value_counts().to_dict()} | serotypes: {serotypes}")
    if "3U1I" in args.pdb.upper() and "type 2" in target_org.lower():
        print("  NOTE: PDB 3U1I is DENV-3 NS2B-NS3, while ChEMBL target organism is DENV-2. Report this cross-serotype caveat.")
    if n_boron:
        print(f"  WARNING: {n_boron} control(s) contain boron (often covalent boronic acids). "
              "Meeko/MMFF94 may fail and rigid Vina cannot model covalent binding; consider --exclude-boron.")
    if len(a) < 5:
        print("  WARNING: fewer than 5 actives. Raise --active-max-um or --max-mw, or choose another target / PDB.")
    if len(i) < 8:
        print("  NOTE: fewer than 8 measured inactives. Step 02 can add clearly-labelled property-matched decoys (--add-decoys).")
    print("Next: open data/controls_benchmark.csv and verify every PMID/DOI with step 05 and PubMed.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", default="3U1I")
    ap.add_argument("--ligand-chains", nargs="*", help="override: chain ID(s) that hold the native (peptide) ligand")
    ap.add_argument("--ligand-resnames", nargs="*", help="override: HETATM residue name(s) that form the native ligand")
    ap.add_argument("--receptor-chains", nargs="*", help="override: protein chain ID(s) to keep in the receptor")
    ap.add_argument("--keep-all-chains", action="store_true", help="keep all asymmetric-unit protein copies")
    ap.add_argument("--key-chain", help="override chain ID for the catalytic residue check (auto-detected by default)")
    ap.add_argument("--skip-catalytic-check", action="store_true", help="skip dengue His51/Asp75/Ser135/Gly151/Gly153 check")
    ap.add_argument("--center", nargs=3, type=float, help="override docking box centre")
    ap.add_argument("--box-size", type=float)
    ap.add_argument("--search", help="search ChEMBL targets by text and exit")
    ap.add_argument("--check-counts", action="store_true", help="with --search, query biochemical record counts per target")
    ap.add_argument("--chembl-target")
    ap.add_argument("--activity-types", nargs="+", default=["IC50", "Ki", "Kd"])
    ap.add_argument("--assay-include", help="regex that assay_description must match (auto-set for polyprotein targets)")
    ap.add_argument("--assay-exclude", help="regex that assay_description must NOT match (auto-set for polyprotein targets)")
    ap.add_argument("--no-assay-filter", action="store_true", help="disable automatic polyprotein assay filtering")
    ap.add_argument("--keep-flagged", action="store_true", help="retain ChEMBL rows with data_validity_comment set")
    ap.add_argument("--exclude-boron", action="store_true", help="exclude boron-containing (often covalent) controls")
    ap.add_argument("--active-max-um", type=float, default=10.0)
    ap.add_argument("--inactive-min-um", type=float, default=50.0)
    ap.add_argument("--max-mw", type=float, default=650.0)
    ap.add_argument("--max-actives", type=int, default=30)
    ap.add_argument("--max-inactives", type=int, default=30)
    ap.add_argument("--per-scaffold", type=int, default=3)
    args = ap.parse_args()
    if args.search:
        search_targets(args.search, check_counts=args.check_counts)
    else:
        part_a(args)
        if args.chembl_target:
            part_b(args)
