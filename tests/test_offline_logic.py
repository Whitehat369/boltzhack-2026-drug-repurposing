#!/usr/bin/env python3
"""Pure-stdlib offline tests verifying all critical bug fixes without needing RDKit DLLs.

Run from the repo root:
  python tests/test_offline_logic.py
Optional (pass real PDB 3U1I path via env var PDB_3U1I_PATH to verify against the real crystal structure):
  PDB_3U1I_PATH=/path/to/3U1I.pdb python tests/test_offline_logic.py
"""
import csv
import importlib.util
import json
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_module(name, rel_path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_step0_multi_copy_pdb_split_and_box():
    m0 = load_module("step0", "scripts/00_prepare_target_and_controls.py")
    # Synthetic two-copy asymmetric unit mimicking 3U1I: A/B + F (complete) vs C/D + E (partial), ~40 A apart
    def atom_line(rec, serial, name, resname, chain, resnum, x, y, z, elem):
        return (
            f"{rec:<6}{serial:>5} {name:<4} {resname:>3} {chain}{resnum:>4}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 30.00          {elem:>2}"
        )

    lines = [
        # Complex 1: NS2B chain A + NS3 chain B + complete inhibitor chain F
        *[atom_line("ATOM", i + 1, "CA", "ALA", "A", 50 + i, 0.0, 2.0, 0.0, "C") for i in range(25)],
        atom_line("ATOM", 30, "CA", "LEU", "A", 51, 3.0, 2.0, 0.0, "C"),
        *[atom_line("ATOM", 40 + i, "CA", "ALA", "B", 1 + i, 1.0, 0.0, 0.0, "C") for i in range(25)],
        atom_line("ATOM", 70, "CA", "HIS", "B", 51, 0.0, 0.0, 0.0, "C"),
        atom_line("ATOM", 71, "CA", "ASP", "B", 75, 2.0, 1.0, 0.0, "C"),
        atom_line("ATOM", 72, "CA", "SER", "B", 135, 1.0, 1.0, 1.0, "C"),
        atom_line("ATOM", 73, "CA", "GLY", "B", 151, 1.5, 0.5, 1.0, "C"),
        atom_line("ATOM", 74, "CA", "GLY", "B", 153, 2.0, 0.5, 0.5, "C"),
        atom_line("HETATM", 80, "C1", "BEZ", "F", 1, 0.0, 0.0, 1.0, "C"),
        atom_line("HETATM", 81, "CA", "NLE", "F", 2, 1.0, 0.0, 1.0, "C"),
        atom_line("ATOM", 82, "CA", "LYS", "F", 3, 1.5, 0.5, 1.0, "C"),
        atom_line("ATOM", 83, "CA", "ARG", "F", 4, 2.0, 0.5, 1.0, "C"),
        atom_line("HETATM", 84, "C", "OAR", "F", 5, 2.5, 0.5, 1.0, "C"),
        # Complex 2: NS2B chain C + NS3 chain D + partial inhibitor chain E (40 A away!)
        *[atom_line("ATOM", 100 + i, "CA", "ALA", "C", 50 + i, 40.0, 42.0, 40.0, "C") for i in range(25)],
        *[atom_line("ATOM", 140 + i, "CA", "ALA", "D", 1 + i, 41.0, 40.0, 40.0, "C") for i in range(25)],
        atom_line("ATOM", 170, "CA", "SER", "D", 135, 41.0, 41.0, 41.0, "C"),
        atom_line("ATOM", 180, "CA", "ARG", "E", 4, 41.0, 40.5, 41.0, "C"),
        atom_line("HETATM", 181, "C", "OAR", "E", 5, 41.5, 40.5, 41.0, "C"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "syn.pdb")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        atoms, _ = m0.parse_pdb(p)
        rec, lig, _, het_names, meta = m0.split_structure(atoms)
        assert meta["selected_ligand_chains"] == ["F"], meta
        assert meta["selected_receptor_chains"] == ["A", "B"], meta
        assert len([a for a in lig if a["elem"] != "H"]) == 5
        assert {a["chain"] for a in lig} == {"F"}
        center, extent, size = m0.compute_box([a for a in lig if a["elem"] != "H"])
        assert center[0] < 5.0 and size == 24.0, (center, size)
        kc = m0.detect_key_chain(rec, m0.EXPECTED_DENGUE_CAT)
        assert kc == "B", kc
        chk_lines, all_ok = m0.check_catalytic_residues(rec, center, size, m0.EXPECTED_DENGUE_CAT, kc)
        assert all_ok, chk_lines

        # Explicit --ligand-chains F must NOT pull OAR from chain E
        _, lig_f, _, _, _ = m0.split_structure(atoms, ligand_chains=["F"])
        assert {a["chain"] for a in lig_f} == {"F"}, lig_f

        # write_pdb inserts TER between chains
        out_pdb = os.path.join(tmp, "rec.pdb")
        m0.write_pdb(out_pdb, rec)
        txt = open(out_pdb, encoding="utf-8").read()
        assert "\nTER\n" in txt

    # Optional real 3U1I verification
    real_3u1i = os.environ.get("PDB_3U1I_PATH")
    if real_3u1i and os.path.exists(real_3u1i):
        atoms, _ = m0.parse_pdb(real_3u1i)
        rec, lig, _, het_names, meta = m0.split_structure(atoms)
        assert meta["selected_ligand_chains"] == ["F"], meta
        assert meta["selected_receptor_chains"] == ["A", "B"], meta
        heavy_lig = [a for a in lig if a["elem"] != "H"]
        assert len(heavy_lig) == 47, len(heavy_lig)
        center, extent, size = m0.compute_box(heavy_lig)
        kc = m0.detect_key_chain(rec, m0.EXPECTED_DENGUE_CAT)
        assert kc == "B", kc
        chk_lines, all_ok = m0.check_catalytic_residues(rec, center, size, m0.EXPECTED_DENGUE_CAT, kc)
        assert all_ok, f"Real 3U1I catalytic check failed: {chk_lines}"
        print(f"  [real 3U1I OK] chains={meta['selected_receptor_chains']}+{meta['selected_ligand_chains']}, "
              f"center={[round(x, 2) for x in center]}, size={size}, all_catalytic_in_box={all_ok}")

    # PMID formatting & serotype detection
    assert m0._fmt_pmid(16246553.0) == "16246553"
    assert m0._fmt_pmid(None) == ""
    assert m0.detect_serotype("Inhibition of DENV-2 NS2B-NS3 protease") == "DENV-2"
    assert m0.detect_serotype("Inhibition of dengue virus serotype 3") == "DENV-3"
    print("  [PASS] step 0 split, box, TER, catalytic check, PMID fmt, serotype")


def test_step3_chain_aware_contacts_and_csv_schema():
    m3 = load_module("step3", "scripts/03_dock.py")
    # Place a ligand atom within 3.0 A of BOTH NS2B LEU A:51 and NS3 HIS B:51
    lxyz = [[0.0, 0.0, 0.0]]
    lpolar = [True]
    rxyz = [[2.0, 0.0, 0.0], [2.5, 0.0, 0.0], [3.0, 0.0, 0.0]]
    rinfo = [("LEU", 51, "A"), ("MET", 75, "A"), ("HIS", 51, "B")]
    rpolar = [False, False, True]
    res = m3.analyse_pose_arrays(lxyz, lpolar, rxyz, rinfo, rpolar, {51, 75, 135}, [0.0, 0.0, 0.0], key_chain="B")
    assert res["key_contacts"] == "B:HIS51", res
    assert res["n_key_contacts"] == 1, res
    assert res["n_pocket_residues"] == 3, res
    assert res["polar_contacts"] == "B:HIS51", res

    # Verify fixed CSV schema: failed row first, succeeded row second -> readable with consistent columns
    with tempfile.TemporaryDirectory() as tmp:
        out_csv = os.path.join(tmp, "dock.csv")
        m3.append_result_row(out_csv, {"compound_id": "FAIL1", "status": "meeko_failed:boron"})
        m3.append_result_row(out_csv, {"compound_id": "OK1", "status": "ok", "vina_score": -7.2, "key_contacts": "B:HIS51"})
        with open(out_csv, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 2
        assert rows[0]["compound_id"] == "FAIL1" and rows[0]["vina_score"] == ""
        assert rows[1]["compound_id"] == "OK1" and rows[1]["vina_score"] == "-7.2"
        assert list(rows[0].keys()) == m3.OUT_COLS

        # Rigid PDBQT validator catches illegal torsion tags
        good = os.path.join(tmp, "good.pdbqt")
        bad = os.path.join(tmp, "bad.pdbqt")
        open(good, "w").write("ATOM      1  N   ALA B   1       0.000   0.000   0.000  1.00  0.00     0.000 NA\n")
        assert m3.validate_receptor_pdbqt(good) == 1
        open(bad, "w").write("ROOT\nATOM      1  N   ALA B   1       0.000   0.000   0.000  1.00  0.00     0.000 NA\nENDROOT\n")
        try:
            m3.validate_receptor_pdbqt(bad)
            raise AssertionError("Should have rejected ROOT tag")
        except SystemExit:
            pass
    assert m3.parse_vina_result_score("MODEL 1\nREMARK VINA RESULT:   -8.452  0.000  0.000\n") == -8.452
    assert m3.parse_vina_result_score("MODEL 1\nNO SCORE\n") is None
    print("  [PASS] step 3 chain-aware contacts, fixed CSV schema, rigid PDBQT check, Vina CLI parser")


def test_step5_pmid_and_doi_helpers():
    # Stub requests/pandas? Check if installed; if not, parse function AST/source safely
    try:
        m5 = load_module("step5", "scripts/05_verify_citations.py")
    except ModuleNotFoundError:
        import re
        from urllib.parse import quote
        ns = {"re": re, "quote": quote}
        src = open(os.path.join(ROOT, "scripts/05_verify_citations.py"), encoding="utf-8").read()
        # Extract pure helper functions without top-level pandas/requests imports
        start = src.index("def extract_pmids(")
        end = src.index("def pubmed(")
        exec(src[start:end], ns)

        class _FakeSeries:
            def __init__(self, vals):
                self._vals = vals
            def dropna(self):
                return [v for v in self._vals if v is not None]

        pmids = ns["extract_pmids"](_FakeSeries(["16246553.0", "12345678; 87654321", None, "nan"]))
        assert pmids == ["12345678", "16246553", "87654321"], pmids
        assert ns["normalize_doi"]("https://doi.org/10.1016/j.bmcl.2005.09.062") == "10.1016/j.bmcl.2005.09.062"
        assert ns["normalize_doi"]("doi: 10.1002/(SICI)1234") == "10.1002/(SICI)1234"
        print("  [PASS] step 5 PMID float/multi-ID extraction & DOI normalization (stdlib-extracted)")
        return

    import pandas as pd
    pmids = m5.extract_pmids(pd.Series(["16246553.0", "12345678; 87654321", None, "nan"]))
    assert pmids == ["12345678", "16246553", "87654321"], pmids
    assert m5.normalize_doi("https://doi.org/10.1016/j.bmcl.2005.09.062") == "10.1016/j.bmcl.2005.09.062"
    assert m5.normalize_doi("doi: 10.1002/(SICI)1234") == "10.1002/(SICI)1234"
    print("  [PASS] step 5 PMID float/multi-ID extraction & DOI normalization")


def test_fixtures_and_notebook():
    # Check nafamostat SMILES fixed in both toy CSVs and p-benzoquinone renamed
    with open(os.path.join(ROOT, "tests/toy_controls.csv"), encoding="utf-8") as fh:
        tc = {r["compound_id"]: r["smiles"] for r in csv.DictReader(fh)}
    with open(os.path.join(ROOT, "tests/toy_library.csv"), encoding="utf-8") as fh:
        tl = {r["id"]: r for r in csv.DictReader(fh)}
    expected_naf = "NC(=N)c1ccc2cc(OC(=O)c3ccc(NC(=N)N)cc3)ccc2c1"
    assert tc["TOY_A2"] == expected_naf and tl["T12"]["smiles"] == expected_naf
    assert tl["T16"]["name"] == "p-benzoquinone"
    # Check notebook JSON parses
    nb = json.load(open(os.path.join(ROOT, "BoltzHack_2026_Colab.ipynb"), encoding="utf-8"))
    assert nb["nbformat"] == 4 and len(nb["cells"]) >= 20
    print("  [PASS] toy fixtures (nafamostat + p-benzoquinone) and notebook JSON")


if __name__ == "__main__":
    print("Running offline logic verification tests...")
    test_step0_multi_copy_pdb_split_and_box()
    test_step3_chain_aware_contacts_and_csv_schema()
    test_step5_pmid_and_doi_helpers()
    test_fixtures_and_notebook()
    print("ALL offline logic tests passed!")
