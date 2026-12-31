#!/usr/bin/env python3
"""Offline smoke test: runs steps 1-2 on tiny TEST-FIXTURE files (not real data) and checks the outputs.
Run from the repo root:  python tests/smoke_test.py
The toy molecules/labels exist only to exercise the code paths - never cite results from them.
"""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run(args, cwd):
    r = subprocess.run([sys.executable] + args, cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    return r.stdout


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


with tempfile.TemporaryDirectory() as tmp:
    os.makedirs(os.path.join(tmp, "data"))
    ctrl_path = os.path.join(tmp, "data", "controls_benchmark.csv")
    shutil.copy(os.path.join(ROOT, "tests", "toy_controls.csv"), ctrl_path)
    orig_hash = sha256(ctrl_path)

    run([os.path.join(ROOT, "scripts", "01_clean_library.py"), "--input", os.path.join(ROOT, "tests", "toy_library.csv")], tmp)
    out = run([os.path.join(ROOT, "scripts", "02_screen_funnel.py"), "--topn", "6", "--min-mw", "100"], tmp)
    lib = pd.read_csv(os.path.join(tmp, "data", "fda_clean.csv"))
    top = pd.read_csv(os.path.join(tmp, "results", "stage1_top6.csv"))
    assert len(lib) == 16 and "PAINS_flag" in lib.columns and "has_boron" in lib.columns, "cleaning step changed behaviour"
    assert len(top) == 6 and "ROC-AUC" in out
    assert not top["name"].str.contains("quinone").any(), "PAINS compound should have been filtered"

    # --add-decoys must NOT mutate data/controls_benchmark.csv
    run([os.path.join(ROOT, "scripts", "02_screen_funnel.py"), "--topn", "6", "--min-mw", "100", "--add-decoys", "2"], tmp)
    assert sha256(ctrl_path) == orig_hash, "data/controls_benchmark.csv was mutated by --add-decoys!"
    assert os.path.exists(os.path.join(tmp, "results", "controls_with_decoys.csv")), "controls_with_decoys.csv missing"
print("smoke test passed")
