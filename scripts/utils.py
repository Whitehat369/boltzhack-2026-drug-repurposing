"""Shared cheminformatics helpers for the BoltzHack 2026 drug-repurposing pipeline."""
from __future__ import annotations

import json
import os
import tempfile

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ALLOWED_ELEMENTS = {"C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "Se"}
VINA_RISKY_ELEMENTS = {"B", "Si", "Se"}
MIN_HEAVY, MAX_HEAVY = 8, 120

_chooser = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_uncharger = rdMolStandardize.Uncharger()
_fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)  # ECFP4


def _catalog(kind):
    params = FilterCatalogParams()
    params.AddCatalog(kind)
    return FilterCatalog(params)


PAINS = _catalog(FilterCatalogParams.FilterCatalogs.PAINS)
BRENK = _catalog(FilterCatalogParams.FilterCatalogs.BRENK)

# Cationic / basic groups. NS2B-NS3 substrates have basic residues (Arg/Lys) at P1/P2, so a
# basic centre is a literature-based pharmacophore feature. The benchmark step TESTS whether
# it actually separates your actives from inactives - it is not assumed.
_AMINE = Chem.MolFromSmarts("[NX3;!$(N-[#6]=,#*);!$(N-a);!$(N~[!#6;!#1]);$(N-[CX4])]")
_QUAT_N = Chem.MolFromSmarts("[NX4+;!$([N+]-[O-]);!$([N+]~[!#6;!#1])]")
_GUANIDINE = Chem.MolFromSmarts("[CX3](=[NX2])([NX3])[NX3]")
_AMIDINE = Chem.MolFromSmarts("[CX3;$(C-[#6,#1])](=[NX2])[NX3;!$(N-[#6]=,#*)]")


def standardize(smiles):
    """Return (mol, reason). mol is None when the entry is rejected; reason says why.

    Keeps the largest organic fragment (strips salts / counter-ions), neutralises charges
    (leaving permanent quaternary cations intact), and rejects inorganics, metal complexes
    and very small / very large entries.
    """
    if not isinstance(smiles, str) or not smiles.strip():
        return None, "empty_smiles"
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "unparsable_smiles"
    try:
        mol = _chooser.choose(mol)
        mol = _uncharger.uncharge(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None, "standardize_failed"
    symbols = {a.GetSymbol() for a in mol.GetAtoms()}
    if "C" not in symbols:
        return None, "inorganic_no_carbon"
    if not symbols <= ALLOWED_ELEMENTS:
        return None, "metal_or_unusual_element"
    heavy = mol.GetNumHeavyAtoms()
    if heavy < MIN_HEAVY:
        return None, "too_small"
    if heavy > MAX_HEAVY:
        return None, "too_large_polymer_like"
    return mol, "ok"


def canon(mol):
    return Chem.MolToSmiles(mol, canonical=True)


def structure_key(mol):
    """Stereo-insensitive key used for de-duplication (first InChIKey block).

    RDKit can return an empty string without raising for unusual structures, so only accept
    a non-empty InChIKey before falling back to non-isomeric canonical SMILES.
    """
    try:
        ik = Chem.MolToInchiKey(mol)
        if ik:
            return ik.split("-")[0]
    except Exception:
        pass
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def has_element(mol, elements):
    return any(a.GetSymbol() in elements for a in mol.GetAtoms())


def cationic_count(mol):
    idx = set()
    for patt in (_AMINE, _QUAT_N, _GUANIDINE, _AMIDINE):
        for m in mol.GetSubstructMatches(patt):
            idx.add(m[0])
    return len(idx)


def describe(mol):
    """Physicochemical properties + structural-alert flags for one RDKit molecule."""
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    violations = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    pains = [e.GetDescription() for e in PAINS.GetMatches(mol)]
    brenk = [e.GetDescription() for e in BRENK.GetMatches(mol)]
    return {
        "MW": round(mw, 2),
        "cLogP": round(logp, 2),
        "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "HBD": hbd,
        "HBA": hba,
        "RotB": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "HeavyAtoms": mol.GetNumHeavyAtoms(),
        "QED": round(QED.qed(mol), 3),
        "Lipinski_violations": violations,
        "PAINS_flag": bool(pains),
        "PAINS_alerts": ";".join(sorted(set(pains))),
        "Brenk_flag": bool(brenk),
        "Brenk_alerts": ";".join(sorted(set(brenk))),
        "cationic_groups": cationic_count(mol),
        "has_boron": has_element(mol, {"B"}),
        "vina_risky_elem": has_element(mol, VINA_RISKY_ELEMENTS),
    }


def fingerprint(mol):
    return _fpgen.GetFingerprint(mol)


def tanimoto_to_many(fp, fps):
    return np.array(DataStructs.BulkTanimotoSimilarity(fp, list(fps)))


def pct_vs_library(values, library_values):
    """Midpoint ECDF percentile vs the library (0-1), handling ties cleanly."""
    lib = np.sort(np.asarray(library_values, dtype=float))
    n = max(len(lib), 1)
    q = np.asarray(values, dtype=float)
    left = np.searchsorted(lib, q, side="left")
    right = np.searchsorted(lib, q, side="right")
    return 0.5 * (left + right) / n


def load_json(path, default=None):
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    return {} if default is None else default


def update_json(path, **kv):
    data = load_json(path)
    data.update(kv)
    parent = os.path.dirname(path) or "."
    os.makedirs(parent, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(prefix=".tmp_", suffix=".json", dir=parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(data, fh, indent=2)
        os.replace(tmp_path, path)
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
    return data
