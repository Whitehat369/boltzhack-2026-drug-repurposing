---
name: structure-based-drug-repurposing
description: Calibrated, literature-grounded drug-repurposing screen for one disease and one protein target - controls first, then similarity triage, docking, and a clinical safety audit with verified citations.
---

# Structure-based drug repurposing (benchmark-first)

Use when the user wants repurposing candidates for a neglected, rare or drug-resistant disease and has (or can pick) one target with an experimental PDB structure and published inhibitors.

## Inputs
- `PDB_ID` of a target structure, preferably with a bound ligand (confirm single biological complex when asymmetric unit has multiple copies, e.g. `3U1I` has `A/B+F` and `C/D+E`)
- ChEMBL target ID of the same protein (find it with `00_prepare_target_and_controls.py --search "<text>" --check-counts`; for dengue NS2B-NS3 use `CHEMBL5980`, not empty `CHEMBL5705862/3/4` or NS5 `CHEMBL3308998`)
- Disease-specific safety rules in `docs/clinical_safety_rules.md` (define them BEFORE looking at scores)

## Procedure
1. **Lock the target and controls** - `python scripts/00_prepare_target_and_controls.py --pdb <PDB_ID> --chembl-target <ID>`.
   Confirm in `data/target_pdb_info.md` that one complex was isolated and all catalytic residues lie inside the box. Controls come only from ChEMBL records (measured IC50/Ki/Kd), with polyprotein non-protease assays filtered out, flagged records dropped, and PMID/DOI copied from the record. Never type an IC50 or PMID from memory.
2. **Clean the library** - `python scripts/01_clean_library.py` (global ChEMBL `max_phase=4`, largest organic fragment, stereo-insensitive de-duplication with OR-aggregated safety/route flags, descriptors, PAINS/Brenk/boron flags).
3. **Calibrate + triage** - `python scripts/02_screen_funnel.py`. Read the ROC-AUC table (both all-control and measured-only if `--add-decoys` is used). If the combined score is not better than ~0.6, say so in the report.
4. **Dock controls first** - `python scripts/03_dock.py ... --skip-library`; read the docking ROC-AUC and chain-aware key-residue contacts. Then dock the Stage-1 set with `--skip-controls`.
5. **Safety audit (human + agent)** - for each of the top 20: approved indication, route, label warnings, trials; apply rules `R1-R10`; classify Tier 1 (validation hit already in literature) / Tier 2 (novel hypothesis) / Reject with the specific rule.
6. **Figures** - `python scripts/04_make_figures.py`; 3D pose images in Mol* / PyMOL / Colab `py3Dmol` filtered by `key_chain`.
7. **Integrity check** - `python scripts/05_verify_citations.py <csvs>`, then open every identifier manually.

## Guardrails
- Never rank by docking score alone (use `rank_score`: score + ligand efficiency + chain-aware key-residue contacts, weights printed in the output).
- If the benchmark fails, report it; do not tune until it passes on the same controls without saying so.
- Label property-matched decoys as decoys, never overwrite `data/controls_benchmark.csv`, and report measured-only AUC separately from decoy-augmented AUC.
- Every clinical or literature claim needs a verified identifier; flag anything unverified instead of guessing.
- Output is a hypothesis for wet-lab testing (enzyme IC50, cell-based antiviral assay, CC50), not a treatment recommendation.
