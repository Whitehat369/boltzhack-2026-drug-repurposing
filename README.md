# BoltzHack 2026 - Drug Repurposing Track: Dengue NS2B-NS3 protease

**Question:** can an approved, oral, safety-characterised drug be repurposed against the dengue virus NS2B-NS3 serine protease - the viral enzyme that cuts the polyprotein and is required for replication, and for which no direct-acting antiviral is approved?

**Approach:** a *benchmark-first* computational pipeline. Before any drug is screened, the workflow is calibrated on measured actives and inactives pulled from ChEMBL (with PMID/DOI taken from the database record). Only then is the global approved-drug library triaged, docked and put through a clinical-safety audit whose rules were written before the scores were seen.

> Computational hypotheses for wet-lab testing. Nothing here is a treatment recommendation.

## Workflow

```mermaid
flowchart LR
  A["PDB 3U1I (complex A/B + F)<br/>receptor + native peptide"] --> D
  B["ChEMBL CHEMBL5980<br/>protease-filtered actives / inactives"] --> C["Calibration<br/>ROC-AUC of every score"]
  E["ChEMBL approved drugs<br/>max phase 4 (global)"] --> F["Clean: salts, duplicates,<br/>PAINS / Brenk, properties"]
  F --> G["Stage 1 triage<br/>similarity + cationic pharmacophore + QED"]
  C --> G
  G --> D["Stage 2: Vina docking<br/>controls first, chain-aware contacts"]
  D --> H["Top 20 -> safety audit<br/>pre-defined rules R1-R10"]
  H --> I["Tier 1 validation hits<br/>Tier 2 novel hypotheses<br/>+ documented rejections"]
```

## Reproduce it (about 3 hours, free)

1. Open `BoltzHack_2026_Colab.ipynb` in Google Colab and run it top to bottom (it clones/uploads this repo, installs dependencies, downloads `3U1I` and ChEMBL data).
2. Or locally (Linux / WSL2): `pip install -r requirements.txt`, then run the scripts in order:

| Step | Command | Output |
|---|---|---|
| 0 | `python scripts/00_prepare_target_and_controls.py --pdb 3U1I --chembl-target CHEMBL5980` | `data/receptor_3U1I.pdb` (chains A/B), `data/native_ligand_3U1I.pdb` (chain F), `data/box.txt`, `data/box_meta.json`, `data/target_pdb_info.md`, `data/controls_benchmark.csv` |
| 1 | `python scripts/01_clean_library.py` | `data/fda_clean.csv` (global ChEMBL max_phase=4; filename kept for compatibility) |
| 2 | `python scripts/02_screen_funnel.py` | `results/stage1_top120.csv`, `results/stage1_aucs.json`, `results/stage1_rejected_examples.csv` (and `results/controls_with_decoys.csv` if `--add-decoys > 0`) |
| 3 | `python scripts/03_dock.py --receptor data/receptor_3U1I.pdb --native data/native_ligand_3U1I.pdb` | `results/control_docking.csv`, `results/docking_benchmark.json`, `results/stage2_top20.csv` |
| 4 | `python scripts/04_make_figures.py` | `figures/*.png` |
| 5 | `python scripts/05_verify_citations.py data/controls_benchmark.csv results/final_top_shortlist.csv` | `results/citation_check.csv` |

Tests:
- `python tests/test_offline_logic.py` (pure-stdlib unit tests covering multi-copy PDB splitting, docking box containment, chain-aware contact analysis, fixed-schema CSV resume, PMID/DOI parsing; passes offline without RDKit).
- `python tests/smoke_test.py` (runs steps 1-2 on tiny **test-fixture** files; requires RDKit + scientific stack).

All random seeds are fixed (`42`).

## Methods in brief

- **Target:** PDB `3U1I`, dengue-3 NS2B-NS3 protease in complex with the covalent peptide-aldehyde inhibitor `Bz-Nle-Lys-Arg-Arg-H` (represented as `BEZ-NLE-LYS-ARG-OAR`). Because `3U1I` contains two asymmetric-unit copies (`A/B + F` and partial `C/D + E`, active sites `41.8 A` apart), Step 0 isolates **complex `A/B` + chain `F`** (47 heavy atoms) and builds a cubic box centered strictly on chain `F` (default padding `10 A`, clipped `24-28 A`, verifying all 5 catalytic/oxyanion residues on chain `B` — `His51`, `Asp75`, `Ser135`, `Gly151`, `Gly153` — lie inside the box).
- **Controls:** biochemical `IC50` / `Ki` / `Kd` records for ChEMBL target `CHEMBL5980` (note: ChEMBL entries literally named `NS3 protease`, `CHEMBL5705862/3/4`, have 0 biochemical records; `CHEMBL3308998` is NS5 methyltransferase!). Polyprotein targets are automatically filtered to protease/NS2B/NS3 assays (excluding helicase/methyltransferase/RdRp), flagged records (`data_validity_comment`) are dropped, cross-class conflicts are resolved by parent `structure_key` (stereo-insensitive InChIKey block), boron-containing covalent controls are flagged (and optionally excluded via `--exclude-boron`), and serotype hints (`DENV-1/2/3/4`) are recorded. Active `<= 10 uM`, inactive `>= 50 uM`, MW `<= 650`, max 3 per Murcko scaffold.
- **Library:** ChEMBL small molecules with `max_phase = 4` (global approvals, not FDA-only). Largest organic fragment, neutralised (preserving quaternary cations), de-duplicated by stereo-insensitive InChIKey block while **OR-aggregating** `withdrawn`, `black_box_warning`, route (`oral`, `parenteral`, `topical`), and `prodrug` flags so no safety flag is lost on salt collapse.
- **Stage 1:** ECFP4 Tanimoto similarity to Known Actives (`top3` mean, leave-one-out for actives), cationic-group score (aliphatic amines, quaternary ammonium, guanidines, amidines), and QED, combined via midpoint ECDF percentiles (`0.5/0.3/0.2`). **Each feature's ROC-AUC is reported** (and measured-only AUC is reported separately whenever `--add-decoys` is used). The funnel removes withdrawn drugs, PAINS alerts, and non-drug-like molecules (`Lipinski <= 1`, MW `150-700`); oral route filtering is deferred to the clinical safety audit (`R4`).
- **Stage 2:** protonation at pH 7.4 (Open Babel, two-step receptor prep with rigid-tag verification), RDKit ETKDGv3 + MMFF94 conformer, Meeko PDBQT, AutoDock Vina. Pose analysis reports **chain-aware** key-residue contacts (`4.0 A`), polar contacts (`3.5 A`), and native-ligand footprint overlap (`4.0 A`). Ranking = percentile of Vina score + ligand efficiency + key-residue contacts (weights printed in stdout). CSV appends use a fixed schema so failed ligands never corrupt resume runs.
- **Safety audit:** `docs/clinical_safety_rules.md`, fixed before screening (`R1-R10`).

## Results

<!-- FILL AFTER THE RUN: do not write numbers here that are not in results/*.csv or results/*.json -->

- Benchmark (controls): _n_ actives / _n_ measured inactives / _n_ decoys; Stage-1 ROC-AUC = _; docking ROC-AUC = _
- Funnel counts: see `figures/funnel_diagram.png`
- Final shortlist: _table goes here (rank, tier, drug, original indication / route, Vina score, key contacts, safety flags, verified PMID / NCT)_
- Smart rejections: _2-3 high-scoring drugs rejected, with the rule they violated_

## Limitations (read before citing any hit)

- The native ligand of `3U1I` is a **covalently bound tetrapeptide aldehyde** (`LINK` to `SerB135 OG`), so classical re-docking RMSD is not a clean validation. We use the actives-vs-inactives benchmark and native-footprint overlap instead.
- **Cross-serotype pairing:** `3U1I` is DENV-3 NS2B-NS3, while most `CHEMBL5980` assays are DENV-2 (with some DENV-1/3/4/unspecified rows). Every control carries a `serotype_hint` column so this is transparent.
- **Shallow, charged active site:** NS2B-NS3 recognises dibasic peptides. Rigid Vina scores are crude estimates; the benchmark AUC is reported either way, and single-conformer embedding freezes ring conformations.
- **Literature & scaffold bias:** `per_scaffold=3` caps scaffolds but still permits close congeners in leave-one-out similarity (so Stage-1 similarity AUC can look optimistic relative to novel scaffolds). `IC50`, `Ki`, and `Kd` are pooled under one cutoff. Property-matched decoys, if used, are **untested** and plotted/reported separately from measured inactives.
- **No covalent docking, MD, or free-energy calculation;** boron-containing controls (e.g., boronic acids) are flagged because rigid Vina cannot model covalent bond formation.
- **Stereoisomer collapse:** de-duplication by the first InChIKey block merges stereoisomers; any chiral shortlist hit must have its clinically approved stereoisomer verified manually before wet-lab follow-up.
- **Clinical exposure:** approved doses may not reach inhibitory plasma concentrations (`R8` explicitly flags the `Cmax` vs `IC50` gap).
- **Next wet-lab steps:** enzymatic NS2B-NS3 cleavage assay (`IC50` / `Ki`) -> cell-based dengue antiviral assay (`EC50`) -> cytotoxicity (`CC50`) and selectivity index.

## AI-assistance disclosure

This pipeline and repository were originally drafted with Claude (Anthropic) and subsequently audited, bug-fixed, and offline-logic-tested with Antigravity (Google DeepMind). Automated tests cover offline PDB/box splitting, chain-aware pose contacts, fixed-schema CSV writing, and PMID/DOI parsing (`tests/test_offline_logic.py`), plus toy-fixture tests for steps 1-2 (`tests/smoke_test.py`, requires RDKit). Full end-to-end docking runs and manual verification of literature/clinical IDs (`results/citation_check.csv`) must be completed after running the Colab notebook. `skill/SKILL.md` packages the workflow as a reusable agent skill.
