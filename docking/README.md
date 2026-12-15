# TorC docking module — E. coli O157:H7 TorC (UniProt P58359)

Structure-based docking of a 140-compound library against the C-terminal pocket **P_2** of TorC (TorC_C, residues 205–385), with and without the five heme c cofactors. Part of the Group F bioinformatics final project. **Selected for MD: compound 134, from the holo targeted run (pocket P_2).** See [`../md_simulation/`](../md_simulation/); note that the MD system was built without the heme groups.

> Full write-up: [`report/TorC_docking_report.docx`](report/TorC_docking_report.docx)

## Design

| Run | Receptor | Protocol | Box (Å) | Exhaustiveness |
|---|---|---|---|---|
| 1 | Holo (+5 HEC) | Targeted P_2 | 22×22×24 @ (−14.48, −25.69, −4.42) | 16 |
| 2 | Holo (+5 HEC) | Blind | 40×74×44 @ (2.111, 2.839, 0.77) | 32 |
| 3 | Apo (no HEC) | Targeted P_2 | see warning below | 16 |
| 4 | Apo (no HEC) | Blind | 40×74×44 @ (2.111, 2.839, 0.77) | 32 |

AutoDock Vina 1.2.7, seed 1072026, 140 ligands, rigid receptor.

## Headline results

- **Run 1:** all 140 top poses are in P_2. Compound 134 is first (−7.43 kcal/mol).
- **Run 2:** blind docking does **not** converge on P_2 (0/140); 57% go to P_0. Compound 134: −7.45, in P_5.
- **Run 3 (corrected re-dock, 23 compounds):** compound 134 −6.48 (5th of 23), ~1 kcal/mol weaker than holo.
- **Run 4:** 133/140 poses fill the empty heme cavity P_0 (negative control behaves as expected). Compound 134: −9.15 (3rd).

## Known issues (please read)

1. **Run 3 original box is offset by about 20 Å.** The apo receptor (`data/receptors/apo_receptor.pdbqt`) is in the AlphaFold coordinate frame, but the P_2 box coordinates come from the holo frame. Original Run 3 results are kept in `results/run3_apo_targeted_ORIGINAL_offset_box/` for transparency; use `results/tables/run3_corrected_redock_23_compounds.csv` instead. Corrected P_2 centre in the apo frame: approx. (−17.6, −14.3, 12.5). Only 23 compounds were re-docked.
2. **Run 4 blind box only reaches the edge of P_2** in the apo frame, so it says little about P_2 selectivity.
3. Verify3D fails for the holo model (68.97% vs 80% threshold); see `data/validation/`.
4. Vina score differences below about 1 kcal/mol are within scoring error.

## Layout

```
report/      final report (docx)
figures/     all report figures (png)
data/
  receptors/        AlphaFold (apo) and holo models, pdbqt receptors
  ligands_pdbqt/    140 prepared ligands
  configs/          Vina conf files per run
  pockets_holo/ pockets_apo/   pocket descriptors + lining residues
  validation/       MolProbity csv/report, SAVES screenshots
  compound_library/ TorC_140_compound_list.xlsx
results/
  run1_… run4_…     Vina poses and logs
  compound134/      best poses of compound 134 in every run
  tables/           scores, pose-to-pocket assignment, corrected Run 3
scripts/     parsing, pocket assignment, re-docking, figures, report
```

## Reproducing

```bash
pip install pandas numpy scipy matplotlib vina openpyxl
```

The scripts in `scripts/` were written in a sandbox with absolute paths (`/home/claude/...`). Edit the path variables at the top of each script to match your checkout before running.

The 15 MB MolProbity `probe.txt` file is excluded (see `.gitignore`).

## Citation

AutoDock Vina: Eberhardt et al., J. Chem. Inf. Model. 2021; Trott & Olson, J. Comput. Chem. 2010.
