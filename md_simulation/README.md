# TorC – compound 134 molecular dynamics (GROMACS / CHARMM36m)

MD of the docking-selected complex between *E. coli* O157:H7 TorC (UniProt P58359) and compound 134 (ZINC000033248129, (Z)-2-[2-(2-fluorophenyl)vinyl]quinoline). Companion to [`../docking/`](../docking/).

**Status:** system preparation, parameters and run protocol are in this folder. [FILL IN: total simulated time, number of segments, who ran which segment, link to trajectory data.]

## Read this first: what was actually simulated

| Item | Value (from the files in this repo) |
|---|---|
| Protein | TorC, 390 residues, coordinates of the holo model (identical Cα frame to the docking holo receptor) |
| **Heme c (HEC)** | **Not present.** `topol.top` lists only PROA, UNL, ions and water, so the five hemes were removed before system building. The simulated protein is therefore heme-free. |
| Ligand | Compound 134, 31 atoms with hydrogens, docked pose from Vina Run 1, CGenFF parameters (param penalty 28, charge penalty 0.075) |
| Force field | CHARMM36m (protein), CGenFF (ligand), TIP3P |
| Box | cubic, 13.1 nm edge, 68,539 water, 200 Na⁺ / 202 Cl⁻ (about 0.15 M) |
| Software | CHARMM-GUI Solution Builder, GROMACS 2025.4 (Google Colab, T4 GPU) |
| Temperature / pressure | 303.15 K (v-rescale), 1 bar (C-rescale), 2 fs time step, LINCS on H-bonds |
| Frames | one every 100 ps (`nstxout-compressed = 50000`); each production segment in `mdp/` is 500,000 steps = 1 ns |

Because the hemes are absent, this simulation tests the compound in a **heme-free (apo-like) TorC**, not in the holo state used for docking Run 1. The vacated heme cavities (P_0, P_1) are open in this system. See `WRITING_GUIDE.md` for how to report this.

## Layout

```
system/
  starting_structures/   protein+ligand complex (no heme), ligand mol2, Vina pose
  ligand_params/         CGenFF topology/parameters for compound 134 (UNL)
  topology/              topol.top, index.ndx, step3_input.gro, toppar/ (itp files)
mdp/                     minimisation, NVT equilibration, production
colab/                   the course Colab notebook used to run GROMACS
scripts/analyze_md.py    trajectory analysis -> tables, figures, summary json
results/                 put analysis outputs here (tables/, figures/)
report/                  MD report draft
```

Not included (too large, see `.gitignore`): trajectories (`.xtc`), checkpoints (`.cpt`), `.tpr`, CHARMM-GUI PSF/CRD files. Share them through Google Drive or Zenodo and put the link here: [FILL IN LINK].

The NPT equilibration `.mdp` (`step4.2_equilibration.mdp`) was downloaded by the notebook and is not in this repo. [FILL IN: add the file you used.]

## Analysis

```bash
pip install -r scripts/requirements.txt
# trajectory prepared as in the notebook (protein + ligand only, PBC removed)
python scripts/analyze_md.py --top step5_production_SOLU.tpr --traj all_noPBC.xtc \
       --out results --label torC_134 --dt-ps 100 --skip-ns 2
```

Outputs: `results/tables/*_timeseries.csv`, `*_rmsf.csv`, `*_contacts.csv`, `results/summary_torC_134.json`, and two figures in `results/figures/`. Frames are fitted on the Cα atoms of TorC_C (residues 205–385). Using the `.tpr` as `--top` also enables the H-bond count (it needs charges); a `.gro` works for everything else.

## Known limitations

1. No hemes (above).
2. CGenFF penalty of 28 on the aryl–vinyl torsion means the ligand parameters should be treated as approximate.
3. Single trajectory, no replicates; short compared with typical binding-stability studies.
4. MD here assesses stability of the pose, not binding free energy.
