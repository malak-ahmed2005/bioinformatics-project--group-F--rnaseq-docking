# TorC–Compound 134 Molecular Dynamics Analysis (Group F)

Post-simulation MD quality control, trajectory analysis, figures, quantitative tables, Colab notebooks, and final report for ***E. coli* O157:H7 TorC (UniProt `P58359`)** bound to **compound 134** (`(Z)-2-[2-(2-fluorophenyl)vinyl]quinoline`, `ZINC000033248129`) in the C-terminal pocket **`P_2`**.

> **Important system note (heme-free state):** Topology inspection (`topol.top`, `step3_input.gro`, `all_noPBC.xtc`) confirmed that the five native heme *c* (`HEC`) groups were omitted prior to simulation. Accordingly, this MD run evaluates compound 134 in **heme-free TorC** started from the Vina Run 1 `P_2` pose, where the vacated heme cavities (`P_0`, `P_1`) are open.

## Repository Structure (MD Analysis Only)

```text
├── README.md
├── GITHUB_UPLOAD_GUIDE.md
├── .gitignore
├── report/
│   ├── TorC_MD_report.docx             # Formatted Word report (matches TorC_docking_report.docx)
│   ├── TorC_MD_Report.md               # GitHub-rendered Markdown report
│   └── figures/                        # Clean publication figures (fig1–fig5)
├── notebooks/
│   ├── Copy_of_MD_simulation_2026_2027.ipynb       # Colab MD run + trajectory prep & SASA log
│   └── Copy_of_Week_3_Day_2_(MD_analysis).ipynb    # Colab MDAnalysis + Plotly + ProLIF notebook
├── scripts/
│   ├── analyze_md.py                   # Group F MDAnalysis pipeline
│   ├── decode_xtc.py                   # Pure-Python XTC reader (no binary deps)
│   ├── run_full_md_analysis.py         # Full QC + domain-resolved RMSD/RMSF/contacts/H-bonds
│   └── requirements.txt
├── tables/
│   ├── timeseries_clean66.csv          # 66 clean frames (0.0–6.5 ns, dt = 100 ps)
│   ├── rmsf_clean.csv                  # Per-residue Cα RMSF (whole-protein & TorC_C alignments)
│   ├── contacts_all66.csv              # Residue contact occupancies (< 4.5 Å, 0.0–6.5 ns)
│   ├── contacts_post2ns.csv            # Residue contact occupancies (< 4.5 Å, 2.0–6.5 ns)
│   └── sasa_clean66.csv                # Cleaned gmx sasa trajectory (nm²)
├── data/
│   ├── area.xvg                        # Raw gmx sasa output (see QC note below)
│   └── summary_torC_134.json           # Machine-readable summary statistics
└── raw_analysis_outputs/
    ├── equilibration/                  # Minimization, NVT, NPT Plotly HTML & SVG exports
    └── trajectory_plots/               # Original web/Colab PNG & HTML outputs (deduplicated)
```

## Key Findings (6.5 ns, 66 Clean Frames)

| Metric | Value (2.0–6.5 ns unless noted) | Interpretation |
|---|---|---|
| `TorC_C` (205–385) Cα RMSD | **1.30 ± 0.11 Å** (max 1.50 Å) | Binding domain rigid & equilibrated |
| Whole-protein Cα RMSD | 6.08 ± 1.42 Å (max 8.87 Å) | Driven by heme-free `TorC_N` (6.51 ± 1.12 Å) |
| Compound 134 RMSD (fit `TorC_C`) | **2.05 ± 0.42 Å** (max 2.85 Å) | Stable binding pose inside `P_2` |
| Protein $R_g$ / SASA | 31.08 ± 0.55 Å / 240.02 ± 3.91 nm² | Compact folded protein, no unfolding |
| Frames with ≥ 10 heavy atoms in `P_2` | **100.0%** (17.6 ± 1.7 / 19 overall) | Complete retention in `P_2` |
| Ligand–`P_2` COM distance | **4.54 ± 0.79 Å** (max 6.35 Å) | Well inside the 12 Å pocket boundary |
| Min. distance to nearest heme motif (`Cys329`) | **26.50 ± 0.78 Å** (min 24.66 Å) | No migration into vacated heme cavities |
| Key docking contacts retained (< 4.5 Å) | `Thr248` (100%), `Gln262` (100%), `Asp385` (97%), `Phe263` (94%), `Trp250` (92%) | Matches Vina Run 1 & 0–0.9 ns ProLIF |

## Trajectory Quality-Control Note

The raw `gmx trjcat` output (`all_noPBC.xtc`, 67 frames) and `area.xvg` contained one orphaned duplicate `t = 200.0 ps` frame at index 18 (from `step5_production (1).part0003.xtc` picked up by the `step5*.xtc` wildcard between `1,700 ps` and `1,800 ps`). That duplicate caused the backward diagonal jump in `raw_analysis_outputs/trajectory_plots/`. All files in `tables/`, `data/summary_torC_134.json`, and `report/figures/` use the cleaned **66 chronological frames (0.0–6.5 ns)**.

## Large Binary Data

Trajectory and topology binaries (`all_noPBC.xtc`, `step5_production_SOLU.tpr`) are excluded via `.gitignore`. Host them on Google Drive or Zenodo and add the URL here:

- **Trajectory archive (`SIM_DATA.tar.gz`):** `[ADD GOOGLE DRIVE / ZENODO LINK]`
