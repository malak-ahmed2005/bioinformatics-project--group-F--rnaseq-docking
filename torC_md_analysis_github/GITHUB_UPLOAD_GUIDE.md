# How to Push the MD Analysis Folder to GitHub

This folder contains **only** the MD analysis outputs, scripts, clean tables, Colab notebooks, and final report documents (no large `.xtc` / `.tpr` / `.zip` binaries).

## Option A — Upload as a dedicated `md_analysis/` folder via Git CLI (Recommended)

```bash
git clone <GROUP-REPO-URL>
cd <repo-name>
git checkout -b add-md-analysis

# Copy the organized folder into the repository root as md_analysis/
cp -r "/path/to/torC_md_analysis_github" ./md_analysis

git status
git add md_analysis
git commit -m "Add TorC–compound 134 MD analysis, clean tables, notebooks, and report"
git push -u origin add-md-analysis
```

Then open GitHub and click **Compare & pull request**.

## Option B — Upload via GitHub Web UI

Because all large trajectory binaries (`.xtc`, `.tpr`, `.zip`) have been excluded and duplicate downloads removed, the entire `torC_md_analysis_github/` folder has ~35 lightweight files (< 5 MB each) and can also be dragged directly into **Add file → Upload files** on a new branch in the GitHub web interface.

## Suggested Pull Request Description

```markdown
## MD Analysis & Report — TorC–Compound 134 (Group F)

- Added final MD report (`report/TorC_MD_report.docx` and `report/TorC_MD_Report.md`) with 5 publication figures (`report/figures/`).
- Added cleaned 66-frame (0.0–6.5 ns) trajectory analysis tables (`tables/`) and quantitative summary (`data/summary_torC_134.json`).
- Documented the heme-free simulated topology and the `t = 200 ps` `trjcat` duplicate-frame QC fix.
- Included Colab simulation & analysis notebooks (`notebooks/`) and deduplicated raw equilibration/trajectory plots (`raw_analysis_outputs/`).
- Trajectory binaries (`all_noPBC.xtc`, `step5_production_SOLU.tpr`) are excluded via `.gitignore`.
```
