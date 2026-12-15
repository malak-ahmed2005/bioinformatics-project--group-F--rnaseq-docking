# What to write in the MD section

Use `report/MD_report_draft.docx` as the skeleton. Everything in yellow is yours to fill in.

## 1. Decide how to describe the heme situation (do this first)

The simulated system has no heme groups. Pick one honest route:

- **Route A, re-run with hemes.** Rebuild the system in CHARMM-GUI including the five HEC groups (the CHARMM heme parameter file `toppar_all36_prot_heme.str` is already in the CHARMM-GUI `toppar` folder; c-type hemes are covalently bound to Cys, so check how the builder patches them) and repeat. This matches the "holo + P_2" plan and the docking Run 1.
- **Route B, report what you ran.** Describe it as a heme-free TorC with compound 134 started from the Run 1 pose. State that this differs from the holo docking setup, that the empty heme cavities were open, and that the closest docking comparison is the apo run (corrected Run 3, −6.48 kcal/mol for compound 134). Do not call this system "holo".

Whichever you pick, say it explicitly in Methods and Limitations. Your team and examiners will find it in `topol.top` otherwise.

## 2. Section by section

**Introduction (3–4 sentences).** Docking gives a static, rigid-receptor estimate. MD tests whether compound 134 stays in P_2, whether the protein stays stable, which residues hold the ligand, and whether the ligand migrates to the heme cavities that blind docking preferred.

**Methods.** Already drafted from the files: CHARMM-GUI, CHARMM36m/CGenFF/TIP3P, 13.1 nm box, 0.15 M NaCl, minimisation, NVT 125 ps, NPT, production 2 fs at 303.15 K, 1 bar. You must fill in: total ns, number of segments, NPT equilibration length, GPU, analysis tools.

**Results.** One short paragraph per figure from `analyze_md.py`:

| Quantity | What to report |
|---|---|
| Protein Cα RMSD (TorC_C and whole) | mean ± sd after equilibration; whether it plateaus |
| Ligand RMSD (fit on TorC_C) | mean ± sd, max; any jump = pose change |
| Ligand in P_2 | fraction of frames with at least 10 ligand atoms in contact with P_2; max distance of ligand from P_2 centre |
| Contact occupancy | top residues and % of frames (compare with docking: Gln262, Trp250, Asp385, Thr248, Phe263) |
| RMSF | whether P_2 residues are rigid or flexible; N-terminal flexibility |
| Rg, SASA | compactness; no unfolding |
| H-bonds | mean count, if any |

**Discussion, pick the scenario that matches your data:**

- *Stable:* "Compound 134 remained in P_2 for X ns (ligand RMSD Y ± Z Å), retaining contacts with … This supports the docking pose, within the limits of a single X ns trajectory."
- *Drifts to another cavity (e.g. P_0):* "Compound 134 left P_2 after X ns and entered the open heme cavity P_0, consistent with the blind-docking preference. This suggests P_2 binding is not stable without a more specific interaction." In a heme-free system this is the expected artefact, so say so.
- *Leaves the protein:* report the time of dissociation and conclude the pose is not supported.

**Limitations.** No heme (or state the re-run), one replicate, X ns only, CGenFF penalty 28, Vina starting pose, no free-energy estimate.

**Conclusion.** One sentence on whether MD supports advancing 134, and one on the next step (heme-containing system, replicates, MM/PBSA).

## 3. Do not write

- That the system contained heme, unless you re-run with it.
- Binding affinities from RMSD or contacts.
- A simulation length you cannot back with trajectory files.
