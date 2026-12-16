# Molecular Dynamics Simulation and Analysis of the TorC–Compound 134 Complex

**MD module report · Group F · *E. coli* O157:H7 TorC (UniProt P58359)**

---

## Abstract

In the companion docking study of *E. coli* O157:H7 TorC (UniProt P58359), **compound 134** (`(Z)-2-[2-(2-fluorophenyl)vinyl]quinoline`, `ZINC000033248129`, $\mathrm{C_{17}H_{12}FN}$) ranked first in both targeted runs against the conserved C-terminal surface pocket `P_2` (−7.43 kcal/mol holo; −6.48 kcal/mol apo), whereas blind docking favoured the vacated heme cavity `P_0`. Because static docking cannot resolve protein flexibility or kinetic pose retention, we performed explicit-solvent all-atom molecular dynamics (MD) in GROMACS 2025.4 (CHARMM36m/CGenFF/TIP3P, 0.15 M NaCl) starting from the Run 1 docked pose in `P_2`. Topology inspection confirmed that the five heme *c* cofactors (`HEC`) were removed prior to system construction, yielding a **heme-free** TorC complex with open `P_0`/`P_1` cavities. Over **6.5 ns** of production MD (66 clean frames after removing one duplicate 200 ps concatenation frame), the binding domain `TorC_C` (residues 205–385) remained rigid (Cα RMSD **1.30 ± 0.11 Å** over 2.0–6.5 ns), whereas heme-depleted `TorC_N` (residues 1–204) underwent larger motion (**6.51 ± 1.12 Å**). Crucially, compound 134 remained stably bound inside `P_2` across **100% of frames** (heavy-atom RMSD **2.05 ± 0.42 Å** fit on `TorC_C`; ligand–`P_2` COM distance **4.54 ± 0.79 Å**, max **6.35 Å**; **17.6 ± 1.7 of 19** heavy atoms contacting `P_2`), never drifting toward the open heme motifs ($\ge 24.7\text{ Å}$) and retaining all five key docking contacts (`Thr248`, `Gln262`, `Asp385`, `Phe263`, `Trp250`) at **92–100% occupancy**.

---

## 1. Rationale, hypothesis, and workflow

AutoDock Vina evaluates ligands against a rigid receptor and therefore cannot test whether a top-scoring surface pose survives thermal fluctuations, explicit solvent competition, or protein conformational rearrangement. In the docking module, compound 134 was advanced to MD after ranking first in Run 1 (holo targeted `P_2`, −7.43 kcal/mol) and fifth overall (first among re-docked `P_2` ligands) in the heme-free targeted control (Run 3 corrected, −6.48 kcal/mol). However, blind docking placed 57% (Run 2) to 95% (Run 4) of top poses into the heme-associated cavity `P_0` rather than `P_2`, and Vina score differences below ~1 kcal/mol (e.g., compound 134 vs. compound 22) lie within scoring uncertainty.

MD directly tests the two unresolved questions from docking:
1. **Pose retention:** Does compound 134 remain stably anchored in `P_2` under explicit solvation and receptor flexibility?
2. **Cavity competition:** In a heme-free system where `P_0` and `P_1` are open, does compound 134 migrate out of `P_2` toward the vacated heme cavities that blind docking preferred?

To resolve these questions, the project followed a two-stage pipeline (**Figure 1**): a five-step **MD simulation protocol** and a five-step **post-simulation trajectory QC and analysis pipeline**.

![End-to-end MD simulation protocol and post-simulation analysis pipeline](figures/fig1_md_workflow.png)
*Figure 1. End-to-end MD simulation protocol (A) and post-simulation trajectory quality-control and analysis pipeline (B).*

---

## 2. System preparation and MD simulation steps

The starting complex combined the 390-residue TorC coordinate model (6,073 atoms) with compound 134 (residue `UNL`, 31 atoms: 19 heavy atoms, 12 hydrogens) in its Vina Run 1 docked pose inside pocket `P_2`. Inspection of `topol.top` (`PROA 1`, `UNL 1`, `SOD 200`, `CLA 202`, `TIP3 68539`) and `step3_input.gro` (212,123 total atoms; 6,104 solute atoms) confirms that the five heme *c* (`HEC`) groups were omitted prior to system building. In accordance with transparent reporting (*heme-free configuration*), the simulated protein represents heme-free TorC initiated from the holo-derived `P_2` pose with open `P_0`/`P_1` cavities; corrected Run 3 (−6.48 kcal/mol) is therefore the closest docking comparison while Run 1 provides the starting coordinates.

### MD simulation steps

1. **Ligand parameterisation (`CGenFF 4.0`):** Compound 134 (`UNL.mol2`) was parameterised using CGenFF v4.0 (`charge penalty = 0.075`; maximum dihedral parameter penalty **28** on the conjugated aryl–vinyl torsion `CG2R61–CG2DC1–CG2DC1–CG2R61`, indicating fair-to-moderate analogy that should be treated as approximate).
2. **Solvation and ionisation (`CHARMM-GUI Solution Builder v3.7`):** The complex was solvated in a $13.1 \times 13.1 \times 13.1\text{ nm}^3$ cubic TIP3P water box (68,539 waters) and neutralised at ~0.15 M NaCl (200 $\mathrm{Na^+}$, 202 $\mathrm{Cl^-}$; 212,123 total atoms) using the CHARMM36m force field.
3. **Energy minimisation (`step4.0_minimization`):** Steepest-descent minimisation with harmonic position restraints (400 $\mathrm{kJ\,mol^{-1}\,nm^{-2}}$ on backbone; 40 $\mathrm{kJ\,mol^{-1}\,nm^{-2}}$ on side chains and ligand heavy atoms) converged in **4,511 steps** to $F_{\max} = 96.31\text{ kJ\,mol^{-1}\,nm^{-1}}$ ($< 1{,}000$ threshold), reducing potential energy from $-3.325 \times 10^6$ to $-3.607 \times 10^6\text{ kJ/mol}$ (mean $-3.547 \times 10^6\text{ kJ/mol}$; **Figure 2A**).
4. **NVT equilibration (`step4.1_equilibration`):** Initial velocities were generated from a Maxwell distribution and equilibrated for **500 ps** (500,001 steps, $\Delta t = 1\text{ fs}$ in the Colab-executed `.mdp` downloaded in Cell 14; the repository CHARMM-GUI template specifies 125 ps at 303.15 K). Temperature rapidly stabilised at **309.18 ± 7.58 K** (target 310 K; Plotly trace mean 309.30 ± 6.09 K; **Figure 2B**).
5. **NPT equilibration (`step4.2_equilibration`):** Executed for **500 ps** (500,001 steps) at 310 K and 1 bar using the Berendsen barostat (as recorded in GROMACS stdout). Pressure relaxed from −902.8 bar to **−2.26 ± 62.86 bar**, and density equilibrated to **1,013.64 ± 2.77 kg/m³** (`Err.Est. 0.29`), compressing the cubic box edge to **12.8331 nm** (**Figure 2C**).
6. **Production MD (`step5_production`):** Unrestrained NPT production ran in GROMACS 2025.4 (`conda-forge`, `nompi_cuda_h39c90b0_0`, NVIDIA CUDA 12.9 on Google Colab GPU, ~13.45 ns/day) with a 2 fs time step, LINCS constraints on H-bonds, PME electrostatics, 1.2 nm cut-offs (Verlet force-switch 1.0–1.2 nm), 310 K / 1 bar coupling, and compressed coordinates saved every 100 ps (`nstxout-compressed = 50000`) across consecutive checkpoint-restarted segments (`step5_production.xtc`: 0–1.7 ns; `part0002`: 1.8–4.1 ns; `part0003`: 4.2–6.5 ns) totalling **6.5 ns** (3,250,000 steps; single replicate).

![Pre-production energy minimisation, NVT temperature, and NPT pressure QC](figures/fig2_equilibration_qc.png)
*Figure 2. Pre-production quality control from GROMACS energy logs: (A) steepest-descent potential energy, (B) 500 ps NVT temperature, and (C) 500 ps NPT pressure and converged density.*

**Table 1.** *Summary of system composition and GROMACS simulation stages (reconciling CHARMM-GUI templates with Colab execution logs).*

| Stage / Property | Protocol / Parameters | Observed Outcome |
|---|---|---|
| System composition | TorC (390 aa, no HEC) + cpd 134 (31 atoms), 68,539 TIP3P, 200 Na⁺ / 202 Cl⁻ | 212,123 total atoms; 6,104 solute atoms; 13.1 nm box |
| Force fields | CHARMM36m (protein), CGenFF 4.0 (UNL), TIP3P (water) | Charge penalty 0.075; max dihedral penalty 28 |
| Minimisation | Steepest descent, Verlet 1.2 nm, PME, POSRES (400/40 kJ/mol/nm²) | 4,511 steps; $F_{\max} = 96.31\text{ kJ/mol/nm}$; $E = -3.607 \times 10^6\text{ kJ/mol}$ |
| NVT equilibration | 500 ps executed at 310 K (CHARMM-GUI template: 125 ps at 303.15 K) | Mean $T = 309.18 \pm 7.58\text{ K}$ (Plotly: $309.30 \pm 6.09\text{ K}$) |
| NPT equilibration | 500 ps executed at 310 K, 1 bar (Berendsen barostat) | Pressure $= -2.26 \pm 62.86\text{ bar}$; density $= 1{,}013.64 \pm 2.77\text{ kg/m}^3$ |
| Production MD | NPT, $\Delta t = 2\text{ fs}$, LINCS (H-bonds), 100 ps/frame, Colab GPU | 6.5 ns (3,250,000 steps); equilibrated box 12.8331 nm |

---

## 3. Trajectory quality control and analysis steps

Following production MD, solute atoms (`PROA` + `UNL`, 6,104 atoms) were indexed (`gmx make_ndx`), concatenated (`gmx trjcat`), paired with a solute-only topology (`gmx convert-tpr` → `step5_production_SOLU.tpr`), and corrected for periodic boundary conditions (`gmx trjconv -pbc mol -center -ur compact` → `all_noPBC.xtc`).

> [!IMPORTANT]
> **Trajectory Quality-Control Audit:** Inspection of the `gmx trjcat` log and all 67 frame headers in `all_noPBC.xtc` (and `area.xvg`) identified the exact source of the concatenation anomaly: while `step5_production.xtc` (0–1.7 ns), `part0002` (1.8–4.1 ns), and `part0003` (4.2–6.5 ns) formed a continuous 6.5 ns trajectory (with empty `part0004` skipped), an orphaned 0.75 MB fragment (`step5_production (1).part0003.xtc`, `step = 100000`, `t = 200.0 ps`, `SASA = 246.199 nm²`) was picked up by the `step5*.xtc` wildcard and inserted at frame index 18 between `1,700 ps` and `1,800 ps`. That duplicate timestamp caused the backward diagonal jump between 1.7 ns and 0.2 ns in the preliminary web-generated plots. Removing frame index 18 yielded **66 clean chronological frames (0.0–6.5 ns, $\Delta t = 100\text{ ps}$)**, with **0–2.0 ns** treated as equilibration and **2.0–6.5 ns (46 frames)** as the production analysis window.

### MD analysis steps

1. **Domain-resolved rigid-body alignment:** Every frame was superimposed onto $t = 0$ via Kabsch alignment on `TorC_C` Cα atoms (residues 205–385) so ligand RMSD reports motion relative to the binding domain rather than N-terminal hinge drift; whole-protein Cα and `TorC_N` (1–204) alignments were computed in parallel.
2. **Protein and ligand RMSD:** Cα RMSD (`TorC_C`, `TorC_N`, whole protein) and compound 134 heavy-atom RMSD (19 atoms, both `TorC_C`-fit and whole-protein-fit) were tracked across all 66 clean frames.
3. **Per-residue flexibility (RMSF):** Cα RMSF was computed under whole-protein alignment (verified to match the reference HTML profile to $r = 0.99999999999998$, max difference $1.1 \times 10^{-6}\text{ Å}$) and post-2 ns `TorC_C` alignment.
4. **Global compactness ($R_g$ and SASA):** Mass-weighted protein radius of gyration (`PROA.itp` atomic masses) and `gmx sasa` total area (`area.xvg`, cleaned to 66 frames) were evaluated to verify fold stability.
5. **Pocket retention and heme-cavity distance tracking:** We measured the number of ligand heavy atoms within 4.5 Å of the 20 `P_2` lining residues (retention threshold $\ge 10$ atoms), ligand–`P_2` COM distance (exit cutoff $> 12\text{ Å}$), ligand–protein COM and minimum atom distances, and minimum distances to all five `CXXCH` heme motifs (`Cys48`, `Cys77`, `Cys138`, `Cys170`, `Cys329`).
6. **Pairwise 2D RMSD matrices:** All-against-all $66 \times 66$ pairwise RMSD matrices were computed for `TorC_C` Cα, whole-protein Cα, and `TorC_C`-aligned compound 134 heavy atoms to identify conformational clusters.
7. **Contact occupancy and H-bond geometry:** Residue contact occupancies ($< 4.5\text{ Å}$ heavy-atom cutoff) and geometric hydrogen bonds ($\text{D–A} \le 3.3\text{ Å}$ and $\le 3.5\text{ Å}$, $\angle\text{D–H–A} \ge 120^\circ$) were quantified over 0–6.5 ns and 2.0–6.5 ns and compared against the 0–0.9 ns ProLIF fingerprint and Run 1 docking contacts.

---

## 4. Results

### 4.1 Protein stability, domain decoupling, and global compactness

Whole-protein Cα RMSD rose during the first nanosecond and fluctuated between 4.2 and 8.9 Å (**6.08 ± 1.42 Å** over 2.0–6.5 ns; **Figure 3A**). Domain-resolved analysis demonstrates that this global drift originates entirely in the heme-free N-terminal domain `TorC_N` (residues 1–204; self-aligned Cα RMSD **6.51 ± 1.12 Å** over 2.0–6.5 ns, max 8.91 Å), which lacks its four native structural heme *c* cofactors. By contrast, the C-terminal binding domain `TorC_C` (residues 205–385) equilibrated within 1 ns and plateaued cleanly at **1.30 ± 0.11 Å** (max 1.50 Å) across 2.0–6.5 ns.

Correspondingly, Cα RMSF (**Figure 3F**) is dominated by the disordered N-terminal tail (residues 1–15: mean **9.12 Å**, peaking at **13.52 Å** at Met1) and `TorC_N` (**3.80 ± 1.89 Å**), whereas `TorC_C` (**2.23 ± 0.65 Å** whole-fit; **0.64 ± 0.27 Å** local `TorC_C` fit post-2 ns) and the 20 `P_2` lining residues (**1.96 ± 0.48 Å** whole-fit; **0.60 ± 0.38 Å** local fit) form the most rigid region of the protein. Global compactness metrics confirm no unfolding: protein $R_g$ averaged **31.25 ± 0.66 Å** overall (**31.08 ± 0.55 Å** over 2.0–6.5 ns; **Figure 3C**) and SASA averaged **241.65 ± 4.64 nm²** overall (**240.02 ± 3.91 nm²** over 2.0–6.5 ns; **Figure 3D**).

![Clean 6.5 ns MD trajectory overview](figures/fig3_md_overview.png)
*Figure 3. Clean 6.5 ns MD trajectory overview ($n = 66$ frames; shaded 0–2 ns equilibration window): (A) `TorC_C` vs. whole-protein Cα RMSD, (B) compound 134 heavy-atom RMSD, (C) mass-weighted $R_g$, (D) `gmx sasa` total SASA, (E) ligand–`P_2` COM and minimum ligand–protein distances, and (F) Cα RMSF with `P_2` residues highlighted in orange.*

### 4.2 Ligand retention and conformational stability in pocket `P_2`

When aligned on `TorC_C`, compound 134 showed a heavy-atom RMSD of **1.99 ± 0.49 Å** over 0–6.5 ns and **2.05 ± 0.42 Å** (max **2.85 Å**) over 2.0–6.5 ns (**Figure 3B**), confirming that the larger 3.90 ± 1.42 Å RMSD under whole-protein alignment reflects `TorC_N` motion rather than ligand displacement. Compound 134 remained seated in `P_2` across **100.0% of frames** (66/66 frames with $\ge 10$ heavy atoms contacting `P_2`; mean **17.6 ± 1.7** of 19 heavy atoms, min 13; **Figure 4A**). The ligand–`P_2` COM distance remained **4.54 ± 0.79 Å** overall (**4.89 ± 0.63 Å** post-2 ns, max **6.35 Å**, well below the 12 Å exit cutoff), while the minimum ligand–protein distance stayed at **3.04 ± 0.14 Å** (**Figure 3E**) and the ligand–protein COM distance averaged **30.20 ± 1.01 Å** (reflecting `P_2`'s peripheral surface position on `TorC_C`).

Crucially, even with open heme cavities, compound 134 never migrated toward any vacated heme site: its minimum distance to the nearest `CXXCH` motif (`Cys329–His333`) remained **26.50 ± 0.78 Å** (min **24.66 Å**), and distances to the four N-terminal heme motifs remained **33.7–58.6 Å** (**Figure 4A**). Pairwise 2D RMSD matrices corroborate a uniform `TorC_C` backbone (2.0–6.5 ns off-diagonal mean **0.98 Å**; **Figure 4B**) and a tightly clustered ligand ensemble (2.0–6.5 ns off-diagonal mean **1.75 Å**, with minor relaxation near ~3.0 ns followed by stabilisation over 3.5–6.5 ns; **Figure 4C**).

![Pocket retention versus heme-motif distances and 2D pairwise RMSD matrices](figures/fig4_pocket_stability_2d.png)
*Figure 4. (A) Ligand heavy-atom count in `P_2` and distances from compound 134 to `P_2` COM versus vacated `CXXCH` heme motifs. (B) Pairwise 2D Cα RMSD of `TorC_C`. (C) Pairwise 2D heavy-atom RMSD of compound 134 fit on `TorC_C`.*

### 4.3 Residue contacts, hydrogen bonding, and comparison with docking

Contact occupancy analysis ($< 4.5\text{ Å}$ heavy-atom cutoff; **Figure 5A**) demonstrates strong retention of the Vina Run 1 binding network. All five key docking residues remained in contact in **> 92% of all frames** (and **> 95% post-2 ns**): `Thr248` (**100.0%**), `Gln262` (**100.0%**), `Asp385` (**97.0%** overall / 95.7% post-2 ns), `Phe263` (**93.9%** / 95.7%), and `Trp250` (**92.4%** / 95.7%). These are reinforced by the C-terminal pocket wall `Ala382–His383–Gly384` (**98.5%** overall / 97.8–100.0% post-2 ns), `Gly249` (63.6%), `Glu232` (51.5%), `Lys298` (45.5% / 50.0% post-2 ns), `Val270` (36.4%), `Thr261` (33.3%), and non-`P_2` neighbor `Lys381` (28.8%). This agrees directly with the 0–0.9 ns ProLIF v2.2.3 fingerprint (occupancy $\ge 0.70$ over frames 0–9: `Asp385` Hydrophobic 1.0, `Glu232` Hydrophobic 0.9, `Phe263` Hydrophobic 0.9, `Gln262` VdWContact 0.9, `Thr248` VdWContact 0.8), confirming hydrophobic and aromatic/vdW packing as the primary binding driver.

Because compound 134 has no H-bond donor and only two acceptors (quinoline `N` and aryl `F`), classical N/O-only H-bonds are infrequent (0–1 per frame in the web H-bond plot), appearing transiently at 2.0 ns (`Lys298:NZ→N`, 2.92 Å, 166°; `Gly384:N→N`, 3.15 Å, 149°) and 3.1 ns (`Trp250:NE1→N`, 3.04 Å, 169°), alongside intermittent `Gln262:NE2···F` polar contacts ($\le 3.3\text{ Å}$ in 12/66 frames, shortest **2.71 Å** at 5.5 ns; mean H-bonds **0.21 ± 0.45** overall, **0.28 ± 0.50** post-2 ns; **Figure 5B**).

![Residue contact occupancy and polar interaction timeline](figures/fig5_contacts_hbonds.png)
*Figure 5. (A) Top 14 contacting residues ($< 4.5\text{ Å}$; bars show 0–6.5 ns occupancy, ticks show 2.0–6.5 ns, asterisks mark docking Run 1 key contacts). (B) Donor–acceptor distances and verified geometric H-bond events ($\le 3.3\text{ Å}$, $\ge 120^\circ$).*

**Table 2.** *Summary of quantitative MD trajectory metrics (clean 66 frames) across full 0–6.5 ns and equilibrated 2.0–6.5 ns windows.*

| Observable | 0.0–6.5 ns ($n = 66$) | 2.0–6.5 ns ($n = 46$) | Interpretation |
|---|---|---|---|
| `TorC_C` Cα RMSD (fit `TorC_C`) | 1.23 ± 0.22 Å | **1.30 ± 0.11 Å** (max 1.50) | Binding domain rigid & equilibrated |
| Whole-protein Cα RMSD | 5.67 ± 1.67 Å | 6.08 ± 1.42 Å (max 8.87) | Driven by heme-free `TorC_N` drift |
| `TorC_N` Cα RMSD (fit `TorC_N`) | 6.03 ± 1.61 Å | 6.51 ± 1.12 Å (max 8.91) | Flexible without 4 N-term hemes |
| Cpd 134 RMSD (fit `TorC_C`) | 1.99 ± 0.49 Å | **2.05 ± 0.42 Å** (max 2.85) | Stable pose in `P_2` (~2 Å relaxation) |
| Protein $R_g$ / SASA | 31.25 ± 0.66 Å / 241.7 nm² | 31.08 ± 0.55 Å / 240.0 nm² | Compact fold; no unfolding |
| `P_2` RMSF (whole / local fit) | 1.96 ± 0.48 Å / — | — / 0.60 ± 0.38 Å | Most rigid pocket region in TorC |
| Frames with $\ge 10$ atoms in `P_2` | **100.0%** (17.6 ± 1.7 / 19) | **100.0%** (17.4 ± 1.7 / 19) | Zero dissociation events |
| Ligand–`P_2` COM distance | **4.54 ± 0.79 Å** (max 6.35) | **4.89 ± 0.63 Å** (max 6.35) | Well within 12 Å pocket boundary |
| Min dist. to `Cys329` (Heme 5) | 26.50 ± 0.78 Å (min 24.7) | 26.82 ± 0.55 Å (min 25.5) | No drift to vacated heme cavities |
| H-bonds ($\le 3.3\text{ Å}$, $\ge 120^\circ$) | 0.21 ± 0.45 / frame | 0.28 ± 0.50 / frame | Hydrophobic/vdW-dominated binding |

---

## 5. Discussion, limitations, and conclusion

**Completing the docking hypothesis:** Compound 134 remained stably bound inside `P_2` for the entire 6.5 ns trajectory (`TorC_C`-aligned ligand RMSD 2.05 ± 0.42 Å, 100% pocket occupancy, 92–100% contact retention with `Thr248`, `Gln262`, `Asp385`, `Phe263`, and `Trp250`), confirming kinetic stability of the Vina Run 1 / Run 3 binding mode. Equally important, despite the open heme cavities (`P_0`, `P_1`) in this heme-free build, compound 134 showed zero drift toward any `CXXCH` motif ($\ge 24.7\text{ Å}$). At the same time, the contrast between rigid `TorC_C` (1.30 Å) and mobile `TorC_N` (6.51 Å) explains the high whole-protein RMSD and confirms that `P_2` is structurally autonomous of the N-terminal heme domain.

**Limitations:** Five caveats govern these results:
1. **Heme-free system:** The five `HEC` cofactors were omitted from `topol.top`, so this run models heme-free TorC rather than the native holo state.
2. **Short single trajectory:** Only one 6.5 ns trajectory was completed (below the 20 ns group target and standard $\ge 50\text{–}100\text{ ns}$ binding-stability runs, without replicates).
3. **Ligand parameter penalty:** CGenFF penalty 28 on the aryl–vinyl torsion renders ligand rotational barriers approximate.
4. **Equilibration protocol mismatch:** Colab execution ran 500 ps NVT + 500 ps Berendsen NPT at 310 K rather than the 303.15 K CHARMM-GUI templates in `mdp/`.
5. **No free-energy estimate:** RMSD and contact occupancy measure kinetic retention rather than thermodynamic binding affinity ($\Delta G_{\text{bind}}$).

**Conclusion:** Within the scope of a 6.5 ns heme-free simulation, MD supports advancing compound 134 as a persistent `P_2` binder anchored by hydrophobic and aromatic contacts without migrating into empty heme cavities. Future work should rebuild the holo ($5 \times \mathrm{HEC}$) complex in CHARMM-GUI (`toppar_all36_prot_heme.str` with covalent Cys–heme patches), run triplicate $\ge 50\text{–}100\text{ ns}$ trajectories, and calculate MM/PBSA or MM/GBSA binding free energies.
