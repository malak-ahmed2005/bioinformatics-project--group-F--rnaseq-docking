import os, json, math
import numpy as np
import pandas as pd
from decode_xtc import read_xtc

base = r"C:\Users\EL-REDA\.gemini\antigravity\brain\6f4c30ca-5189-4bcc-87b3-c4bf48d8e400\scratch\md_data"
gro_path = os.path.join(base, r"Group-F-contribution\md_simulation\system\topology\step3_input.gro")
proa_itp = os.path.join(base, r"Group-F-contribution\md_simulation\system\topology\toppar\PROA.itp")
unl_itp = os.path.join(base, r"Group-F-contribution\md_simulation\system\topology\toppar\UNL.itp")
xtc_path = os.path.join(base, "all_noPBC (1).xtc")

def parse_itp_atoms(path):
    masses, charges, types = [], [], []
    in_atoms = False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("["):
                in_atoms = (s == "[ atoms ]")
                continue
            if in_atoms and s and not s.startswith(";"):
                parts = s.split(";")[0].split()
                if len(parts) >= 8:
                    types.append(parts[1])
                    charges.append(float(parts[6]))
                    masses.append(float(parts[7]))
    return np.array(masses), np.array(charges), types

m_pro, q_pro, t_pro = parse_itp_atoms(proa_itp)
m_unl, q_unl, t_unl = parse_itp_atoms(unl_itp)

# Parse GRO
atoms = []
with open(gro_path) as f:
    lines = f.readlines()
n_gro = int(lines[1].strip())
for l in lines[2:2+n_gro]:
    resid = int(l[0:5])
    resname = l[5:10].strip()
    aname = l[10:15].strip()
    if resname in ("SOD", "CLA", "TIP3"):
        break
    atoms.append(dict(idx=len(atoms), resid=resid, resname=resname, aname=aname))

df = pd.DataFrame(atoms)
assert len(m_pro) == (df.resname != "UNL").sum()
assert len(m_unl) == (df.resname == "UNL").sum()
df["mass"] = np.concatenate([m_pro, m_unl])
df["charge"] = np.concatenate([q_pro, q_unl])
df["is_lig"] = df.resname == "UNL"
df["is_H"] = df.aname.str.startswith("H")

P2 = [205,231,232,233,234,246,247,248,249,250,261,262,263,264,270,298,382,383,384,385]
HEME_MOTIFS = {
    "Heme1_C48": [48,49,50,51,52],
    "Heme2_C77": [77,78,79,80,81],
    "Heme3_C138": [138,139,140,141,142],
    "Heme4_C170": [170,171,172,173,174],
    "Heme5_C329": [329,330,331,332,333],
}

prot_idx = df[~df.is_lig].index.values
prot_mass = df.loc[prot_idx, "mass"].values
prot_heavy_idx = df[(~df.is_lig) & (~df.is_H)].index.values
prot_heavy_resids = df.loc[prot_heavy_idx, "resid"].values
lig_idx = df[df.is_lig].index.values
lig_mass = df.loc[lig_idx, "mass"].values
lig_heavy_idx = df[df.is_lig & (~df.is_H)].index.values
ca_idx = df[(~df.is_lig) & (df.aname == "CA")].index.values
ca_resids = df.loc[ca_idx, "resid"].values
torc_c_ca_idx = df[(~df.is_lig) & (df.aname == "CA") & (df.resid >= 205) & (df.resid <= 385)].index.values
p2_heavy_idx = df[(~df.is_lig) & (~df.is_H) & (df.resid.isin(P2))].index.values
motif_idx = {k: df[(~df.is_lig) & (~df.is_H) & (df.resid.isin(v))].index.values for k, v in HEME_MOTIFS.items()}

# H-bond donors/acceptors (simple geometric check matching MDAnalysis defaults: heavy N/O/F/S)
prot_no_idx = df[(~df.is_lig) & (df.aname.str[0].isin(["N", "O"]))].index.values
# Parse bonds in PROA.itp to map H attached to N/O
prot_hb_pairs = [] # (donor_idx, H_idx)
in_bonds = False
prot_anames = df.loc[prot_idx, "aname"].values
with open(proa_itp) as f:
    for line in f:
        s = line.strip()
        if s.startswith("["):
            in_bonds = (s == "[ bonds ]")
            continue
        if in_bonds and s and not s.startswith(";"):
            parts = s.split(";")[0].split()
            if len(parts) >= 2:
                a1, a2 = int(parts[0]) - 1, int(parts[1]) - 1
                n1, n2 = prot_anames[a1], prot_anames[a2]
                if n1[0] in ("N", "O") and n2.startswith("H"):
                    prot_hb_pairs.append((a1, a2))
                elif n2[0] in ("N", "O") and n1.startswith("H"):
                    prot_hb_pairs.append((a2, a1))

# UNL has no H attached to N/O/F (only C-H), so UNL is acceptor-only (atom N idx=12 in UNL -> global idx, atom F idx=30 in UNL)
lig_acc_idx = df[df.is_lig & (df.aname.isin(["N", "F"]))].index.values
lig_N_idx = df[df.is_lig & (df.aname == "N")].index.values[0]

def kabsch_align(mob, ref, all_xyz):
    mc = mob.mean(0)
    rc = ref.mean(0)
    H = (mob - mc).T @ (ref - rc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return (all_xyz - mc) @ R.T + rc

def rg_mass(xyz, m):
    com = np.average(xyz, axis=0, weights=m)
    return np.sqrt(np.average(((xyz - com)**2).sum(1), weights=m))

frs = read_xtc(xtc_path)
ref_xyz = frs[0][3] * 10.0 # nm -> A

rows = []
ca_pos_torc_c = []
ca_pos_whole = []
occ_all = {}
occ_post2 = {}

for fidx, (step, time_ps, box, coords_nm) in enumerate(frs):
    xyz = coords_nm * 10.0 # A
    # 1) Whole-protein CA alignment (matches web RMSD / RMSF)
    xyz_w = kabsch_align(xyz[ca_idx], ref_xyz[ca_idx], xyz)
    rmsd_prot_w = np.sqrt(((xyz_w[ca_idx] - ref_xyz[ca_idx])**2).sum(1).mean())
    rmsd_lig_w = np.sqrt(((xyz_w[lig_heavy_idx] - ref_xyz[lig_heavy_idx])**2).sum(1).mean())
    ca_pos_whole.append(xyz_w[ca_idx].copy())

    # 2) TorC_C CA alignment (matches analyze_md.py)
    xyz_c = kabsch_align(xyz[torc_c_ca_idx], ref_xyz[torc_c_ca_idx], xyz)
    rmsd_torc_c = np.sqrt(((xyz_c[torc_c_ca_idx] - ref_xyz[torc_c_ca_idx])**2).sum(1).mean())
    rmsd_prot_c = np.sqrt(((xyz_c[ca_idx] - ref_xyz[ca_idx])**2).sum(1).mean())
    rmsd_lig_c = np.sqrt(((xyz_c[lig_heavy_idx] - ref_xyz[lig_heavy_idx])**2).sum(1).mean())
    ca_pos_torc_c.append(xyz_c[ca_idx].copy())

    # Rg and COM distances (invariant to rigid rotation)
    rg_m = rg_mass(xyz[prot_idx], prot_mass)
    prot_com = np.average(xyz[prot_idx], axis=0, weights=prot_mass)
    lig_com = np.average(xyz[lig_idx], axis=0, weights=lig_mass)
    lig_heavy_com = xyz[lig_heavy_idx].mean(0)
    p2_heavy_com = xyz[p2_heavy_idx].mean(0)
    com_prot_lig = np.linalg.norm(lig_com - prot_com)
    com_p2_lig = np.linalg.norm(lig_heavy_com - p2_heavy_com)

    # Contacts (< 4.5 A)
    dm = np.linalg.norm(xyz[lig_heavy_idx][:, None, :] - xyz[prot_heavy_idx][None, :, :], axis=-1)
    min_d_prot = dm.min()
    contact_prot_mask = dm.min(0) < 4.5
    dp2 = np.linalg.norm(xyz[lig_heavy_idx][:, None, :] - xyz[p2_heavy_idx][None, :, :], axis=-1)
    n_lig_in_p2 = int((dp2 < 4.5).any(1).sum())

    # Motif distances
    d_motifs = {k: np.linalg.norm(xyz[lig_heavy_idx][:, None, :] - xyz[idx_m][None, :, :], axis=-1).min() for k, idx_m in motif_idx.items()}

    # H-bonds (D-A <= 3.3 A or 3.5 A, D-H-A >= 120 deg)
    hb_33 = []
    hb_35 = []
    for d_i, h_i in prot_hb_pairs:
        for a_i in lig_acc_idx:
            da = np.linalg.norm(xyz[d_i] - xyz[a_i])
            if da <= 3.5:
                v1 = xyz[d_i] - xyz[h_i]
                v2 = xyz[a_i] - xyz[h_i]
                ang = math.degrees(math.acos(np.clip(np.dot(v1, v2)/(np.linalg.norm(v1)*np.linalg.norm(v2)), -1, 1)))
                if ang >= 120.0:
                    reslabel = f"{df.loc[d_i,'resname'].title()}{df.loc[d_i,'resid']}:{df.loc[d_i,'aname']}->{df.loc[a_i,'aname']}"
                    hb_35.append((reslabel, da, ang))
                    if da <= 3.3:
                        hb_33.append((reslabel, da, ang))

    # Residue contacts (skip duplicate frame 18 in clean stats later, track per-frame)
    rids = np.unique(prot_heavy_resids[contact_prot_mask])
    row = dict(
        frame=fidx, step=step, time_ps=time_ps, time_ns=time_ps/1000.0,
        rmsd_prot_CA_fitWhole=rmsd_prot_w, rmsd_lig_heavy_fitWhole=rmsd_lig_w,
        rmsd_TorC_C_CA_fitC=rmsd_torc_c, rmsd_prot_CA_fitC=rmsd_prot_c, rmsd_lig_heavy_fitC=rmsd_lig_c,
        rg_protein_mass=rg_m, lig_prot_COM_dist=com_prot_lig, lig_P2_COM_dist=com_p2_lig,
        min_dist_lig_prot=min_d_prot, n_lig_atoms_in_P2=n_lig_in_p2,
        hbonds_33=len(hb_33), hbonds_35=len(hb_35),
        hb_detail="; ".join(f"{x[0]}({x[1]:.2f}A,{x[2]:.0f}d)" for x in hb_35),
        n_res_contact=len(rids), contact_rids=",".join(map(str, rids))
    )
    row.update({f"minD_{k}": v for k, v in d_motifs.items()})
    rows.append(row)

ts = pd.DataFrame(rows)
out_dir = r"C:\Users\EL-REDA\.gemini\antigravity\brain\6f4c30ca-5189-4bcc-87b3-c4bf48d8e400\scratch\md_analysis_out"
os.makedirs(out_dir, exist_ok=True)
ts.to_csv(os.path.join(out_dir, "timeseries_all67.csv"), index=False)

# Clean chronological 66 frames (drop frame 18 stray 200.0 ps)
ts_clean = ts[ts.frame != 18].copy().reset_index(drop=True)
ts_clean.to_csv(os.path.join(out_dir, "timeseries_clean66.csv"), index=False)

# Check RMSF against rmsf_html.csv
rmsf_html = pd.read_csv(r"C:\Users\EL-REDA\.gemini\antigravity\brain\6f4c30ca-5189-4bcc-87b3-c4bf48d8e400\scratch\rmsf_html.csv")
Xw = np.array(ca_pos_whole) # 67 frames
rmsf_w67 = np.sqrt(((Xw - Xw.mean(0))**2).sum(2).mean(0))
print("RMSF correlation vs HTML (67 frames, whole-protein CA fit):", np.corrcoef(rmsf_w67, rmsf_html.rmsf_A)[0,1],
      "max abs diff (A):", np.abs(rmsf_w67 - rmsf_html.rmsf_A).max())

# Compute clean RMSF (66 frames, and post-2ns 46 frames, both whole-fit and TorC_C-fit)
clean_mask = np.arange(len(frs)) != 18
Xc = np.array(ca_pos_torc_c)[clean_mask]
Xw_c = np.array(ca_pos_whole)[clean_mask]
post2_mask = ts_clean.time_ns.values >= 2.0
rmsf_df = pd.DataFrame({
    "resid": ca_resids,
    "resname": df.loc[ca_idx, "resname"].values,
    "rmsf_whole_all66_A": np.sqrt(((Xw_c - Xw_c.mean(0))**2).sum(2).mean(0)),
    "rmsf_whole_post2ns_A": np.sqrt(((Xw_c[post2_mask] - Xw_c[post2_mask].mean(0))**2).sum(2).mean(0)),
    "rmsf_TorCC_all66_A": np.sqrt(((Xc - Xc.mean(0))**2).sum(2).mean(0)),
    "rmsf_TorCC_post2ns_A": np.sqrt(((Xc[post2_mask] - Xc[post2_mask].mean(0))**2).sum(2).mean(0)),
})
rmsf_df.to_csv(os.path.join(out_dir, "rmsf_clean.csv"), index=False)

# Contacts table (all 66 and post-2ns)
resnames_map = {r.resid: f"{r.resname.title()}{r.resid}" for _, r in df[~df.is_lig][["resid","resname"]].drop_duplicates().iterrows()}
for sub_name, sub_df in [("all66", ts_clean), ("post2ns", ts_clean[ts_clean.time_ns >= 2.0])]:
    counts = {}
    for s in sub_df.contact_rids:
        if s:
            for rid in map(int, s.split(",")):
                counts[rid] = counts.get(rid, 0) + 1
    cdf = pd.DataFrame([dict(resid=k, residue=resnames_map[k], count=v, occupancy=v/len(sub_df), in_P2=k in P2) for k, v in counts.items()]).sort_values("occupancy", ascending=False)
    cdf.to_csv(os.path.join(out_dir, f"contacts_{sub_name}.csv"), index=False)

print("\n=== SUMMARY (CLEAN 66 FRAMES: 0.0 - 6.5 ns) ===")
for name, sub in [("Full 0-6.5 ns (n=66)", ts_clean), ("Equilibrated 2.0-6.5 ns (n=46)", ts_clean[ts_clean.time_ns>=2.0])]:
    print(f"\n[{name}]")
    for col in ["rmsd_TorC_C_CA_fitC", "rmsd_prot_CA_fitC", "rmsd_prot_CA_fitWhole", "rmsd_lig_heavy_fitC", "rmsd_lig_heavy_fitWhole",
                "rg_protein_mass", "lig_prot_COM_dist", "lig_P2_COM_dist", "min_dist_lig_prot", "n_lig_atoms_in_P2",
                "hbonds_33", "hbonds_35", "minD_Heme1_C48", "minD_Heme2_C77", "minD_Heme3_C138", "minD_Heme4_C170", "minD_Heme5_C329"]:
        print(f"  {col:26s}: mean={sub[col].mean():.3f} ± {sub[col].std():.3f} (min={sub[col].min():.3f}, max={sub[col].max():.3f})")
    print(f"  frac(n_lig_atoms_in_P2 >= 10): {(sub.n_lig_atoms_in_P2 >= 10).mean()*100:.1f}%")
    print(f"  frac(n_lig_atoms_in_P2 >= 1):  {(sub.n_lig_atoms_in_P2 >= 1).mean()*100:.1f}%")
    print(f"  frac(lig_P2_COM_dist > 12 A):  {(sub.lig_P2_COM_dist > 12).mean()*100:.1f}%")

print("\nTop 15 contacts (Full 0-6.5 ns):")
print(pd.read_csv(os.path.join(out_dir, "contacts_all66.csv")).head(15).to_string(index=False))
print("\nTop 15 contacts (Post 2.0 ns):")
print(pd.read_csv(os.path.join(out_dir, "contacts_post2ns.csv")).head(15).to_string(index=False))
print("\nFrames with H-bonds (<=3.5 A):")
print(ts[ts.hbonds_35 > 0][["frame","time_ns","hbonds_33","hbonds_35","hb_detail"]].to_string(index=False))
