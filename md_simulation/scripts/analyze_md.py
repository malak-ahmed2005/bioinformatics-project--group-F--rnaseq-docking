#!/usr/bin/env python3
"""Analyse a TorC + compound 134 MD trajectory (any format MDAnalysis reads: xtc, trr, dcd, nc, multi-model pdb).

Usage:
  python scripts/analyze_md.py --top path/to/topology_or_gro_or_pdb --traj path/to/traj.xtc \
         --out results --label holo_134 [--dt-ps 100] [--skip-ns 0] [--lig UNL]

Outputs (in --out):  tables/<label>_timeseries.csv, tables/<label>_rmsf.csv, tables/<label>_contacts.csv,
                     summary_<label>.json, figures/<label>_md_overview.png, figures/<label>_contacts.png
Alignment: frames are fitted on the Calpha atoms of TorC_C (residues 205-385) so that the ligand RMSD
reports motion relative to the binding domain. Whole-protein RMSD is also reported.
"""
import argparse, json, os, warnings
import numpy as np, pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import distance_array
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
P2 = [205,231,232,233,234,246,247,248,249,250,261,262,263,264,270,298,382,383,384,385]   # holo P_2 lining residues
ap = argparse.ArgumentParser()
ap.add_argument('--top',required=True); ap.add_argument('--traj',required=True); ap.add_argument('--out',default='results')
ap.add_argument('--label',default='torC_134'); ap.add_argument('--lig',default='UNL'); ap.add_argument('--dt-ps',type=float,default=None,help='override frame spacing (ps)')
ap.add_argument('--skip-ns',type=float,default=0.0,help='discard equilibration (ns) from statistics'); ap.add_argument('--cut',type=float,default=4.5,help='contact cutoff (A)')
a = ap.parse_args()
for d in ('tables','figures'): os.makedirs(f'{a.out}/{d}',exist_ok=True)
u = mda.Universe(a.top,a.traj); ref = mda.Universe(a.top,a.traj); ref.trajectory[0]
dt = a.dt_ps if a.dt_ps else (u.trajectory.dt or 1.0)
prot = 'protein'; bb = 'protein and name CA N C O'
fit_sel = 'protein and name CA and resid 205-385'
lig = u.select_atoms(f'resname {a.lig} and not name H*'); ligref = ref.select_atoms(f'resname {a.lig} and not name H*')
assert len(lig)>0, f'ligand resname {a.lig} not found'
hec = u.select_atoms('resname HEC and not name H*'); pocket = u.select_atoms('protein and not name H* and resid '+' '.join(map(str,P2)))
res_all = u.select_atoms('protein and not name H*')
fit = u.select_atoms(fit_sel); fitref = ref.select_atoms(fit_sel)
ca = u.select_atoms('protein and name CA'); caref = ref.select_atoms('protein and name CA')
rows=[]; rmsf_coords=[]; occ = {}; nfr=0
resid_of = res_all.resids
for ts in u.trajectory:
    # align on TorC_C CA
    mob = fit.positions - fit.center_of_mass(); r0 = fitref.positions - fitref.center_of_mass()
    R,_ = align.rotation_matrix(mob,r0); xyz = (u.atoms.positions - fit.center_of_mass()) @ R.T + fitref.center_of_mass()
    u.atoms.positions = xyz
    t = ts.frame*dt/1000.0
    d = lambda sel,rf: np.sqrt(((sel.positions-rf.positions)**2).sum(1).mean())
    rms_c = d(fit,fitref); rms_all = d(ca,caref); rms_lig = d(lig,ligref)
    dm = distance_array(lig.positions,res_all.positions)
    contact_atoms = dm.min(0) < a.cut
    in_pocket = distance_array(lig.positions,pocket.positions) < a.cut
    n_p2 = int(in_pocket.any(1).sum())
    for rid in np.unique(resid_of[contact_atoms]): occ[rid]=occ.get(rid,0)+1
    rg = prot_rg = u.select_atoms(prot).radius_of_gyration()
    dh = distance_array(lig.positions,hec.positions).min() if len(hec) else np.nan
    com_d = np.linalg.norm(lig.center_of_mass()-pocket.center_of_mass())
    rows.append(dict(time_ns=t,rmsd_TorC_C_CA=rms_c,rmsd_protein_CA=rms_all,rmsd_ligand_heavy=rms_lig,rg_protein=rg,min_dist_lig_protein=dm.min(),
                     n_lig_atoms_in_P2=n_p2,lig_P2_COM_dist=com_d,min_dist_lig_heme=dh))
    rmsf_coords.append(ca.positions.copy()); nfr+=1
ts_df = pd.DataFrame(rows); ts_df.to_csv(f'{a.out}/tables/{a.label}_timeseries.csv',index=False)
X = np.array(rmsf_coords); sel = ts_df.time_ns>=a.skip_ns; Xs = X[sel.values]
rmsf = np.sqrt(((Xs-Xs.mean(0))**2).sum(2).mean(0)); pd.DataFrame(dict(resid=ca.resids,resname=ca.resnames,rmsf_A=rmsf)).to_csv(f'{a.out}/tables/{a.label}_rmsf.csv',index=False)
names = {r.resid:f'{r.resname.title()}{r.resid}' for r in u.select_atoms('protein').residues}
cdf = pd.DataFrame([dict(resid=k,residue=names[k],occupancy=v/nfr,in_P2=k in P2) for k,v in occ.items()]).sort_values('occupancy',ascending=False); cdf.to_csv(f'{a.out}/tables/{a.label}_contacts.csv',index=False)
# hydrogen bonds (needs hydrogens in the topology; skipped silently if unavailable)
nh=None
try:
    from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis as HB
    h = HB(u,between=[f'resname {a.lig}','protein'],d_a_cutoff=3.3,d_h_a_angle_cutoff=120); h.run(verbose=False)
    cnt = pd.Series(h.results.hbonds[:,0]).value_counts().reindex(range(nfr),fill_value=0); nh = float(cnt[sel.values].mean())
except Exception as e: print('H-bond analysis skipped:',e)
S = ts_df[sel]; summ = dict(label=a.label,n_frames=int(nfr),length_ns=float(ts_df.time_ns.max()),dt_ps=dt,skip_ns=a.skip_ns,contact_cutoff_A=a.cut,
    rmsd_TorC_C_mean=S.rmsd_TorC_C_CA.mean(),rmsd_TorC_C_sd=S.rmsd_TorC_C_CA.std(),rmsd_protein_mean=S.rmsd_protein_CA.mean(),rmsd_protein_sd=S.rmsd_protein_CA.std(),
    rmsd_ligand_mean=S.rmsd_ligand_heavy.mean(),rmsd_ligand_sd=S.rmsd_ligand_heavy.std(),rmsd_ligand_max=S.rmsd_ligand_heavy.max(),
    rg_mean=S.rg_protein.mean(),rg_sd=S.rg_protein.std(),min_dist_lig_protein_mean=S.min_dist_lig_protein.mean(),
    frac_frames_ligand_in_P2=float((S.n_lig_atoms_in_P2>=10).mean()),mean_lig_atoms_in_P2=S.n_lig_atoms_in_P2.mean(),
    lig_P2_COM_dist_mean=S.lig_P2_COM_dist.mean(),lig_P2_COM_dist_max=S.lig_P2_COM_dist.max(),min_dist_lig_heme_min=S.min_dist_lig_heme.min(),
    hbonds_mean=nh,top_contacts=[dict(residue=r.residue,occupancy=round(r.occupancy,3)) for r in cdf.head(8).itertuples()],
    ligand_left_pocket=bool((S.lig_P2_COM_dist>12).any()))
json.dump(summ,open(f'{a.out}/summary_{a.label}.json','w'),indent=1,default=float)
# figures
C=dict(t='#1B7F79',o='#E07A1F',b='#2F5D9E',r='#C0392B',g='#2E9E4F')
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
fig,ax=plt.subplots(2,3,figsize=(11,6)); ax=ax.ravel(); t=ts_df.time_ns
ax[0].plot(t,ts_df.rmsd_TorC_C_CA,color=C['t'],label='TorC$_C$ Cα'); ax[0].plot(t,ts_df.rmsd_protein_CA,color=C['b'],alpha=.8,label='Whole protein Cα'); ax[0].set_title('A  Protein RMSD'); ax[0].set_ylabel('Å'); ax[0].legend(frameon=False,fontsize=8)
ax[1].plot(t,ts_df.rmsd_ligand_heavy,color=C['g']); ax[1].set_title('B  Compound 134 RMSD (fit on TorC$_C$)'); ax[1].set_ylabel('Å')
ax[2].plot(t,ts_df.rg_protein,color=C['o']); ax[2].set_title('C  Radius of gyration'); ax[2].set_ylabel('Å')
ax[3].plot(t,ts_df.n_lig_atoms_in_P2,color=C['t']); ax[3].set_title('D  Ligand heavy atoms within cutoff of P_2'); ax[3].set_ylabel('atoms (of %d)'%len(lig))
ax[4].plot(t,ts_df.min_dist_lig_protein,color=C['b'],label='ligand–protein'); ax[4].plot(t,ts_df.lig_P2_COM_dist,color=C['r'],label='ligand–P_2 centre'); ax[4].set_title('E  Distances'); ax[4].set_ylabel('Å'); ax[4].legend(frameon=False,fontsize=8)
rm = pd.read_csv(f'{a.out}/tables/{a.label}_rmsf.csv'); ax[5].plot(rm.resid,rm.rmsf_A,color=C['t'],lw=1)
for r in P2: ax[5].axvline(r,color=C['o'],alpha=.25,lw=.8)
ax[5].set_title('F  Cα RMSF (orange = P_2 residues)'); ax[5].set_ylabel('Å'); ax[5].set_xlabel('Residue')
for k in range(5): ax[k].set_xlabel('Time (ns)')
plt.tight_layout(); plt.savefig(f'{a.out}/figures/{a.label}_md_overview.png',dpi=200); plt.close()
top = cdf.head(12)[::-1]; fig,ax=plt.subplots(figsize=(5,3.6)); ax.barh(top.residue,top.occupancy*100,color=[C['o'] if p else '#8A97A3' for p in top.in_P2]); ax.set_xlabel(f'% of frames within {a.cut} Å of compound 134'); ax.set_title('Contact occupancy'); ax.set_xlim(0,100)
plt.tight_layout(); plt.savefig(f'{a.out}/figures/{a.label}_contacts.png',dpi=200); plt.close()
print(json.dumps(summ,indent=1,default=float))
