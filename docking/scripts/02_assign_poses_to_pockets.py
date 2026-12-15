import glob,re,numpy as np,pandas as pd
from scipy.spatial import cKDTree
B='/home/claude/d/'
def rec(f):
    a=[]
    for l in open(f):
        if l.startswith('ATOM') and l[21]=='A' and l[12:16].strip()[0]!='H' and l[77:79].strip()!='HD':
            a.append((int(l[22:26]),float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return np.array(a)
def pockres(d):
    out={}
    for f in glob.glob(B+d+'/residues/*_res.pdb'):
        p=int(re.search(r'_P_(\d+)_res',f).group(1)); s=set()
        for l in open(f):
            if l.startswith('ATOM'): s.add(int(l[22:26]))
        out[p]=s
    return out
def lig(f):
    a=[]
    for l in open(f,errors='ignore'):
        if l.startswith('ENDMDL'): break
        if l.startswith(('ATOM','HETATM')) and l[77:79].strip() not in('H','HD'): a.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    return np.array(a)
cfg={'R1':('holo','docking_targ_heme/docking targ heme/rec/torC_with_heme.pdbqt','results_with_heme_','docking_targ_heme/docking targ heme/pdbqt out'),
'R2':('holo','docking_blind_heme__2_/docking blind heme/rec/torC_with_heme.pdbqt','results_with_heme_','docking_blind_heme__2_/docking blind heme/pdbqt out'),
'R3':('apo','docking_targeted/docking targeted/rec/torC _model1.pdbqt','results_without_heme_','docking_targeted/docking targeted/pdbqt out'),
'R4':('apo','docking_blind/docking blind/rec/torC _model1.pdbqt','results_without_heme_','docking_blind/docking blind/pdbqt.out')}
box={'R1':((-14.48,-25.69,-4.42),(22,22,24)),'R3':((-14.48,-25.69,-4.42),(22,22,24)),'R2':((2.111,2.839,0.77),(40,74,44)),'R4':((2.111,2.839,0.77),(40,74,44))}
rows=[]
for r,(t,rf,pd_,o) in cfg.items():
    R=rec(B+rf); pr=pockres(pd_); trees={p:cKDTree(R[np.isin(R[:,0],list(s))][:,1:]) for p,s in pr.items()}
    c,s=map(np.array,box[r]); inside=(np.abs(R[:,1:]-c)<=s/2).all(1)
    print(r,'protein atoms',len(R),'inside box %.0f%%'%(100*inside.mean()),'extent',R[:,1:].min(0).round(0),R[:,1:].max(0).round(0))
    # P2 centroid in this frame
    p2c=R[np.isin(R[:,0],list(pr[2]))][:,1:].mean(0); print('  P2 residue-atom centroid',p2c.round(1),'dist to box centre',np.linalg.norm(p2c-c).round(1))
    for f in glob.glob(B+o+'/compound_*_min_out.pdbqt'):
        cid=int(re.search(r'compound_(\d+)_',f).group(1)); L=lig(f)
        cnt={p:int((tr.query(L)[0]<4.0).sum()) for p,tr in trees.items()}
        best=max(cnt,key=cnt.get)
        rows.append(dict(run=r,cid=cid,pocket=best if cnt[best]>=3 else -1,n=len(L),c0=cnt.get(0,0),c1=cnt.get(1,0),c2=cnt[2],dP2=float(np.linalg.norm(L.mean(0)-p2c))))
d=pd.DataFrame(rows).merge(pd.read_csv('scores.csv'),on=['run','cid']); d.to_csv('loc2.csv',index=False)
for r in cfg:
    x=d[d.run==r]; top=x.nsmallest(10,'score')
    print(r,'all:',x.pocket.value_counts().to_dict(),'| top10:',top.pocket.value_counts().to_dict(),'| P2-contact frac all %.2f top10 %.2f'%((x.c2/x.n).mean(),(top.c2/top.n).mean()),'| 134:',x[x.cid==134][['pocket','score','c2','n']].values.tolist())
