import glob,re,os,numpy as np,pandas as pd
runs={
 'R1':('With heme, targeted P2','docking_targ_heme/docking targ heme/logs','docking_targ_heme/docking targ heme/pdbqt out'),
 'R2':('With heme, blind','docking_blind_heme__2_/docking blind heme/log s','docking_blind_heme__2_/docking blind heme/pdbqt out'),
 'R3':('Without heme, targeted P2','docking_targeted/docking targeted/logs','docking_targeted/docking targeted/pdbqt out'),
 'R4':('Without heme, blind','docking_blind/docking blind/logss','docking_blind/docking blind/pdbqt.out'),
}
rows=[]
for k,(name,logd,outd) in runs.items():
    for f in glob.glob(logd+'/compound_*_min.log'):
        cid=int(re.search(r'compound_(\d+)_',f).group(1))
        m=re.search(r'^\s+1\s+(-?\d+\.?\d*)',open(f,errors='ignore').read(),re.M)
        rows.append((k,cid,float(m.group(1)) if m else np.nan))
df=pd.DataFrame(rows,columns=['run','cid','score'])
print(df.groupby('run').score.describe())
df.to_csv('/home/claude/scores.csv',index=False)
for k,(n,l,o) in runs.items(): print(k,len(glob.glob(o+'/*.pdbqt')), df[df.run==k].cid.nunique(), sorted(set(range(1,141))-set(df[df.run==k].cid)))
