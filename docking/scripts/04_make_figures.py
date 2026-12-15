import numpy as np,pandas as pd,glob,re,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch,Patch
from matplotlib.lines import Line2D
from scipy.spatial import cKDTree
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlesize':10,'figure.dpi':200})
TEAL,ORG,RED,BLUE,GREY,GRN,PUR='#1B7F79','#E07A1F','#C0392B','#2F5D9E','#8A97A3','#2E9E4F','#7B4FA0'
B='/home/claude/d/'
# ---------- structure
def rd(f):
    a=[]
    for l in open(f):
        if l.startswith(('ATOM','HETATM')): a.append(dict(rec=l[:6].strip(),name=l[12:16].strip(),res=l[17:20],ch=l[21],n=int(l[22:26]),x=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]),el=l[76:78].strip()))
    return a
h=rd('/mnt/user-data/uploads/torC_with_heme.pdb')
prot=[a for a in h if a['rec']=='ATOM']; hec=[a for a in h if a['res']=='HEC']
ca=np.array([a['x'] for a in prot if a['name']=='CA']); can=[a['n'] for a in prot if a['name']=='CA']
p2=[205,231,232,233,234,246,247,248,249,250,261,262,263,264,270,298,382,383,384,385]
def lig(f,mode1=True):
    L=[]
    for l in open(f,errors='ignore'):
        if l.startswith('ENDMDL'): break
        if l.startswith(('ATOM','HETATM')) and l[77:79].strip() not in('H','HD'): L.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    return np.array(L)
L134=lig(B+'docking_targ_heme/docking targ heme/pdbqt out/compound_134_min_out.pdbqt')
def bonds(X,cut=1.9):
    t=cKDTree(X); return [(i,j) for i,j in t.query_pairs(cut)]
fig,ax=plt.subplots(1,2,figsize=(10,4.6),gridspec_kw={'width_ratios':[1.15,1]})
# overview: view along axis chosen so P2 and hemes separate; use PCA of CA
allp=np.vstack([ca,np.array([a['x'] for a in hec])]); c0=allp.mean(0); U,S,Vt=np.linalg.svd(allp-c0); ax_=Vt[:2]; dep=Vt[2]
pr=lambda X:(X-c0)@ax_.T
A=ax[0]; P=pr(ca); n=np.array(can)
for lo,hi,col in [(1,204,'#9DB4C8'),(205,390,TEAL)]:
    m=(n>=lo)&(n<=hi); A.plot(P[m,0],P[m,1],'-',color=col,lw=1.6,alpha=.9,solid_capstyle='round')
H=pr(np.array([a['x'] for a in hec])); A.scatter(H[:,0],H[:,1],s=7,color=RED,alpha=.85,zorder=3)
for ch in 'BCDEF':
    fe=[a['x'] for a in hec if a['ch']==ch and a['name']=='FE'][0]; q=pr(fe[None])[0]; A.scatter(*q,s=60,color='#7A1F16',edgecolor='white',zorder=4)
m2=np.isin(n,p2); A.scatter(P[m2,0],P[m2,1],s=26,color=ORG,edgecolor='white',lw=.5,zorder=5)
Lp=pr(L134); A.scatter(Lp[:,0],Lp[:,1],s=14,color=GRN,zorder=6)
A.set_aspect('equal'); A.axis('off'); A.set_title('A  Holo TorC monomer (5 × HEC)')
A.legend(handles=[Line2D([0],[0],color='#9DB4C8',lw=3,label='TorC$_N$ (1–204)'),Line2D([0],[0],color=TEAL,lw=3,label='TorC$_C$ (205–390)'),Line2D([0],[0],marker='o',color='w',markerfacecolor=RED,ms=7,label='Heme c (HEC)'),Line2D([0],[0],marker='o',color='w',markerfacecolor=ORG,ms=7,label='P_2 Cα'),Line2D([0],[0],marker='o',color='w',markerfacecolor=GRN,ms=6,label='Compound 134')],loc='lower left',fontsize=7.5,frameon=False)
# zoom
Bx=ax[1]; sel=[a for a in prot if a['n'] in p2]; X=np.array([a['x'] for a in sel]); allx=np.vstack([X,L134]); c1=allx.mean(0)
Ul,Sl,Vl=np.linalg.svd(L134-L134.mean(0)); nrm=np.cross(Vl[0],Vl[1]); u1=Vl[0]; u2=np.cross(nrm,u1); ax2=np.array([u1,u2]); q=lambda Y:(Y-c1)@ax2.T
Q=q(X)
for i,j in bonds(X): Bx.plot([Q[i,0],Q[j,0]],[Q[i,1],Q[j,1]],color='#C9CFD6',lw=1.3,zorder=1)
Bx.scatter(Q[:,0],Q[:,1],s=6,color='#8A97A3',zorder=2)
QL=q(L134)
for i,j in bonds(L134,1.7): Bx.plot([QL[i,0],QL[j,0]],[QL[i,1],QL[j,1]],color=GRN,lw=3,zorder=4,solid_capstyle='round')
lab={262:'Gln262',250:'Trp250',385:'Asp385',248:'Thr248',263:'Phe263',298:'Lys298',270:'Val270',232:'Glu232'}
for rn,t in lab.items():
    pts=np.array([a['x'] for a in sel if a['n']==rn]); qq=q(pts).mean(0); Bx.annotate(t,qq,fontsize=7.5,color=ORG,fontweight='bold',ha='center',va='center',zorder=6,bbox=dict(boxstyle='round,pad=0.12',fc='white',ec='none',alpha=.75))
Bx.set_aspect('equal'); Bx.axis('off'); Bx.set_title('B  Compound 134 in pocket P_2 (Run 1)')
plt.tight_layout(); plt.savefig('fig/f2_structure.png',bbox_inches='tight'); plt.close()

# ---------- workflow
fig,ax=plt.subplots(figsize=(10,1.7)); ax.axis('off'); ax.set_xlim(0,100); ax.set_ylim(0,20)
steps=[('AlphaFold model\nP58359 (monomer)','#EAF1F7'),('Add 5 × heme c\n(CXXCH motifs)','#FBE9E7'),('Validation\nERRAT · MolProbity\nPROCHECK · Verify3D','#EAF6F5'),('Pocket prediction\nholo vs apo','#FFF3E0'),('4 Vina runs\n140 ligands','#EFE9F6'),('Select cpd 134\n→ MD simulation','#E4F5E8')]
w=14.5; gap=2.6
for i,(t,c) in enumerate(steps):
    x=1+i*(w+gap); ax.add_patch(FancyBboxPatch((x,3),w,14,boxstyle='round,pad=0.3,rounding_size=1.2',fc=c,ec='#9AA5B1',lw=1)); ax.text(x+w/2,10,t,ha='center',va='center',fontsize=8)
    if i<5: ax.add_patch(FancyArrowPatch((x+w+.4,10),(x+w+gap-.4,10),arrowstyle='-|>',mutation_scale=10,color='#55606B'))
plt.savefig('fig/f1_workflow.png',bbox_inches='tight'); plt.close()

# ---------- validation
fig,ax=plt.subplots(1,4,figsize=(10.5,3.2))
a=ax[0]; a.bar(['ERRAT'],[99.47],color=TEAL,width=.5); a.axhline(95,ls='--',color=GREY,lw=1); a.text(.3,87,'95% (good)',fontsize=7,color=GREY,ha='right'); a.set_ylim(0,108); a.text(0,101,'99.47',ha='center',va='bottom',fontweight='bold',fontsize=9); a.set_title('ERRAT'); a.set_ylabel('overall quality factor')
a=ax[1]; x=np.arange(2); w=.26
pc=[93.7,6.3,0.0]; mp=[97.7,2.1,0.3]; cl=[TEAL,'#E6B34F',RED]; nm=['Core / favored','Allowed','Disallowed / outlier']
for k in range(3):
    a.bar(x+(k-1)*w,[pc[k],mp[k]],w,color=cl[k],label=nm[k])
    for xi,v in zip(x+(k-1)*w,[pc[k],mp[k]]): a.text(xi,v+1.5,f'{v:g}',ha='center',fontsize=7)
a.set_xticks(x); a.set_xticklabels(['PROCHECK','MolProbity']); a.set_ylabel('% residues'); a.set_ylim(0,140); a.set_title('Ramachandran'); a.legend(frameon=False,fontsize=6.5,loc='upper center',ncol=1,bbox_to_anchor=(.5,1.0))
a=ax[2]; names=['Clashscore','MolProb.\nscore','Rotamer\noutl. %','Cβ dev.','PROCHECK\nG-factor']; v=[6.38,1.42,0.9,0,0.20]
a.barh(range(5),v,color=[ORG,TEAL,TEAL,TEAL,TEAL],height=.6); a.set_yticks(range(5)); a.set_yticklabels(names,fontsize=7); a.invert_yaxis(); a.set_title('Geometry')
for i,x in enumerate(v): a.text(x+.15,i,f'{x:g}',va='center',fontsize=7.5)
a.set_xlim(0,8)
a=ax[3]; a.bar(['Verify3D'],[68.97],color=RED,width=.5); a.axhline(80,ls='--',color=GREY,lw=1); a.text(.32,81,'80% (pass)',fontsize=7,color=GREY,ha='right'); a.set_ylim(0,100); a.text(0,70,'68.97',ha='center',va='bottom',fontweight='bold'); a.set_title('Verify3D 3D–1D'); a.set_ylabel('% residues ≥ 0.1')
plt.tight_layout(); plt.savefig('fig/f3_validation.png',bbox_inches='tight'); plt.close()

# ---------- pockets
fig,ax=plt.subplots(1,2,figsize=(10,3.4),gridspec_kw={'width_ratios':[1.1,1]})
vh=[695.39,656.02,456.82,329.13,326.11,315.74]; va=[3014.38,462.33,431.49,298.55,286.74,271.12]
x=np.arange(6); a=ax[0]; a.bar(x-.2,vh,.4,color=TEAL,label='Holo (+5 HEC)'); a.bar(x+.2,va,.4,color=ORG,label='Apo (−HEC)')
a.set_xticks(x); a.set_xticklabels([f'P_{i}' for i in range(6)]); a.set_ylabel('Pocket volume (Å³)'); a.set_title('A  Predicted pocket volumes'); a.legend(frameon=False,fontsize=8,loc='upper right')
a.annotate('3,014 Å³\nempty heme\ncavity',(0.2,3014),xytext=(1.2,2700),fontsize=7.5,arrowprops=dict(arrowstyle='-',color=GREY)); a.annotate('P_2 conserved\n457 vs 431 Å³',(2,500),xytext=(2.4,1500),fontsize=7.5,arrowprops=dict(arrowstyle='->',color=GREY))
a.set_ylim(0,3300)
a=ax[1]; holo=[205,231,232,233,234,246,247,248,249,250,261,262,263,264,270,298,382,383,384,385]; apo=[205,231,232,233,234,246,247,248,249,250,261,262,263,270,298,369,382,383,384,385]
aa={205:'T',231:'S',232:'E',233:'V',234:'K',246:'E',247:'I',248:'T',249:'G',250:'W',261:'T',262:'Q',263:'F',264:'P',270:'V',298:'K',369:'K',382:'A',383:'H',384:'G',385:'D'}
allr=sorted(set(holo)|set(apo))
for i,r in enumerate(allr):
    col=TEAL if (r in holo and r in apo) else (ORG if r in holo else PUR)
    a.add_patch(plt.Rectangle((i%11,-(i//11)*1.25),0.9,1,fc=col,ec='white')); a.text(i%11+.45,-(i//11)*1.25+.55,f'{aa[r]}{r}',ha='center',va='center',color='white',fontsize=7.2,fontweight='bold')
a.set_xlim(-.1,11); a.set_ylim(-2.7,1.2); a.axis('off'); a.set_title('B  P_2 lining residues: 19 of 20 shared')
a.legend(handles=[Patch(color=TEAL,label='Shared (19)'),Patch(color=ORG,label='Holo only (P264)'),Patch(color=PUR,label='Apo only (K369)')],loc='lower center',ncol=3,frameon=False,fontsize=7.5,bbox_to_anchor=(.5,-.12))
plt.tight_layout(); plt.savefig('fig/f4_pockets.png',bbox_inches='tight'); plt.close()

# ---------- docking
s=pd.read_csv('scores.csv'); fx=pd.read_csv('r3fix.csv')
fig,ax=plt.subplots(1,2,figsize=(10,3.9),gridspec_kw={'width_ratios':[1.25,1]})
a=ax[0]; groups=[('R1\nholo\ntargeted',s[s.run=='R1'].score.values,TEAL),('R2\nholo\nblind',s[s.run=='R2'].score.values,BLUE),('R3\napo targeted\n(box offset)',s[s.run=='R3'].score.values,'#C8CED4'),('R3 re-dock\ncorrected box\n(n=23)',fx.score.values,ORG),('R4\napo\nblind',s[s.run=='R4'].score.values,PUR)]
bp=a.boxplot([g[1] for g in groups],positions=range(5),widths=.55,patch_artist=True,showfliers=False,medianprops=dict(color='black'))
for p,g in zip(bp['boxes'],groups): p.set_facecolor(g[2]); p.set_alpha(.85)
rng=np.random.default_rng(1)
for i,g in enumerate(groups): a.scatter(i+rng.normal(0,.07,len(g[1])),g[1],s=5,color='#444',alpha=.35,zorder=3)
v134=[s[(s.run=='R1')&(s.cid==134)].score.item(),s[(s.run=='R2')&(s.cid==134)].score.item(),s[(s.run=='R3')&(s.cid==134)].score.item(),fx[fx.cid==134].score.item(),s[(s.run=='R4')&(s.cid==134)].score.item()]
a.scatter(range(5),v134,marker='*',s=150,color=GRN,edgecolor='black',lw=.6,zorder=5,label='Compound 134')
a.set_xticks(range(5)); a.set_xticklabels([g[0] for g in groups],fontsize=7); a.set_ylabel('Best Vina affinity (kcal/mol)'); a.set_title('A  Score distributions'); a.legend(frameon=False,fontsize=8,loc='lower left')
p=s.pivot(index='cid',columns='run',values='score'); a=ax[1]
a.scatter(p.R1,p.R4,s=14,color=GREY,alpha=.7); 
for c in [134,97,22,19]: a.scatter(p.R1[c],p.R4[c],s=40 if c!=134 else 130,color=GRN if c==134 else ORG,marker='*' if c==134 else 'o',edgecolor='black',lw=.5,zorder=4); a.annotate(str(c),(p.R1[c],p.R4[c]),xytext=(4,4),textcoords='offset points',fontsize=8,fontweight='bold')
r=np.corrcoef(p.R1,p.R4)[0,1]; a.text(.04,.95,f'r = {r:.2f}',transform=a.transAxes,va='top'); a.set_xlabel('Run 1 affinity (holo, P_2)'); a.set_ylabel('Run 4 affinity (apo, blind)'); a.set_title('B  Ranking consistency')
plt.tight_layout(); plt.savefig('fig/f5_scores.png',bbox_inches='tight'); plt.close()
print({a:b for a,b in [('r14',np.corrcoef(p.R1,p.R4)[0,1]),('r12',np.corrcoef(p.R1,p.R2)[0,1]),('r24',np.corrcoef(p.R2,p.R4)[0,1])]})

# ---------- pose localisation
exec(open('loc2.py').read().split("cfg=")[0])
R=rec(B+'docking_targeted/docking targeted/rec/torC _model1.pdbqt'); pra=pockres('results_without_heme_'); tra={p:cKDTree(R[np.isin(R[:,0],list(sset))][:,1:]) for p,sset in pra.items()}
fp=[]
for f in glob.glob('r3fix_*.pdbqt'):
    Lg=lig(f); cnt={p:int((t.query(Lg)[0]<4.0).sum()) for p,t in tra.items()}; b=max(cnt,key=cnt.get); fp.append(b if cnt[b]>=3 else -1)
loc=pd.read_csv('loc2.csv')
def cats(pk):
    pk=pd.Series(pk); return {'P_2 (surface, conserved)':(pk==2).mean()*100,'P_0 (heme-associated cavity)':(pk==0).mean()*100,'P_1':(pk==1).mean()*100,'Other pockets':(~pk.isin([0,1,2,-1])).mean()*100,'No pocket':(pk==-1).mean()*100}
rowsd={'R1\nholo targeted':cats(loc[loc.run=='R1'].pocket),'R2\nholo blind':cats(loc[loc.run=='R2'].pocket),'R3 corrected\n(n=23)':cats(fp),'R4\napo blind':cats(loc[loc.run=='R4'].pocket)}
df=pd.DataFrame(rowsd).T; print(df.round(1)); df.to_csv('poseloc.csv')
fig,a=plt.subplots(figsize=(7.5,3.4)); left=np.zeros(len(df)); cols=[ORG,RED,'#E6B34F',BLUE,'#C8CED4']
for c,col in zip(df.columns,cols): a.barh(range(len(df)),df[c],left=left,color=col,label=c,height=.6); left+=df[c].values
a.set_yticks(range(len(df))); a.set_yticklabels(df.index,fontsize=8); a.invert_yaxis(); a.set_xlabel('% of top-ranked poses'); a.set_xlim(0,100); a.legend(frameon=False,fontsize=7.5,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.22)); a.set_title('Where the best pose of each ligand lands')
plt.tight_layout(); plt.savefig('fig/f6_localisation.png',bbox_inches='tight'); plt.close()
