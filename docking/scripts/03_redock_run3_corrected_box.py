import sys,time,glob,re
from vina import Vina
B='/home/claude/d/docking_targeted/docking targeted/'
ids=[int(x) for x in sys.argv[1:]]
for cid in ids:
    t=time.time(); v=Vina(sf_name='vina',seed=1072026,verbosity=0,cpu=1)
    v.set_receptor(B+'rec/torC _model1.pdbqt'); v.set_ligand_from_file(B+f'ligands_pdbqt/compound_{cid}_min.pdbqt')
    v.compute_vina_maps(center=[-17.6,-14.3,12.5],box_size=[22,22,24]); v.dock(exhaustiveness=16,n_poses=9)
    e=v.energies()[0][0]; print(cid,round(e,3),round(time.time()-t),'s',flush=True)
    v.write_poses(f'/home/claude/r3fix_{cid}.pdbqt',n_poses=1,overwrite=True)
