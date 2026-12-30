import numpy as np,glob,sys
R={}
import os
PAS_N=os.environ.get("EPAIS")
for i in(12,13,14,15):
    for p in("a" if PAS_N else "an"):R.update({k:v for k,v in np.load(f'port_{p}{i}.npz').items() if p=='a' or not k.startswith(('aponeurosis','tractus','galea','linea','centrum','platysma','venter'))})
for f in sys.argv[2:]:
    if f.endswith('.npz') and '/p/' not in f:R.update(dict(np.load(f)));continue
    z=np.load(f);n=f.split('/')[-1][:-4]
    for a in'vtTp':R[f'{n}/{a}']=z[a]
np.savez(sys.argv[1],**R);print(len(R))
