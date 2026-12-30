"""Écart entre le relevé de droite et la surface finale, une fois les voisins écartés ; un point du relevé situé dans la pièce compte pour 0. fidelite <epais.npz> <structures.json...>"""
import numpy as np,sys,json,os
from scipy.spatial import cKDTree as K
S={}
for i in(12,13,14,15):S.update(np.load(f'/tmp/mus/a{i}/maillages.npz'))
V=np.load('/tmp/mus/ventres.npz');S.update({'musculus_'+k:V[k] for k in V.files});C=np.load(sys.argv[1])
for m in sys.argv[2:]:
    L=[]
    for s in json.load(open(m)):
        k=s['id']
        if k.endswith('_dx') and k+'/T' in C.files and k+'/v' in S:
            v=S[k+'/v'][::3];z=np.load(f'/tmp/mu/q/{k}.npz');e=K(C[k+'/v']).query(v)[0];g=np.clip(np.round((v-z['lo'])/.8).astype(int),0,np.array(z['f'].shape)-1);e[z['f'][tuple(g.T)]>0]=np.minimum(e[z['f'][tuple(g.T)]>0],0);L.append((float(np.percentile(e,95)),float(e.max()),s['terme_francais'].split(', côté')[0]))
    L.sort(reverse=True);print(m.split('/')[-2],len(L),'médiane p95 %.1f'%np.median([x[0] for x in L]),[(round(a,1),round(b),c) for a,b,c in L[:4]])
