"""Limites entre muscles voisins régularisées : chaque voxel prend l'étiquette majoritaire (moyenne gaussienne) ; l'enveloppe commune ne change pas. vote.py labels.npz sigma_mm"""
import sys,numpy as np
from scipy import ndimage as nd
f=sys.argv[1];s=float(sys.argv[2]);A=dict(np.load(f));W=A.get('W0',A['W']);A['W0']=W;b=np.zeros(W.shape,'f4');L=np.zeros_like(W)
for i in range(1,W.max()+1):
    q=nd.find_objects((W==i).astype('i1'))
    if not q:continue
    q=tuple(slice(max(0,u.start-12),u.stop+12) for u in q[0]);g=nd.gaussian_filter((W[q]==i).astype('f4'),(s,s/.66,s/.66),truncate=2.5);m=g>b[q];b[q][m]=g[m];L[q][m]=i
L[W==0]=0;print(f,'voxels réattribués %.1f %%'%(100*((L!=W)&(W>0)).sum()/(W>0).sum()));A['W']=L;np.savez_compressed(f,**A)
