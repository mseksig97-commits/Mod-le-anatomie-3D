"""Fascias, aponévroses isolées et rétinaculums reposés sur les muscles agrandis. gaines.py <autres.npz> <finis.npz>"""
import sys,re,numpy as np,open3d as o3d
from scipy.spatial import cKDTree as K
from champ import scene
OS=dict(np.load('/tmp/ep/lisse.npz'));A=dict(np.load(sys.argv[1]));F=np.load(sys.argv[2]);M=[(k[:-2],F[k],F[k[:-1]+'t']) for k in F.files if k.endswith('/v')]
for k in [k for k in A if k.endswith('/v') and re.search('fascia|aponeurosis|retinac|tractus|platysma|intercostalis|frontalis|septum|lamina',k)]:
    v=A[k].astype(float);v0=v.copy();N=[(a,b) for _,a,b in M if (a.max(0)>v.min(0)-8).all() and (a.min(0)<v.max(0)+8).all()]
    if 'intercostalis' in k:N+=[(OS[b],OS[b[:-1]+'t']) for b in OS if b.endswith('/v') and 'cost' in b and (OS[b].max(0)>v.min(0)-3).all() and (OS[b].min(0)<v.max(0)+3).all()]
    if not N:continue
    S=[scene([x]) for x in N];n0=None
    for it in range(9 if 'intercostalis' in k else 5):
        D=np.zeros_like(v);bad=np.zeros(len(v),bool)
        for (a,b),s in zip(N,S):
            j=np.flatnonzero(((v>a.min(0))&(v<a.max(0))).all(1))
            if not len(j):continue
            p=o3d.core.Tensor(v[j].astype('f4'));o=s.compute_occupancy(p,nsamples=3).numpy()>.5;j=j[o]
            if not len(j):continue
            c=s.compute_closest_points(o3d.core.Tensor(v[j].astype('f4')))['points'].numpy()-v[j];l=np.linalg.norm(c,axis=1,keepdims=True);c*=(l+.4)/(l+1e-6);g=(l[:,0]>np.linalg.norm(D[j],axis=1));D[j[g]]=c[g];bad[j]=1
        n=bad.sum();n0=n if n0 is None else n0
        if n<.002*len(v):break
        T=K(v[bad]);d,i=T.query(v,k=min(16,n),distance_upper_bound=12);w=np.where(np.isfinite(d),np.exp(-(np.where(np.isfinite(d),d,0)/4)**2),0);dd=D[bad];i=np.where(i<n,i,0);X=(dd[i]*w[...,None]).sum(1)/(w.sum(1,keepdims=True)+.15);v+=X
    A[k]=v.astype('f4');print(k[:-2],'points dans un muscle',n0,'->',n,'sur',len(v),flush=True)
np.savez(sys.argv[1],**A)
