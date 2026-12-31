import sys;sys.path[:0]=['/tmp/mu'];import numpy as np,open3d as o3d
from champ import scene
def f(p):
    o=np.load(p);N=[k[:-2] for k in o.files if k.endswith('/v') and not k.endswith('_sn/v') and not k.startswith('dens')];S={n:scene([(o[n+'/v'],o[n+'/t'])]) for n in N};R={}
    for n in N:
        v=o[n+'/v'];
        for m in N:
            if m==n:continue
            w=o[m+'/v'];q=v[((v>w.min(0))&(v<w.max(0))).all(1)]
            if not len(q):continue
            x=o3d.core.Tensor(q.astype('f4'));d=np.where(S[m].compute_occupancy(x,nsamples=3).numpy()>.5,S[m].compute_distance(x).numpy(),0).max();k=tuple(sorted((n,m)));R[k]=max(R.get(k,0),float(d))
    return R
a,b=f('/tmp/ct/c0.npz' if 0 else '/mnt/project-files/squelette/donnees-de-travail/os-avant-regularisation.npz'),f('/tmp/ct/r2.npz')
print('avant >.5 :',sum(x>.5 for x in a.values()),'après',sum(x>.5 for x in b.values()));print([(k,round(a.get(k,0),1),round(x,1)) for k,x in sorted(b.items(),key=lambda z:-z[1]) if x>.4 and x>a.get(k,0)+.15][:25])
