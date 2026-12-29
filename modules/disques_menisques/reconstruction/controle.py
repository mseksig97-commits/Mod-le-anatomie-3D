import numpy as np
from scipy.spatial import cKDTree
A=np.load('/tmp/m6/maillages.npz');B=np.load('/tmp/ep/lisse.npz')
def ins(v,t,p):
    a=v[t].astype(float);c=a.mean(1);w=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0])
    if np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()<0:w=-w
    w/=np.maximum(np.linalg.norm(w,axis=1,keepdims=True),1e-9);d,i=cKDTree(c).query(p,k=5);return np.median(np.einsum('ijk,ijk->ij',p[:,None]-c[i],w[i]),1)
for f in('/tmp/men/lig_avant.npz','/tmp/m5/maillages.npz'):
    L=np.load(f)
    for l in('anterius','posterius'):
        p=L[f'ligamentum_longitudinale_{l}/v'].astype(float)
        for g,S,pre in(('disque',A,'discus'),('os',B,('vertebra','os_sacrum'))):
            s=np.full(len(p),9.)
            for n in [k[:-2] for k in S.files if k.endswith('/v') and k.startswith(pre)]:
                v=S[n+'/v'];k=((p>v.min(0)-1)&(p<v.max(0)+1)).all(1)
                if k.any():s[k]=np.minimum(s[k],ins(v,S[n+'/t'],p[k]))
            print(f[-14:],l,g,'min',s.min().round(1),'part <-0.3 :',round(100*(s<-.3).mean(),1),'%')
r=[]
for n in [k[:-2] for k in A.files if k.startswith('discus') and k.endswith('/v')]:
    p=A[n+'/v'].astype(float);s=np.full(len(p),9.)
    for b in [k[:-2] for k in B.files if k.endswith('/v') and k.startswith(('vertebra','os_sacrum'))]:
        v=B[b+'/v'];k=((p>v.min(0)-1)&(p<v.max(0)+1)).all(1)
        if k.any():s[k]=np.minimum(s[k],ins(v,B[b+'/t'],p[k]))
    r.append((round(float(s.min()),1),round(100*(s<-.3).mean(),1),n[24:]))
print('disque dans os (min mm, % <-0.3)',sorted(r))
