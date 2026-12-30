"""Avant-bras et main : identifiants, lissage, sortie des os, allègement, mesures. Ajoute aux 62 pièces de l'épaule et du bras (inchangées)."""
import json,sys,numpy as np,fast_simplification as fs
sys.path.insert(0,'/tmp/mus')
from fascias import lisse_o,epaissir
from tendons_ma import os_,Z
from fascias_av import EPA
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc
from concurrent.futures import ProcessPoolExecutor
def vol(v,t):q=v[t].astype(float);return float(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6000)
def sortir(w,c,m=.08):
    for _ in range(2):
        for b in Z:
            if not b.endswith(c+'/v'):continue
            a,n,K=os_(b[:-2])
            if (a.min(0)-2>w.max(0)).any() or (a.max(0)+2<w.min(0)).any():continue
            d,i=K.query(w,distance_upper_bound=7);q=np.isfinite(d);j=i[q];s=((w[q]-a[j])*n[j]).sum(1);w[q]+=np.maximum(m-s,0)[:,None]*n[j]
    return w
def grand(v,t):
    l=cc(coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2))[1];b=np.bincount(l).argmax();t=t[l[t[:,0]]==b];u,i=np.unique(t,return_inverse=True);return v[u],i.reshape(-1,3)
def un(a):
    n,v,t,ty=a;c=n[-2:];v0=v
    if ty=='nappe':
        v,_=lisse_o(sortir(v.astype(float),c,.5),t,4);e=[EPA[k] for k in EPA if n.startswith(k)][0];w,u=epaissir(v,t,e);u0=None
    else:
        v,t=grand(v,t);w,u=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(t,np.int32),target_reduction={'av':.6,'ma':.35,'tendon':.72}[ty],agg=3);u=np.asarray(u);w=np.asarray(w).astype(float)
        w=lisse_o(w,u,{'av':90,'ma':25,'tendon':8}[ty])[0];w=sortir(w,c);w=lisse_o(w,u,2)[0];w=sortir(w,c,.03)
    if vol(w,u)<0:u=u[:,::-1]
    d=cKDTree(w).query(v[::7])[0];e=np.sort(np.concatenate([u[:,[0,1]],u[:,[1,2]],u[:,[2,0]]]),1);k=np.unique(e,axis=0,return_counts=True)[1]
    r=dict(volume_cm3=round(vol(w,u),2),triangles=len(u),aretes_non_manifold=int((k!=2).sum()))
    if ty!='nappe':r['ecart_max']=round(float(d.max()),2);r['ecart_p95']=round(float(np.percentile(d,95)),2)
    return n,w.astype('f4'),u.astype('i4'),r,(v.astype('f4'),t.astype('i4')) if ty=='nappe' else None
if __name__=='__main__':
    import os;J=[]
    for f,ty,p in(('ventres_av','av','musculus_'),('ventres_ma','ma','musculus_'),('tendons_ma','tendon',''),('nappes_av','nappe','')):
        q=np.load(f'/tmp/mus/{f}.npz');J+=[(p+k[:-2],q[k],q[k[:-2]+'/t'],ty) for k in q.files if k.endswith('/v')]
    with ProcessPoolExecutor(4) as Q:R=list(Q.map(un,J))
    B=np.load('/tmp/mus/a10/maillages.npz');O={k:B[k] for k in B.files};m=json.load(open('/tmp/mus/mesures.json'));m={k:v for k,v in m.items() if k+'/v' in B.files};N0=np.load('/tmp/mus/nappes.npz');N={k:N0[k] for k in N0.files}
    for n,v,t,r,x in R:
        assert n+'/v' not in B.files,n
        O[n+'/v'],O[n+'/t'],O[n+'/comble']=v,t,np.zeros(len(v),bool);m[n]=r
        if x:N[n+'/v'],N[n+'/t']=x
    os.makedirs('/tmp/mus/a11',exist_ok=True);np.savez_compressed('/tmp/mus/a11/maillages.npz',**O);np.savez('/tmp/mus/nappes11.npz',**N);json.dump(m,open('/tmp/mus/mesures11.json','w'),indent=1)
    print(len(m),'pièces',sum(r['triangles'] for r in m.values()),'triangles ; non fermées',[(k,r['aretes_non_manifold']) for k,r in m.items() if r['aretes_non_manifold']])
    x=[r['ecart_max'] for n,_,_,r,_ in R if 'ecart_max' in r];print('écart au lissage : max',max(x),'médiane des max',np.median(x),sorted(((r['ecart_max'],n) for n,_,_,r,_ in R if 'ecart_max' in r))[-6:])
