"""Tronc : identifiants, sortie des os, allègement, mesures. Remplace le grand rond et son tendon ; les 224 autres pièces du membre supérieur ne changent pas."""
import json,sys,os,numpy as np,fast_simplification as fs
sys.path.insert(0,'/tmp/mus')
from fascias import lisse_o,epaissir
from assembler_av import vol,grand
from tendons_ma import os_
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
_z=np.load('/tmp/ep/lisse.npz');_L={k:_z[k] for k in _z.files};B=[k[:-2] for k in _L if k.endswith('/v') and (k.split('_')[0] in('costa','cartilago','vertebra','scapula','clavicula','humerus','manubrium','corpus') or k.startswith(('os_sacrum','os_coxae','os_occipitale')))]
EPT=dict(fascia_thoracolumbalis=1.0,fascia_pectoralis=.6,fascia_clavipectoralis=.6,aponeurosis=.9,tendo_trapezii=1.0)
OS={}
def oss(n):
    if n not in OS:
        from tendons_ma import norm
        v=_L[n+'/v'].astype(float);OS[n]=(v,norm(v,_L[n+'/t']),cKDTree(v))
    return OS[n]
def sortir(w,m=.08,prof=7):
    lo,hi=w.min(0)-2,w.max(0)+2
    for _ in range(2):
        for b in B:
            v=_L[b+'/v'] if b not in OS else OS[b][0]
            if (v.min(0)>hi).any() or (v.max(0)<lo).any():continue
            a,n,K=oss(b);d,i=K.query(w,distance_upper_bound=prof);q=np.isfinite(d);j=i[q];s=((w[q]-a[j])*n[j]).sum(1);w[q]+=np.maximum(m-s,0)[:,None]*n[j]
    return w
def noeuds(v,t):
    # retire les triangles accrochés à un sommet de bord en nœud papillon
    for _ in range(5):
        e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);u,k=np.unique(e,axis=0,return_counts=True);b=np.bincount(u[k==1].ravel(),minlength=len(v))>2;b[np.unique(u[k>2])]=1
        if not b.any():break
        t=t[~b[t].any(1)]
    return grand(v,t)
def un(a):
    n,v,t,ty=a;v0=v
    if ty=='nappe':
        v,_=lisse_o(sortir(v.astype(float),.5),t,4)
        if len(t)>20000:v,t=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(t,np.int32),target_reduction=.65,agg=3);v=lisse_o(np.asarray(v).astype(float),np.asarray(t),4)[0];t=np.asarray(t)
        v,t=noeuds(v,t);v=sortir(np.asarray(v).astype(float),.55,9);w,u=epaissir(v,t,next(EPT[k] for k in EPT if n.startswith(k)))
    else:
        if ty=='v':v,t=grand(v,t)
        big=len(t)>150000;w,u=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(t,np.int32),target_reduction={'v':.82 if big else .7,'t':.72}[ty],agg=3);u=np.asarray(u);w=np.asarray(w).astype(float)
        w=lisse_o(w,u,60 if ty=='v' else 8)[0];w=sortir(w);w=lisse_o(w,u,3)[0];w=sortir(w,.03)
    if vol(w,u)<0:u=u[:,::-1]
    e=np.sort(np.concatenate([u[:,[0,1]],u[:,[1,2]],u[:,[2,0]]]),1);k=np.unique(e,axis=0,return_counts=True)[1];r=dict(volume_cm3=round(vol(w,u),2),triangles=len(u),aretes_non_manifold=int((k!=2).sum()))
    if ty!='nappe':d=cKDTree(w).query(v[::7])[0];r['ecart_max']=round(float(d.max()),2);r['ecart_p95']=round(float(np.percentile(d,95)),2)
    return n,w.astype('f4'),u.astype('i4'),r,(v.astype('f4'),t.astype('i4')) if ty=='nappe' else None
if __name__=='__main__':
    J=[]
    for f,ty,p in(('ventres_tr','v','musculus_'),('tendons_tr','t',''),('nappes_tr','nappe','')):
        q=np.load(f'/tmp/mus/{f}.npz');J+=[(p+k[:-2],q[k],q[k[:-2]+'/t'],ty) for k in q.files if k.endswith('/v')]
    with ProcessPoolExecutor(5) as Q:R=list(Q.map(un,J))
    A=np.load('/tmp/mus/a11/maillages.npz');O={k:A[k] for k in A.files};m=json.load(open('/tmp/mus/mesures11.json'));N0=np.load('/tmp/mus/nappes11.npz');N={k:N0[k] for k in N0.files}
    for n,v,t,r,x in R:
        assert (n+'/v' not in O)!=('teres_major' in n),n
        O[n+'/v'],O[n+'/t'],O[n+'/comble']=v,t,np.zeros(len(v),bool);m[n]=r
        if x:N[n+'/v'],N[n+'/t']=x
        print(n,r)
    os.makedirs('/tmp/mus/a12',exist_ok=True);np.savez_compressed('/tmp/mus/a12/maillages.npz',**O);np.savez('/tmp/mus/nappes12.npz',**N);json.dump(m,open('/tmp/mus/mesures12.json','w'),indent=1);print(len(m),'pièces',sum(r['triangles'] for r in m.values()),'triangles')
