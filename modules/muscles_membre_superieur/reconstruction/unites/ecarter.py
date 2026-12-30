"""Écarte les muscles voisins qui se chevauchent, chacun cédant selon sa mobilité (chair 1, tendon 0,1, attache osseuse 0,1), sort les points entrés dans les os et répare les faces qui se recoupent.
ecarter.py <epais.npz> <sortie.npz> [tours]"""
import sys,re,time,numpy as np,open3d as o3d
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial import cKDTree as K
from scipy.sparse import coo_matrix
from champ import scene
F=[('rectus_femoris','vastus'),('biceps_femoris',),('triceps_brachii',),('gastrocnemius','soleus','plantaris')]        # tendons communs : non écartés
fa=lambda n:(next((i for i,c in enumerate(F) if any(x in n for x in c)),n),n[-2:])
T3=lambda a:o3d.core.Tensor(np.asarray(a,'f4'))
def dedans(s,V,v):
    """indices de v dans la pièce s, vecteurs vers la surface, faces touchées"""
    j=np.flatnonzero(((v>V.min(0))&(v<V.max(0))).all(1))
    if len(j):j=j[s.compute_occupancy(T3(v[j]),nsamples=3).numpy()>.5]
    if not len(j):return j,np.zeros((0,3)),j
    c=s.compute_closest_points(T3(v[j]));d=c['points'].numpy()-v[j];g=np.linalg.norm(d,axis=1)>.1;return j[g],d[g],c['primitive_ids'].numpy()[g]
def croise(v,t):
    """points des faces nulles ou traversées par une arête de la même pièce"""
    e=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);u=np.unique(np.sort(e,1),axis=0);a,b=v[u[:,0]],v[u[:,1]];l=np.linalg.norm(b-a,axis=1);r=scene([(v,t)]).list_intersections(T3(np.concatenate([a,(b-a)/(l[:,None]+1e-9)],1)))
    i,p,h=r['ray_ids'].numpy().astype(int),r['primitive_ids'].numpy().astype(int),r['t_hit'].numpy();g=(h>1e-4)&(h<l[i]-1e-4)&~((t[p]==u[i,:1])|(t[p]==u[i,1:])).any(1)
    q=v[t];z=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)<4e-6;return np.unique(np.r_[t[p[g]].ravel(),u[i[g]].ravel(),t[z].ravel()]),len(np.unique(p[g]))
def reparer(v,t,tours=12):
    n=len(v);i=np.r_[t[:,0],t[:,1],t[:,2]];j=np.r_[t[:,1],t[:,2],t[:,0]];A=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(n,n)).tocsr();A.data[:]=1;g=np.asarray(A.sum(1));v0=v;v=v.copy();k0=None
    for r in range(tours):
        b,k=croise(v,t);k0=k if k0 is None else k0
        if not len(b):break
        m=np.zeros(n);m[b]=1
        for _ in range(2+r//3):m=np.maximum(m,(A@m>0))
        s=np.flatnonzero(m);B=A[s]
        for _ in range(4+2*r):
            v[s]=.4*v[s]+.6*(B@v)/g[s];d=v[s]-v0[s];l=np.linalg.norm(d,axis=1,keepdims=True);v[s]=v0[s]+d*np.minimum(1,.8/(l+1e-9))      # 0,8 mm au plus : un tendon mince ne s'efface pas
    return v,k0,k
def un(n):
    v,t,mo=C[n+'/v'].astype(float),C[n+'/t'],MO[n];sn=scene([(v,t)]);P=[];U=[];mx=0;VO=set()
    for m in N:
        if m==n or fa(m)==fa(n):continue
        V=C[m+'/v'].astype(float)
        if not ((V.min(0)<v.max(0)).all() and (V.max(0)>v.min(0)).all()):continue
        tm=C[m+'/t'];j,d,p=dedans(scene([(V,tm)]),V,v)
        if len(j):VO.add(m);mx=max(mx,np.linalg.norm(d,axis=1).max());a=mo[j];b=MO[m][tm[p]].mean(1);P.append(v[j]);U.append(d*(a/(a+b))[:,None])
        j,d,p=dedans(sn,v,V)
        if len(j):VO.add(m);a=mo[t[p]].mean(1);b=MO[m][j];P.append(V[j]+d);U.append(-d*(a/(a+b))[:,None])
    if P:
        P=np.concatenate(P);U=np.concatenate(U);l=np.linalg.norm(U,axis=1);U*=((l+.08)/(l+1e-9))[:,None];_,i=np.unique(np.round(P[np.argsort(-l)]).astype(int),axis=0,return_index=True);i=np.argsort(-l)[i];P,U=P[i],U[i]
        d,i=K(P).query(v,k=min(12,len(P)),distance_upper_bound=12);d=d.reshape(len(v),-1);i=i.reshape(len(v),-1);o=np.isfinite(d);w=np.where(o,np.exp(-(np.where(o,d,0)/4.)**2),0);v=v+(U[np.where(o,i,0)]*w[...,None]).sum(1)/(w.sum(1,keepdims=True)+.2)
    for _ in range(2):                                                   # os
        D=np.zeros_like(v);e=np.zeros(len(v))
        for b,(V,s) in BO.items():
            if not ((V.min(0)<v.max(0)).all() and (V.max(0)>v.min(0)).all()):continue
            if s is None:s=scene([(V,O[b+'/t'])]);BO[b]=(V,s)
            j,d,p=dedans(s,V,v);h=np.linalg.norm(d,axis=1);g=h>np.maximum(e[j],.3);D[j[g]]=d[g];e[j[g]]=h[g]
        b=e>0
        if not b.any():break
        d,i=K(v[b]).query(v,k=min(12,b.sum()),distance_upper_bound=8);d=d.reshape(len(v),-1);i=i.reshape(len(v),-1);o=np.isfinite(d);w=np.where(o,np.exp(-(np.where(o,d,0)/2.)**2),0);v=v+(D[b][np.where(o,i,0)]*w[...,None]).sum(1)/(w.sum(1,keepdims=True)+.1)
    k0=k=0
    if FIN:v,k0,k=reparer(v,t)
    return n,v.astype('f4'),mx,k0,k,VO
def mobil(n):
    v=C[n+'/v'];d=np.full(len(v),9.)
    for b,(V,_) in BO.items():
        if (V.min(0)<v.max(0)+5).all() and (V.max(0)>v.min(0)-5).all():d=np.minimum(d,K(V).query(v,distance_upper_bound=9.)[0])
    return n,(1-.9*np.clip(C[n+'/T'] if n+'/T' in C else np.zeros(len(v)),0,1))*np.clip(.1+(d-1)/4,.1,1)
if __name__=='__main__':
    t0=time.time();C=dict(np.load(sys.argv[1]));O=dict(np.load('/tmp/ep/lisse.npz'));BO={k[:-2]:(O[k].astype(float),None) for k in O if k.endswith('/v') and 'alveolaris' not in k};N=[k[:-2] for k in C if re.match('(muscul|venter).*/v$',k)];N.sort(key=lambda n:-len(C[n+'/v']))
    with ProcessPoolExecutor(4) as X:MO=dict(X.map(mobil,N,chunksize=4))
    C0={n:C[n+'/v'] for n in N}
    if len(sys.argv)>4:C.update({k:x for k,x in np.load(sys.argv[4]).items()})
    print('mobilité',round(time.time()-t0),flush=True);TR=int(sys.argv[3]) if len(sys.argv)>3 else 8;import os;act=[n for n in N if re.search(os.environ.get('ACT','.'),n)]
    for r in range(TR):
        FIN=r>=TR-3 or r==0
        with ProcessPoolExecutor(4) as X:R=list(X.map(un,act,chunksize=1))
        for n,v,*_ in R:C[n+'/v']=v
        if r>=2:act=[n for n in N if n in {x for q in R if q[2]>.4 or q[4] for x in(q[0],*(q[5] if q[2]>.4 else ()))} or r==TR-4]
        L=sorted(((round(float(x[2]),1),x[0]) for x in R),reverse=True);print(r,round(time.time()-t0),'s, muscles entrés >0,5:',sum(a>.5 for a,_ in L),'>1:',sum(a>1 for a,_ in L),L[:3],'recoupes',sum(x[3] for x in R),'->',sum(x[4] for x in R),len(act),flush=True)
    m=sorted(((round(float(np.linalg.norm(C[n+'/v']-C0[n],axis=1).max()),1),n) for n in N),reverse=True);print('déplacement max',m[:12]);np.savez(sys.argv[2],**{n+'/v':C[n+'/v'] for n in N})
