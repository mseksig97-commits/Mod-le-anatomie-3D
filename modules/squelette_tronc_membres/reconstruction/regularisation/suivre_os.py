"""Ligaments, disques, capsules, larynx, muscles et reliefs suivent les os redessinés. suivre_os.py <os avant> <os après> <dossier de sortie>
Champ de déplacement mesuré à la surface des os, étendu au voisinage (nul à 25 mm), puis ce qui entre davantage qu'avant dans un os est repoussé."""
import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np,json,os
from scipy.spatial import cKDTree as K
from scipy import ndimage as nd
import open3d as o3d
from champ import scene
A,B,D=np.load(sys.argv[1]),np.load(sys.argv[2]),sys.argv[3];os.makedirs(D,exist_ok=True);T=o3d.core.Tensor;PAS=2.5
N=[k[:-2] for k in A.files if k.endswith('_dx/v') or k.endswith('/v') and not k.endswith('_sn/v')];p=[];d=[]
for n in N:
    a,b=A[n+'/v'].astype(float),B[n+'/v'].astype(float);a=a[::max(1,len(a)//6000)]
    if A[n+'/v'].shape==B[n+'/v'].shape and np.array_equal(A[n+'/v'],B[n+'/v']):u=np.zeros(a.shape)
    else:
        u=b[K(b).query(a)[1]]-a;l=np.linalg.norm(u,axis=1,keepdims=True);u*=np.minimum(1,10/np.maximum(l,1e-6))
        if 'cartilago' in n:
            w=np.where(l[:,0]>9.9,0.05,1.);u*=w[:,None]          # la partie du cartilage qui n'existe plus n'entraîne rien
    p.append(a);d.append(u)
p,d=np.concatenate(p),np.concatenate(d);lo=p.min(0)-40;n=np.ceil((p.max(0)+40-lo)/PAS).astype(int)+1;i=np.round((p-lo)/PAS).astype(int);k=np.ravel_multi_index(i.T,n);C=(np.bincount(k,minlength=n.prod())>0).astype('f4');c=np.maximum(np.bincount(k,minlength=n.prod()),1)
E=(1,2,4,8);f=lambda v:sum(nd.gaussian_filter(v.reshape(n).astype('f4'),e,truncate=3,mode='constant')/e**2 for e in E);W=f(C)+1e-9;U=[f(np.bincount(k,d[:,j],minlength=n.prod())/c)/W for j in range(3)];KA=K(p)
S0=[scene([(A[m+'/v'],A[m+'/t'])]) for m in N];S1=[scene([(B[m+'/v'],B[m+'/t'])]) for m in N];BX=[(np.minimum(A[m+'/v'].min(0),B[m+'/v'].min(0)),np.maximum(A[m+'/v'].max(0),B[m+'/v'].max(0))) for m in N]
def prof(s,q):
    x=T(q.astype('f4'));o=s.compute_occupancy(x,nsamples=3).numpy()>.5;r=s.compute_closest_points(x)['points'].numpy()-q;return np.where(o,np.linalg.norm(r,axis=1),0.),r
def lisser_champ(v,u,s=4.,tours=1):
    """moyenne du déplacement dans un rayon de 2,5 s : les deux faces d'un muscle mince bougent ensemble"""
    c=np.round(v/1.2).astype(int);_,i,r=np.unique(c,axis=0,return_index=True,return_inverse=True);r=r.ravel();n=np.bincount(r);P=np.stack([np.bincount(r,v[:,k]) for k in range(3)],1)/n[:,None];U=np.stack([np.bincount(r,u[:,k]) for k in range(3)],1)/n[:,None];t=K(P)
    for _ in range(tours):
        M=t.sparse_distance_matrix(t,2.5*s,output_type='coo_matrix').tocsr();M.data=np.exp(-M.data**2/2/s/s);import scipy.sparse as sp
        M=M+sp.eye(len(P));U=(M@U)/np.asarray(M.sum(1))
    d,j=t.query(v,k=6);w=1/(d+.3);return (U[j]*w[...,None]).sum(1)/w.sum(1)[:,None]
def suivre_muscle(v):
    v=np.asarray(v,float);u=suivre(v)-v
    if np.abs(u).max()<.05:return v+u
    return degager(v,v+lisser_champ(v,u))
def degager(v,z,tours=7):
    """ce qui entre encore dans un os plus qu'avant est repoussé par petites poussées, chacune étalée sur les voisins"""
    z=z.copy();P0={}
    for g in range(tours):
        e=np.zeros_like(z);pire=0
        for i,(s0,s1,(a,b)) in enumerate(zip(S0,S1,BX)):
            m=np.where(((z>a)&(z<b)).all(1))[0]
            if not len(m):continue
            p1,r=prof(s1,z[m]);h=p1>.2
            if not h.any():continue
            m=m[h];p1,r=p1[h],r[h];x=np.maximum(p1-prof(s0,v[m])[0]-.1,0);pire=max(pire,x.max());f=r*(np.minimum(x,4)/p1)[:,None];k=np.linalg.norm(f,axis=1)>np.linalg.norm(e[m],axis=1);e[m[k]]=f[k]
        if pire<.35:break
        q=np.where(np.linalg.norm(e,axis=1)>.05)[0];w=np.where(K(z[q]).query(z,distance_upper_bound=9)[0]<9)[0];z[w]+=lisser_champ(v[w],e[w]*1.6,s=2.2 if g<4 else 1.4)
    return z
def suivre(v,pousse=True):
    v=np.asarray(v,float);e=KA.query(v,distance_upper_bound=26)[0];w=np.clip((25-np.minimum(e,25))/20,0,1);w=w*w*(3-2*w);q=((v-lo)/PAS).T;z=v+np.stack([nd.map_coordinates(u,q,order=1,mode='nearest') for u in U],1)*w[:,None]
    if pousse:
        for s0,s1,(a,b) in zip(S0,S1,BX):
            m=np.where(((z>a)&(z<b)).all(1))[0]
            if not len(m):continue
            p1,r=prof(s1,z[m]);h=p1>.05
            if not h.any():continue
            m=m[h];p1,r=p1[h],r[h];p0,_=prof(s0,v[m]);x=np.maximum(p1-p0,0);z[m]+=r*(np.minimum(x,3)/p1)[:,None]
    return z
if __name__=='__main__':
    JOB=[(f'/tmp/fb/a{i}/maillages.npz',f'a{i}.npz') for i in range(5,10)]+[(f'/tmp/mu/{x}.npz',x+'.npz') for x in('finis','finis_avant_coiffe','autres_m','autres_page_m')]
    def fait(j):
        s,o=j;Z=dict(np.load(s));e=[]
        for k in list(Z):
            if not k.endswith('/v') or k.endswith('_sn/v'):continue
            v=Z[k];z=(suivre_muscle if '/mu/' in s or 'muscles' in s or 'autres' in s else suivre)(v).astype('f4');e.append((round(float(np.linalg.norm(z-v,axis=1).max()),1),k[:-2]));Z[k]=z
            if k.endswith('_dx/v') and k[:-4]+'sn/v' in Z:
                Z[k[:-4]+'sn/v']=z*np.array([-1,1,1],'f4');Z[k[:-4]+'sn/t']=Z[k[:-1]+'t'][:,::-1].copy()
        np.savez(f'{D}/{o}',**Z);return s,sorted(e)[-6:]
    if len(sys.argv)>4:JOB=[(sys.argv[4],sys.argv[5])]
    from concurrent.futures import ThreadPoolExecutor as X
    with X(4) as ex:
        for r in ex.map(fait,JOB):print(*r,flush=True)
    if len(sys.argv)>4:sys.exit()
    R=json.load(open('/tmp/web/p/reliefs.json'))
    for b,L in R.items():
        if b+'/v' not in B.files or np.array_equal(A[b+'/v'],B[b+'/v']):continue
        a,z=A[b+'/v'],B[b+'/v'];TA,TB=K(a),K(z)
        for x in L:
            if 'p' in x:
                q=np.array(x['p'],float).reshape(-1,4);da=TA.query(q[:,:3])[0];db,j=TB.query(q[:,:3]);m=(da<1.5)&(db>.3);q[m,:3]=z[j[m]];x['p']=q.round(1).ravel().tolist()
    json.dump(R,open(D+'/reliefs.json','w'),ensure_ascii=False)
