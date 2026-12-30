"""Remet au contact de l'os les attaches raccourcies par le lissage : les points d'attache d'avant tirent l'extrémité la plus proche. rattacher.py <avant.npz> <finis.npz>"""
import sys,json,numpy as np,open3d as o3d
from concurrent.futures import ProcessPoolExecutor
from champ import scene
from scipy.spatial import cKDTree as K
O=dict(np.load('/tmp/ep/lisse.npz'));B={k[:-2]:O[k] for k in O if k.endswith('/v') and 'dens_' not in k};KB={};A=dict(np.load(sys.argv[1]));F=dict(np.load(sys.argv[2]));J=json.load(open(sys.argv[2][:-4]+'.json'))
def dist(b,p):
    """distance à l'os, 9 au-delà de sa boîte"""
    if b not in KB:KB[b]=scene([(B[b],O[b+'/t'])])
    d=np.full(len(p),9.);j=((p>B[b].min(0)-3)&(p<B[b].max(0)+3)).all(1)
    if j.any():d[j]=KB[b].compute_distance(o3d.core.Tensor(p[j].astype('f4'))).numpy()
    return d
def un(n):
    a=A[n+'/v'].astype(float);v=F[n+'/v'].astype(float);L=[];bs=[]
    for b,q in B.items():
        if (q.min(0)<a.max(0)+2).all() and (q.max(0)>a.min(0)-2).all():
            m=dist(b,a)<1.2
            if m.sum()>=12:p=a[m];bs.append((b,p[::max(1,len(p)//400)],m.mean()))
    for r in range(3):
        kv=K(v);P=[];U=[]
        for b,p,part in bs:
            if (dist(b,v)<1.15).sum()>=max(4,.05*part*len(v)):continue
            d,i=kv.query(p);g=d<25
            if not g.any():continue
            P.append(v[i[g]]);U.append((p[g]-v[i[g]])*1.02);L.append((b,round(float(np.median(d[g])),1)))
        if not P:break
        P=np.concatenate(P);U=np.concatenate(U);T=K(P);dm=np.linalg.norm(U,axis=1).max();s=max(3.,.6*dm);d,i=T.query(v,k=min(24,len(P)));d=d.reshape(len(v),-1);i=i.reshape(len(v),-1);d0=d[:,:1];w=np.exp(-((d-d0)/2.5)**2);u=(U[i]*w[...,None]).sum(1)/w.sum(1,keepdims=True);x=np.clip(1-d0/(3*s),0,1);v=v+u*(x*x*(3-2*x))
    return n,v.astype('f4'),L
if __name__=='__main__':
    N=0;A=dict(A)
    with ProcessPoolExecutor(4) as X:
        for n,v,L in X.map(un,[k[:-2] for k in F if k.endswith('/v')],chunksize=4):
            if L:N+=1;F[n+'/v']=v;q=v[F[n+'/t']].astype(float);J[n]=round(abs(float(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))))/6000,1);n.endswith('_dx') and print(n[10:],[(x[0][:16],x[1]) for x in L[:4]])
    np.savez(sys.argv[2],**F);json.dump(J,open(sys.argv[2][:-4]+'.json','w'),indent=0);print(N,'muscles repris')
