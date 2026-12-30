"""Retire les miettes et repousse hors des os les points de muscle qui y sont entrés. sortir.py <finis.npz>"""
import sys,json,os,numpy as np,open3d as o3d
from concurrent.futures import ProcessPoolExecutor
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
from scipy.spatial import cKDTree as K
from champ import scene
O=dict(np.load('/tmp/ep/lisse.npz'));F=dict(np.load(sys.argv[1]));BO=[k[:-2] for k in O if k.endswith('/v') and 'alveolaris' not in k]
def comp(v,t):return cc(coo_matrix((np.ones(3*len(t)),(t.ravel(),np.roll(t,1,1).ravel())),shape=(len(v),)*2),False)
def un(n):
    v,t=F[n+'/v'].astype(float),F[n+'/t'];q=np.load(f'q/{n}.npz');nq=comp(q['v'],q['t'])[0];c,l=comp(v,t);R={}
    if c>nq:
        s=np.bincount(l);g=np.flatnonzero((s>=.03*len(v))|(np.bincount(l,F[n+'/T'])/s>.4));k=np.isin(l,g);j=np.cumsum(k)-1;t=j[t[k[t[:,0]]]];v=v[k];R={a:F[f'{n}/{a}'][k] for a in 'Tp'}
    B=[(O[b+'/v'],O[b+'/t']) for b in BO if (O[b+'/v'].max(0)>v.min(0)-1).all() and (O[b+'/v'].min(0)<v.max(0)+1).all()];S=[scene([b]) for b in B];m0=0;m=0
    for r in range(5):
        D=np.zeros_like(v);e=np.zeros(len(v))
        for (a,b),s in zip(B,S):
            j=np.flatnonzero(((v>a.min(0))&(v<a.max(0))).all(1))
            if not len(j):continue
            o=s.compute_occupancy(o3d.core.Tensor(v[j].astype('f4')),nsamples=3).numpy()>.5;j=j[o]
            if not len(j):continue
            d=s.compute_closest_points(o3d.core.Tensor(v[j].astype('f4')))['points'].numpy()-v[j];h=np.linalg.norm(d,axis=1);g=(h>e[j])&(h>.25);D[j[g]]=d[g];e[j[g]]=h[g]
        m=e.max();m0=m if r==0 else m0;bad=e>0
        if m<.4:break
        T=K(v[bad]);d,i=T.query(v,k=min(12,bad.sum()),distance_upper_bound=8);d=d.reshape(len(v),-1);i=np.where(np.isfinite(d),i.reshape(len(v),-1),0);w=np.where(np.isfinite(d),np.exp(-(np.where(np.isfinite(d),d,0)/2.)**2),0);u=(D[bad][i]*w[...,None]).sum(1)/(w.sum(1,keepdims=True)+.1);u[bad]=.5*u[bad]+.5*D[bad];v=v+u
    R.update(v=v.astype('f4'),t=t.astype('i4'));return n,R,c,nq,m0,m
if __name__=='__main__':
    J=json.load(open(sys.argv[1][:-4]+'.json'));L=[]
    with ProcessPoolExecutor(4) as X:
        for n,R,c,nq,m0,m in X.map(un,[k[:-2] for k in F if k.endswith('/v')],chunksize=3):
            for a in R:F[f'{n}/{a}']=R[a]
            q=R['v'][R['t']].astype(float);J[n]=round(abs(float(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))))/6000,1);L.append((m,m0,n))
    np.savez(sys.argv[1],**F);json.dump(J,open(sys.argv[1][:-4]+'.json','w'),indent=0);L.sort(reverse=True);print('reste',[(round(a,1),round(b,1),n[9:]) for a,b,n in L[:12]])
