"""Remplace fémurs et os coxaux par leur version corrigée ; la marque « comblé » suit le sommet d'origine le plus proche."""
import numpy as np
from scipy.spatial import cKDTree
A=np.load('/tmp/ep/lisse-avant-hanches.npz');H=np.load('/tmp/cp/lisse_h.npz');B=['femur_dx','femur_sn','os_coxae_dx','os_coxae_sn']
vol=lambda v,t:abs(np.einsum('ij,ij->',v[t[:,0]].astype(float),np.cross(v[t[:,1]].astype(float),v[t[:,2]])))/6000
N={}
for b in B:
    va,vh=A[b+'/v'],H[b+'/v'];d,i=cKDTree(va).query(vh,workers=4);ca=A[b+'/comble'] if b+'/comble' in A.files else np.load('/tmp/m2/maillages.npz')[b+'/comble']
    N[b+'/v'],N[b+'/t'],N[b+'/comble']=vh,H[b+'/t'],ca[i]&(d<1)
    P=vh[::20].astype(float);P=P-P.mean(0);w=np.linalg.svd(P,full_matrices=False)[2];
    from scipy.spatial import ConvexHull
    q=vh[ConvexHull(vh).vertices];L=max(np.linalg.norm(q-x,axis=1).max() for x in q)
    print(b,'volume %.1f -> %.1f cm3'%(vol(va,A[b+'/t']),vol(vh,H[b+'/t'])),'longueur max %.1f'%L,'deplacement p95 %.2f max %.1f'%(np.percentile(d,95),d.max()),'comble',ca.sum(),N[b+'/comble'].sum())
for src,dst in(('/tmp/ep/lisse-avant-hanches.npz','/tmp/ep/lisse.npz'),('/tmp/m2/maillages.npz','/tmp/m2/maillages.npz')):
    Z=dict(np.load(src));Z.update({k:v for k,v in N.items() if k in Z});np.savez(dst,**Z);print(dst,len(Z)//3)
import pickle
O=pickle.load(open('/tmp/cp/c.pkl','rb'));import os;os.makedirs('/tmp/m8',exist_ok=True);D={}
for n,o in O.items():D[n+'/v']=o['v'].astype('f4');D[n+'/t']=o['t'].astype('i4');D[n+'/comble']=np.zeros(len(o['v']),bool)
np.savez('/tmp/m8/maillages.npz',**D);print({n:[k for k in o] for n,o in list(O.items())[:2]})
for n,o in O.items():
    e=np.sort(np.concatenate([o['t'][:,[0,1]],o['t'][:,[1,2]],o['t'][:,[2,0]]]),1);print(n,len(o['t']),'aretes anormales',(np.unique(e,axis=0,return_counts=True)[1]!=2).sum(),{k:np.round(o[k],1) for k in o if np.isscalar(o[k])})
