"""Écarte les ménisques et les disques des os voisins : 0,1 mm de jeu au moins, là où ils s'y enfonçaient. Produit /tmp/m6/maillages.npz."""
import sys;sys.path[:0]=['/tmp/men','/tmp/lg']
import numpy as np
from scipy.spatial import cKDTree
from recal import normales
Z=np.load('/tmp/ep/lisse.npz');O={}
def surf(n):
    v=Z[n+'/v'].astype(float);t=Z[n+'/t'];a=v[t];c=a.mean(1);w=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0])
    if np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()<0:w=-w
    return c,w/np.maximum(np.linalg.norm(w,axis=1,keepdims=True),1e-9)
def sd(v,S):
    d,i=cKDTree(S[0]).query(v,k=6);s=np.einsum('ijk,ijk->ij',v[:,None]-S[0][i],S[1][i]);return np.median(s,1),S[1][i].mean(1)
M=np.load('/tmp/men/meniscus.npz');vol=lambda v,t:abs(np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()/6)
for n in sorted({k[:-2] for k in M.files}):
    v,t=M[n+'/v'].astype(float),M[n+'/t'];c=n[-2:];v0=v.copy()
    B=[surf(f'{b}_{c}') for b in('femur','tibia')];av=[sd(v,s)[0] for s in B]
    for _ in range(12):
        for s in B:
            d,nn=sd(v,s);k=(d<.1)&(d>-4);v[k]+=((.12-d[k])[:,None]*nn[k])*.8
    ap=[sd(v,s)[0] for s in B];print(n,'avant',[(round((a<0).mean()*100,1),round(a.min(),2)) for a in av],'apres',[(round((a<0).mean()*100,1),round(a.min(),2)) for a in ap],'vol',round(vol(v0,t)),round(vol(v,t)),'depl max',np.linalg.norm(v-v0,axis=1).max().round(2))
    O[n+'/v'],O[n+'/t'],O[n+'/comble']=v.astype('f4'),t.astype('i4'),np.zeros(len(v),bool)
D=np.load('/tmp/men/disques.npz')
for k in D.files:O[k]=D[k]
for k in D.files:
    if k.endswith('/v'):O[k[:-1]+'comble']=np.zeros(len(D[k]),bool)
np.savez('/tmp/m6/maillages.npz',**O);print(len(O)//3)
