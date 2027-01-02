"""Plis de l'avant du coude et de l'avant-bras après l'extension : lissage local, volume gardé, points contre l'os tenus. pli_coude.py <finis.npz> : côté droit"""
import sys,numpy as np
sys.path[:0]=['/tmp/sy']
from scipy.spatial import cKDTree as K
import os;os.chdir('/tmp/sy');from suivre_sym import lisseur;os.chdir('/tmp/mu')
F=dict(np.load(sys.argv[1]));O=np.load('/tmp/ep/lisse.npz');B=K(np.concatenate([O[k][::3] for k in O.files if k.endswith('_dx/v') and k.split('_')[0] in('humerus','ulna','radius','os','phalanx')]));u=O['ulna_dx/v'];e=u[u[:,2].argmax()]
vol=lambda v,t:abs(float(np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]]))))/6
for m,r,n in(('biceps_brachii',85,60),('brachialis',70,30),('flexor_carpi_radialis',260,40),('flexor_digitorum_superficialis',150,40),('pronator_teres',120,40),('palmaris_longus',150,20),('brachioradialis',90,30),('flexor_carpi_ulnaris',120,25),('extensor_carpi_radialis_longus',90,25)):
    k=f'musculus_{m}_dx'
    if k+'/v' not in F:print('absent',m);continue
    v,t=F[k+'/v'].astype(float),F[k+'/t'];v0=v.copy();W=lisseur(t,len(v));d=np.linalg.norm(v-e,axis=1);w=np.clip((r-d)/25,0,1)*np.clip((B.query(v)[0]-.8)/3,0,1)
    for _ in range(3):w=W@w
    T=1-F[k+'/T'].astype(float);fin=np.clip(T*1.2+.25,0,1);w=(w*fin)[:,None];V0=vol(v,t)
    for _ in range(n):v=v+w*.6*(W@v-v);v=v-w*.62*(W@v-v)*.92
    N=np.zeros(v.shape);c=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])/2;[np.add.at(N,t[:,i],c/3) for i in range(3)];a=np.linalg.norm(N,axis=1);N/=a[:,None]+1e-12;s=np.sign(np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])));v+=s*N*w*(V0-vol(v,t))/max((a*w[:,0]).sum(),1.);F[k+'/v']=v.astype('f4');print(m,'déplacé de',round(float(np.linalg.norm(v-v0,axis=1).max()),1),'volume',round(vol(v,t)/V0,3))
np.savez(sys.argv[1],**F)
