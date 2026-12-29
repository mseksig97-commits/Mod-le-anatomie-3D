"""Sépare du fémur gauche un petit nodule dense voisin, soudé à tort par le lissage.

Au scanner : 3 mm environ, jusqu'à 536 UH, derrière le condyle latéral, sans contact osseux. La surface du condyle
sous le nodule est remplacée par une quadrique ajustée sur la couronne voisine. usage : nodule_femur.py <maillages.npz>
"""
import sys,numpy as np
p=sys.argv[1];z=dict(np.load(p));v=z['femur_sn/v'].astype(float);q=v[:,[0,2]]-[91,-1258.5];r=np.linalg.norm(q,axis=1);d=(v[:,1]>20)
f=lambda q:np.stack([np.ones(len(q)),q[:,0],q[:,1],q[:,0]**2,q[:,0]*q[:,1],q[:,1]**2],1)
c=d&(r>4.5)&(r<7.5);k=np.linalg.lstsq(f(q[c]),v[c,1],rcond=None)[0];e=v[c,1]-f(q[c])@k;print('couronne',c.sum(),'écart type',e.std().round(2))
i=d&(r<=5);y=f(q[i])@k;w=np.clip((5-r[i])/1.5,0,1);dy=(y-v[i,1])*w;print('déplacés',i.sum(),'max',np.abs(dy).max().round(2));v[i,1]+=dy
z['femur_sn/v']=v.astype(z['femur_sn/v'].dtype);np.savez(p,**z)
