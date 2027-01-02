"""Axe des tendons fins, déplacé avec eux, pour que l'écart entre voisins ne les coupe pas. ames.py"""
import glob,os,numpy as np,json
from scipy import ndimage as nd
from scipy.spatial import cKDTree as K
z=np.load('champ_u.npz');u=z['u'].astype('f4');LO=z['lo'];S=float(z['s']);L=[]
for f in sorted(glob.glob('q/*.npz')):
    q=np.load(f);n=os.path.basename(f)
    if 'ame' not in q.files or not len(q['ame']):continue
    a=q['ame'].astype(float);a=a+np.stack([nd.map_coordinates(u[...,i],((a-LO)/S).T,order=1,mode='nearest') for i in range(3)],1);v=np.load('m2/'+n)['v'].astype(float);T=K(v)
    for _ in range(3):
        d,i=T.query(a,k=60);r=np.maximum(d[:,:1]*1.0+2.5,2.5);w=(d<r)[...,None];c=(v[i]*w).sum(1)/np.maximum(w.sum(1),1);c=np.where(d[:,:1]<8,c,a);t=K(a).query(a,k=min(9,len(a)))[1];a=c[t].mean(1) if t.ndim>1 else c
    p=dict(np.load('q3/'+n));p['ame']=a.astype('f4');np.savez_compressed('q3/'+n,**p);L.append(n[:-4])
print(len(L));open('ames.txt','w').write('/('+'|'.join(L)+')\\.npz')
