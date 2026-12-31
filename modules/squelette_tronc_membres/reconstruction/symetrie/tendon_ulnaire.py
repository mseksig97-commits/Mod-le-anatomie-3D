import numpy as np
from scipy.spatial import cKDTree as K
from scipy.ndimage import gaussian_filter1d as gf
from champ import scene
import open3d as o3d
O=np.load('/tmp/ep/lisse.npz');R=np.load('ecu.npy');P=np.c_[R[:,1:],R[:,0]];P=P[P[:,2]<-694];r=1.8
f=O['os_metacarpi_5_dx/v'].astype(float);j=K(f).query(P[-1])[1];P=np.r_[P,[f[j]]]
from scipy.interpolate import interp1d
s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];P=interp1d(s,P,axis=0)(np.arange(0,s[-1],3.));e=P[-1].copy()
S=[(b,scene([(O[b+'/v'],O[b+'/t'])])) for b in('ulna_dx','radius_dx','os_triquetrum_dx','os_hamatum_dx')]
for _ in range(25):
    for b,q in S:
        t=o3d.core.Tensor(P.astype('f4'));d=q.compute_signed_distance(t).numpy();c=q.compute_closest_points(t)['points'].numpy();n=(P-c)*np.sign(d)[:,None];n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9;P+=n*np.clip(r+.4-d,0,1.5)[:,None]
    P=gf(P,.8,axis=0,mode='nearest');P[-1]=e
for b,q in S:print(b,q.compute_signed_distance(o3d.core.Tensor(P.astype('f4'))).numpy().min().round(2))
np.save('ecu_l.npy',np.c_[P,np.full(len(P),r)]);print(len(P),P[0].round(),P[-1].round())
