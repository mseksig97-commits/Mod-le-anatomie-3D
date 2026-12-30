"""Distance signée à un maillage fermé sur une grille fine, exacte près de la surface."""
import numpy as np,open3d as o3d
from scipy import ndimage as nd
def scene(L):
    s=o3d.t.geometry.RaycastingScene()
    for v,t in L:s.add_triangles(np.asarray(v,'f4'),np.asarray(t).astype('u4'))
    return s
def dist(s,q,ns=3):
    q=np.ascontiguousarray(q,'f4');d=np.empty(len(q),'f4')
    for j in range(0,len(q),500000):
        p=o3d.core.Tensor(q[j:j+500000]);d[j:j+500000]=np.where(s.compute_occupancy(p,nsamples=ns).numpy()>.5,1,-1)*s.compute_distance(p).numpy()
    return d
def champ(s,lo,n,H,b=4.5,k=5):
    """>0 dedans, borné à ±b"""
    n=np.asarray(n);m=np.ceil((n-1)/k).astype(int)+2;g=np.stack(np.meshgrid(*[lo[i]+np.arange(m[i])*k*H for i in range(3)],indexing='ij'),-1).reshape(-1,3);c=dist(s,g).reshape(m)
    F=nd.zoom(c,1,order=1);I=[np.arange(x)/k for x in n];F=np.empty(n,'f4');a=c
    for ax in range(3):
        i=I[ax].astype(int);w=(I[ax]-i).reshape([-1 if j==ax else 1 for j in range(3)]);a=np.take(a,i,ax)*(1-w)+np.take(a,i+1,ax)*w
    F=a.astype('f4');q=np.argwhere(np.abs(F)<b+k*H);F[tuple(q.T)]=dist(s,q*H+lo);return F.clip(-b,b)
