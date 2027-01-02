import numpy as np,open3d as o3d
from scipy.sparse import coo_matrix
from champ import scene
T3=lambda a:o3d.core.Tensor(np.asarray(a,"f4"))
def croise(v,t):
    """points des faces nulles ou traversées par une arête de la même pièce"""
    e=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);u=np.unique(np.sort(e,1),axis=0);a,b=v[u[:,0]],v[u[:,1]];l=np.linalg.norm(b-a,axis=1);r=scene([(v,t)]).list_intersections(T3(np.concatenate([a,(b-a)/(l[:,None]+1e-9)],1)))
    i,p,h=r['ray_ids'].numpy().astype(int),r['primitive_ids'].numpy().astype(int),r['t_hit'].numpy();g=(h>1e-4)&(h<l[i]-1e-4)&~((t[p]==u[i,:1])|(t[p]==u[i,1:])).any(1)
    q=v[t];z=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)<4e-6;return np.unique(np.r_[t[p[g]].ravel(),u[i[g]].ravel(),t[z].ravel()]),len(np.unique(p[g]))
def reparer(v,t,tours=12):
    n=len(v);i=np.r_[t[:,0],t[:,1],t[:,2]];j=np.r_[t[:,1],t[:,2],t[:,0]];A=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(n,n)).tocsr();A.data[:]=1;g=np.asarray(A.sum(1));v0=v;v=v.copy();k0=None
    for r in range(tours):
        b,k=croise(v,t);k0=k if k0 is None else k0
        if not len(b):break
        m=np.zeros(n);m[b]=1
        for _ in range(2+r//3):m=np.maximum(m,(A@m>0))
        s=np.flatnonzero(m);B=A[s]
        for _ in range(4+2*r):
            v[s]=.4*v[s]+.6*(B@v)/g[s];d=v[s]-v0[s];l=np.linalg.norm(d,axis=1,keepdims=True);v[s]=v0[s]+d*np.minimum(1,.8/(l+1e-9))      # 0,8 mm au plus : un tendon mince ne s'efface pas
    return v,k0,k
