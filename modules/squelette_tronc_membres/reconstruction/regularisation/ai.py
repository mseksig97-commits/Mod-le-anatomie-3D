import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np,open3d as o3d
from champ import scene
from concurrent.futures import ThreadPoolExecutor as X
def ai(v,t):
    es=np.sort(np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]],1);u=np.unique(es,axis=0);s=scene([(v,t)]);a,b=v[u[:,0]],v[u[:,1]];l=np.linalg.norm(b-a,axis=1,keepdims=True)+1e-9;r=s.list_intersections(o3d.core.Tensor(np.concatenate([a,(b-a)/l],1).astype('f4')));ri,pi,th=r['ray_ids'].numpy(),r['primitive_ids'].numpy(),r['t_hit'].numpy();k=(th>1e-3)&(th<l[ri,0]-1e-3);ri,pi=ri[k],pi[k];tr=t[pi];return len(np.unique(pi[~((tr==u[ri,0:1])|(tr==u[ri,1:2])).any(1)]))
if __name__=='__main__':
    F=[np.load(f) for f in sys.argv[1:]];N=[k[:-2] for k in F[0].files if k.endswith('_dx/v')]
    with X(4) as e:R=list(e.map(lambda n:[ai(f[n+'/v'],f[n+'/t']) for f in F],N))
    print(np.array(R).sum(0));print([(n[8:],r) for n,r in zip(N,R) if max(r)>min(r)+2])
