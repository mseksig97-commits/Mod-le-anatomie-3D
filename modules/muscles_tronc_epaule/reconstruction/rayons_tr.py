"""Points des pièces situés dans un os, par lancer de rayons (3 directions, majorité)."""
import numpy as np,bpy
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree as B
from concurrent.futures import ProcessPoolExecutor as X
b=np.load('/tmp/ep/lisse.npz');os_=[k[:-2] for k in b.files if k.endswith('/v')]
q=np.load('a12/maillages.npz');A=set()
Z={k:q[k] for k in q.files if k.endswith('/v') and any(s in k for s in ('trapez','levator_sc','rhombo','serratus','latissimus','pectoralis','subclav','teres_major','thoracolumb'))};O={k:(b[k+'/v'].astype(float),b[k+'/t']) for k in os_}
def f(o):
    v,t=O[o];T=B.FromPolygons(v.tolist(),t.tolist());r=[];lo,hi=v.min(0),v.max(0)
    for k,p in Z.items():
        p=p.astype(float);p=p[((p>lo)&(p<hi)).all(1)]
        if len(p)<5:continue
        n=0;m=0
        for x in p[::3]:
            x=V(x);d=T.find_nearest(x)[3]
            if d<1 or d<m:continue
            c=0
            for D in((.31,.52,.79),(-.7,.1,.7),(.2,-.95,.24)):
                D=V(D).normalized();y=x;j=0
                while j<60:
                    h=T.ray_cast(y,D)
                    if h[0] is None:break
                    y=h[0]+D*1e-3;j+=1
                c+=j%2
            if c>=2:n+=1;m=d
        if m>1:r.append((round(m,1),n*3,k[:-2],o,k in A))
    return r
if __name__=='__main__':
    with X(8) as e:
        for r in sorted(sum(e.map(f,os_),[]),reverse=True):print(*r)
