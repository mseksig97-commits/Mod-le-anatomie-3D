"""Points des muscles situés dans un os (lancer de rayons, 3 directions, majorité), arêtes et symétrie des volumes. rayons_u.py <corps.npz> <corps.json>"""
import bpy,sys,json,numpy as np
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree as B
from concurrent.futures import ProcessPoolExecutor as X
b=np.load('/tmp/ep/lisse.npz');os_=[k[:-2] for k in b.files if k.endswith('/v')];q=np.load(sys.argv[1]);Z={k:q[k].astype(float) for k in q.files if k.endswith('/v')};O={k:(b[k+'/v'].astype(float),b[k+'/t']) for k in os_}
def f(o):
    v,t=O[o];T=B.FromPolygons(v.tolist(),t.tolist());r=[];lo,hi=v.min(0),v.max(0);rg=np.random.default_rng(0)
    for k,p in Z.items():
        p=p[((p>lo)&(p<hi)).all(1)]
        if len(p)<5:continue
        n=0;m=0;pas=max(1,len(p)//1500)
        for x in p[::pas]:
            x=V(x);d=T.find_nearest(x)[3]
            if d<.8:continue
            c=0
            for D in((.31,.52,.79),(-.7,.1,.7),(.2,-.95,.24)):
                D=V(D).normalized();y=x;j=0
                while j<60:
                    h=T.ray_cast(y,D)
                    if h[0] is None:break
                    y=h[0]+D*1e-3;j+=1
                c+=j%2
            if c>=2:n+=1;m=max(m,d)
        if m>1:r.append((round(m,1),round(100*n*pas/len(p),1),k[:-2],o))
    return r
if __name__=='__main__':
    bad=[]
    for k in q.files:
        if k.endswith('/t'):
            t=q[k];e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1).astype(np.int64);c=np.unique(e[:,0]*(1<<32)+e[:,1],return_counts=True)[1]
            if (c!=2).any():bad.append((k,int((c!=2).sum()),int((c==1).sum())))
    print('arêtes anormales',len(bad),bad[:12])
    J=json.load(open(sys.argv[2]));A=sorted(((J[k[:-3]+'_sn']/J[k]-1)*100,k,J[k],J[k[:-3]+'_sn']) for k in J if k.endswith('_dx') and k[:-3]+'_sn' in J)
    if A:print('écart gauche/droite %',np.round(np.percentile([a[0] for a in A],[0,10,50,90,100]),1),[(round(a[0]),*a[1:]) for a in A[:5]+A[-5:]])
    with X(4) as e:R=sorted(sum(e.map(f,os_),[]),reverse=True)
    print(len(Z),'pièces ;',len(R),'entrées de plus de 1 mm');[print(*r) for r in R[:40]]
