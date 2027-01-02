import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np,igl,open3d as o3d
from coiffe import sc,T,dehors
R=np.load(sys.argv[1] if len(sys.argv)>1 else 'coiffe.npz');O=np.load('/tmp/ep/lisse.npz');F=np.load('/tmp/mu/finis.npz');G=dict(R)
if len(sys.argv)>2 and sys.argv[2]!='-':G.update(np.load(sys.argv[2]))
R=type('Z',(dict,),{'files':property(lambda s:list(s))})(G)
mm=[k[:-2] for k in R.files if k.endswith('/v')];nb=lambda v,w:((w.max(0)>v.min(0)-1)&(w.min(0)<v.max(0)+1)).all()
for m in mm:
    v,t=R[m+'/v'],R[m+'/t'].astype(int);g=o3d.geometry.TriangleMesh(o3d.utility.Vector3dVector(v),o3d.utility.Vector3iVector(t));si=np.asarray(g.get_self_intersecting_triangles())
    e=np.sort(np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]],1);_,c=np.unique(e,axis=0,return_counts=True)
    print(m,'faces',len(t),'arêtes≠2',int((c!=2).sum()),'auto-inters.',len(si),'vol %.1f'%(np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()/6000))
    P=[]
    for Z,src in((O,O.files),(F,F.files),(R,R.files)):
        for k in src:
            if not k.endswith('_dx/v') or k[:-2]==m or (Z is F and k in R.files):continue
            w=Z[k]
            if not nb(v,w) or (Z is F):continue
            f=Z[k[:-2]+'/t'].astype(int);d=dehors(w,f,v);q=-d.min();d2=dehors(v,t,w);q=max(q,-d2.min())
            if q>.3:P.append((k[:-5],round(float(q),1)))
    print('   pénétrations > 0,3 mm',sorted(P,key=lambda x:-x[1]))
    for b in('scapula_dx','humerus_dx','radius_dx','ulna_dx'):
        w,f=O[b+'/v'],O[b+'/t'].astype(int);
        if not nb(v,w):continue
        d=sc([(v,t)]).compute_distance(T(w.astype('f4'))).numpy();a=igl.doublearea(w,f)/2;s=a[(d[f]<1.).all(1)].sum()/100;c=w[d<1.];print('   contact',b,'%.1f cm²'%s,(np.ptp(c,axis=0).round(),c.mean(0).round()) if len(c) else '')
