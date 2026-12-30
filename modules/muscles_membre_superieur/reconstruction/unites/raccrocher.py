"""Contacts muscle et os perdus : les points d'attache d'avant tirent la surface la plus proche. raccrocher.py <avant.npz> <teintes.npz> <entrée.npz> <sortie.npz>
Ne traite que les attaches décrites ; un contact fortuit (masséter et dents, fléchisseur profond et triquétrum, scalène et T1) n'est pas rétabli."""
import sys,re,numpy as np,open3d as o3d
from scipy.spatial import cKDTree as K
from champ import scene
O=dict(np.load('/tmp/ep/lisse.npz'));A=np.load(sys.argv[1]);F=dict(np.load(sys.argv[3]))
L=[('flexor_digitorum_brevis','phalanx_media'),('flexor_pollicis_brevis','phalanx_proximalis_man'),('abductor_pollicis_brevis','phalanx_proximalis_man'),('obliquus_externus_abdominis','costa_12'),('splenius_capitis_et_cervicis','occipitale'),]
def D(b,p):return scene([(O[b+'/v'],O[b+'/t'])]).compute_distance(o3d.core.Tensor(p.astype('f4'))).numpy()
for c in('dx','sn'):
    for m,b0 in L:
        n=f'musculus_{m}_{c}'
        if n+'/v' not in F or n+'/v' not in A.files:print('absent',n);continue
        a=A[n+'/v'].astype(float);v=F[n+'/v'].astype(float)
        for b in [k[:-2] for k in O if k.endswith('/v') and b0 in k]:
            q=O[b+'/v']
            if not((q.min(0)<a.max(0)+2).all() and (q.max(0)>a.min(0)-2).all()):continue
            p=a[D(b,a)<1.2];n0=(D(b,v)<1.2).sum()
            if len(p)<9:continue
            s=''
            if n0<.35*len(p):
                q=p[::max(1,len(p)//300)]
                for r in range(4):
                    d,i=K(v).query(q);g=d<30;P=v[i[g]];U=(q[g]-P)
                    if not len(P):break
                    s=max(4.,.7*np.linalg.norm(U,axis=1).max());T=K(P);e,i=T.query(v,k=min(24,len(P)));e=e.reshape(len(v),-1);i=i.reshape(len(v),-1);w=np.exp(-((e-e[:,:1])/2.5)**2);u=(U[i]*w[...,None]).sum(1)/w.sum(1,keepdims=True);x=np.clip(1-e[:,:1]/(3*s),0,1);v=v+u*x*x*(3-2*x)
                    s=round(float(np.median(d)),1)
                sc=scene([(O[b+'/v'],O[b+'/t'])])
                for r in range(3):                                      # la face tournée vers l'os vient l'épouser
                    j=np.flatnonzero(K(p).query(v,distance_upper_bound=4.)[0]<4)
                    if len(j):cc=sc.compute_closest_points(o3d.core.Tensor(v[j].astype('f4')))['points'].numpy()-v[j];h=np.linalg.norm(cc,axis=1,keepdims=True);v[j]+=cc*np.clip(1-.4/(h+1e-6),0,1)*np.clip(2.4-h,0,1)*.6
            print(n[9:],b,'avant',len(p),'perdu à',n0,'repris',(D(b,v)<1.2).sum(),s,flush=True)
        F[n+'/v']=v.astype('f4')
np.savez(sys.argv[4],**F)
