"""Remet les morceaux de tendon coupés pendant l'agrandissement : la partie perdue du maillage d'avant est réunie au muscle par union de solides.
restituer.py <avant.npz> <epais.npz> <finis.npz> <sortie.npz (muscles repris seulement)>"""
import sys,numpy as np,manifold3d as M
from scipy.spatial import cKDTree as K
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
A,E,F=[np.load(x) for x in sys.argv[1:4]];R={}
def S(v,t):return M.Manifold(M.Mesh(np.asarray(v,'f4'),np.asarray(t,'u4')))
def boite(lo,hi):return M.Manifold.cube(tuple(np.asarray(hi,float)-lo)).translate(tuple(np.asarray(lo,float)))
L=[(f'musculus_{n}_{c}',e) for n,e in(('abductor_pollicis_longus_et_extensor_pollicis_brevis',20),('extensor_hallucis_longus',20),('biceps_brachii',12.5),('latissimus_dorsi',20),('flexor_carpi_radialis',18),('gluteus_minimus',14),('quadratus_femoris',14),('splenius_capitis_et_cervicis',10.5),('flexor_digitorum_brevis',0)) for c in('dx','sn')]
for n,ec in L:
    a,ta=A[n+'/v'],A[n+'/t'];g=E if 'splenius' in n or 'brevis' in n and 'digit' in n else F;b,tb=g[n+'/v'],g[n+'/t'];sa,sb=S(a,ta),S(b,tb);P=[]
    if ec==0:
        y=-2 if n.endswith('dx') else -14;big=lambda y0,y1:boite([-400,y0,-1900],[400,y1,-1500]);sb=sb^big(y-7,400);P=[sa^big(-400,y+6)]
    else:
        d=K(b).query(a)[0];m=(d>4.5)&(A[n+'/T']>.5);e=ta[m[ta].all(1)];_,l=cc(coo_matrix((np.ones(3*len(e)),(e.ravel(),np.roll(e,1,1).ravel())),shape=(len(a),)*2),False)
        for i in np.flatnonzero(np.bincount(l)>25):
            if d[l==i].max()>=ec:x=a[l==i];P.append(sa^boite(x.min(0)-(30 if 'biceps' in n else 7),x.max(0)+(12 if 'biceps' in n else np.array([25,25,90]) if 'hallucis_longus' in n else 7)))
    if not P:continue
    u=sb
    for p in P:u=u+p
    D=u.decompose();D.sort(key=lambda x:-x.volume());k=[x for x in D if x.volume()>25];o=k[0]
    for x in k[1:]:o=o+x
    q=o.to_mesh();v=np.asarray(q.vert_properties)[:,:3].astype('f4');t=np.asarray(q.tri_verts).astype('i4')
    d1,i1=K(b).query(v);d2,i2=K(a).query(v);w=(d1<=d2)
    for h in 'Tp':x=g[f'{n}/{h}'][i1].copy();x[~w]=A[f'{n}/{h}'][i2[~w]];R[f'{n}/{h}']=x
    R[n+'/v']=v;R[n+'/t']=t;print(n[9:],str(sa.status())[-8:],str(sb.status())[-8:],'morceaux repris',len(P),'| volume',round(sb.volume()/1000,1),'->',round(o.volume()/1000,1),'| pièces',[round(x.volume()) for x in D[:5]],flush=True)
np.savez(sys.argv[4],**R)
