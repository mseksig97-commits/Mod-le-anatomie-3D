"""Ligne blanche tendue entre les deux aponévroses ; pièces reportées à gauche ramenées hors des os. retouches.py <corps.npz>"""
import bpy,sys,numpy as np
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree as B
from scipy.ndimage import gaussian_filter1d as gf
from scipy.spatial import cKDTree as K
C=dict(np.load(sys.argv[1]));a=C['musculus_obliquus_externus_abdominis_dx/v'];b=C['musculus_obliquus_externus_abdominis_sn/v']
def bord(v,sg):
    Z=np.arange(-888,-522,2.);P=[]
    for z in Z:
        q=v[(np.abs(v[:,2]-z)<2.5)&(v[:,1]<-55)];q=q[np.argsort(-sg*q[:,0])[:12]];P.append(q.mean(0) if len(q) else [np.nan]*3)
    P=np.array(P);o=np.isfinite(P[:,0]);P=np.stack([np.interp(Z,Z[o],P[o,i]) for i in(0,1)],1);return Z,gf(P,3,axis=0)
Z,A=bord(a,1);_,D=bord(b,-1);print('largeur mm',np.round(np.percentile(D[:,0]-A[:,0],[0,50,100]),1))
A=A.copy();D=D.copy();A[:,0]-=1.;D[:,0]+=1.;m=24;w=np.linspace(0,1,m);g=A[:,None]*(1-w[None,:,None])+D[:,None]*w[None,:,None];e=.75
F=np.concatenate([np.concatenate([g[...,:1],g[...,1:]-e,np.broadcast_to(Z[:,None,None],(*g.shape[:2],1))],2),np.concatenate([g[...,:1],g[...,1:]+e,np.broadcast_to(Z[:,None,None],(*g.shape[:2],1))],2)[:,::-1]],1)
n,k=F.shape[:2];v=F.reshape(-1,3);t=[]
i=np.arange(n-1)[:,None]*k;j=np.arange(k)[None];p0=i+j;p1=i+(j+1)%k;t=[np.stack([p0,p1,p1+k],-1).reshape(-1,3),np.stack([p0,p1+k,p0+k],-1).reshape(-1,3)]
for r,s in((0,1),(n-1,-1)):
    q=np.array([[x,k-2-x,x+1] for x in range(m-1)]+[[x,k-1-x,k-2-x] for x in range(m-1)])+r*k;t.append(q[:,::s])
t=np.concatenate(t);ee=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);assert (np.unique(ee,axis=0,return_counts=True)[1]==2).all()
C['linea_alba/v']=v.astype('f4');C['linea_alba/t']=t.astype('i4')
O=np.load('/tmp/ep/lisse.npz');BO=[]
for x in O.files:
    if x.endswith('/v'):BO.append((O[x].min(0),O[x].max(0),B.FromPolygons(O[x].astype(float).tolist(),O[x[:-1]+'t'].tolist())))
N=0
for x in[x for x in C if x.endswith('_sn/v') and x[:-1]+'T' not in C]:
    v=C[x].astype(float);v0=v.copy()
    for passe in range(3):
        D_=np.zeros_like(v);bad=np.zeros(len(v),bool)
        for lo,hi,T in BO:
            for i in np.flatnonzero(((v>lo)&(v<hi)).all(1)):
                y=V(v[i]);h=T.find_nearest(y)
                if h[3]<.05 and passe:continue
                c=0
                for d in((.31,.52,.79),(-.7,.1,.7),(.2,-.95,.24)):
                    d=V(d).normalized();z=y;u=0
                    while u<60:
                        r=T.ray_cast(z,d)
                        if r[0] is None:break
                        z=r[0]+d*1e-3;u+=1
                    c+=u%2
                if c>=2:D_[i]=np.array(h[0]-y)*(1+.15/max(h[3],.05));bad[i]=1
        if not bad.any():break
        v+=D_;N+=bad.sum()
        # le voisinage suit, pour ne pas laisser de marche
        q=K(v0[bad]);d,i=q.query(v0,distance_upper_bound=6);o=np.isfinite(d)&~bad;v[o]+=D_[bad][i[o]]*np.exp(-(d[o]/2.5)**2)[:,None]
    C[x]=v.astype('f4')
    if np.abs(v-v0).max()>1:print(x,'déplacé de',round(float(np.linalg.norm(v-v0,axis=1).max()),1))
for x in C:
    if x.endswith('/t'):C[x]=C[x].astype('i4')
np.savez(sys.argv[1],**C);print('points sortis des os',N)
