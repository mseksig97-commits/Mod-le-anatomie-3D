"""Recalage rigide du fémur et du tibia (scanner) sur les cryosections du genou."""
import numpy as np,sys
from PIL import Image
from scipy import ndimage as nd
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro
N0=2200
def charge():
    V=np.stack([np.asarray(Image.open(f'/tmp/men/{n}{c}.png').crop((600,200,1450,680)).convert('RGB')) for n in range(N0,2290) for c in 'abc']);np.save('/tmp/men/w.npy',V)
def cartes():
    I=np.load('/tmp/men/w.npy',mmap_mode='r')
    for s in(4,2,1):
        H=0
        for k in range(3):
            a=nd.gaussian_filter(I[...,k].astype('f4'),s);G=np.zeros_like(a)
            for x in range(3):G+=np.gradient(a,axis=x)**2
            H=H+np.sqrt(G);del a,G
        np.save(f'/tmp/men/F{s}.npy',np.minimum(H/3,np.percentile(H[::3,::3,::3]/3,99.5)).astype('f4'))
def pix(p):  # mm du modele -> indices (z,y,x) du volume w
    return np.stack([(963-p[:,2]-N0)*3,(568-p[:,1]/.33)-200,1024+p[:,0]/.33-600])
def normales(v,t):
    n=np.zeros_like(v);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    for i in range(3):np.add.at(n,t[:,i],f)
    s=np.sign((v[t[:,0]]*f).sum());return s*n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-9)   # vers l'extérieur
def un(a):
    os,c=a;Z=np.load('/tmp/ep/lisse.npz');n=f'{os}_{c}';v,t=Z[n+'/v'].astype(float),Z[n+'/t'];nn=normales(v,t)
    k=(v[:,2]<v[:,2].min()+38) if os=='femur' else (v[:,2]>v[:,2].max()-38)
    v,nn=v[k],nn[k];r=np.random.default_rng(0).choice(len(v),6000,replace=False);v,nn=v[r],nn[r];o=v.mean(0)
    res=None;F={s:np.load(f'/tmp/men/F{s}.npy',mmap_mode='r') for s in(4,2,1)}
    def score(p,s,m=1):
        q=(v[::m]-o)@Ro.from_rotvec(p[3:]/50).as_matrix().T+o+p[:3];return -nd.map_coordinates(F[s],pix(q),order=1,cval=0).mean()
    g=[(score(np.r_[x,y,z,0,0,0],4,8),x,y,z) for x in range(-30,31,3) for y in range(-15,46,3) for z in range(-9,10,3)];g.sort();best=None
    for _,x,y,z in g[:6]:
        p=np.r_[x,y,z,0,0,0].astype(float)
        for s in(4,2,1):p=minimize(score,p,args=(s,2),method='Powell',options=dict(xtol=.02,ftol=1e-5)).x
        e=score(p,1);
        if best is None or e<best[0]:best=(e,p)
    return n,best[0],best[1],o
if __name__=='__main__':
    import os
    if not os.path.exists('/tmp/men/F1.npy'):charge();cartes()
    from concurrent.futures import ProcessPoolExecutor
    import pickle
    with ProcessPoolExecutor(4) as P:R=list(P.map(un,[(a,b) for a in('femur','tibia') for b in('dx','sn')]))
    for r in R:print(r[0],round(r[1],2),r[2].round(2))
    pickle.dump({r[0]:(r[2],r[3]) for r in R},open('/tmp/men/recal.pkl','wb'))
