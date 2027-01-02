"""Recalage rigide de chaque os (modèle) sur les cryosections, demi-résolution. recal.py x0 x1 z0 z1 os,os.. [dx0,dy0,dz0]"""
import sys,numpy as np,json
from scipy import ndimage as nd
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro
from concurrent.futures import ProcessPoolExecutor
import os
PAS=int(os.environ.get('PAS',9));LT=float(os.environ.get('LT',22 if PAS>6 else 6))
def pix(p):return np.stack([963-p[:,2]-1001,(568-p[:,1]/.33)/2-.25,(1024+p[:,0]/.33)/2-.25])
def carte(x0,x1,z0,z1):
    I=np.load('/tmp/mus/vt.npy',mmap_mode='r')[z0-1001:z1-1001,:,x0-130:x1-130].astype('f4');F={}
    for s in(3,1.5,.8):
        H=0
        for k in range(3):
            a=nd.gaussian_filter(I[...,k],(s*.66,s,s));g=np.gradient(a);H=H+np.sqrt((g[0]*.66)**2+g[1]**2+g[2]**2)
        F[s]=np.minimum(H,np.percentile(H,99)).astype('f4')
    return F
def un(a):
    n,F,o0,t0=a;Z=np.load('/tmp/ep/lisse.npz');v=Z[n+'/v'].astype(float);r=np.random.default_rng(0).choice(len(v),min(5000,len(v)),replace=False);v=v[r];o=v.mean(0)
    def sc(p,s,m=1):
        q=(v[::m]-o)@Ro.from_rotvec(p[3:]/60).as_matrix().T+o+p[:3];return -nd.map_coordinates(F[s],pix(q)-np.array(o0)[:,None],order=1,cval=0).mean()
    g=[(sc(np.r_[np.array(t0)+(x,y,z),0,0,0],3,10),x,y,z) for x in range(-PAS,PAS+1,3) for y in range(-PAS,PAS+1,3) for z in range(-min(PAS,6),min(PAS,6)+1,3)];g.sort();b=None
    for _,x,y,z in g[:4]:
        p=np.r_[np.array(t0)+(x,y,z),0,0,0].astype(float)
        for s in(3,1.5,.8):p=minimize(sc,p,args=(s,3),method='Powell',options=dict(xtol=.02,ftol=1e-5)).x
        e=sc(p,.8)+(1 if np.abs(p[3:]).max()>14 or np.abs(p[:3]-t0).max()>LT else 0)*50
        if b is None or e<b[0]:b=(e,p)
    return n,b[0],b[1],o
if __name__=='__main__':
    x0,x1,z0,z1=map(int,sys.argv[1:5]);F=carte(x0,x1,z0,z1);t0=[float(x) for x in sys.argv[6].split(',')]
    with ProcessPoolExecutor(4) as P:R=list(P.map(un,[(n,F,(z0-1001,30,x0),t0) for n in sys.argv[5].split(',')]))
    for n,e,p,o in R:
        print(n,round(e,2),p.round(2));json.dump(dict(t=p[:3].tolist(),r=(p[3:]/60).tolist(),c=o.tolist()),open(f'/tmp/mus/rec_{n}.json','w'))
