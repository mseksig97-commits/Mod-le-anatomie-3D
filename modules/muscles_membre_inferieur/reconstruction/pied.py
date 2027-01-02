"""pied.py côté : cale les os du pied d'un bloc, puis os par os, depuis la pose du tibia."""
import sys;sys.path[:0]=['/tmp/mus/mi','/tmp/mus']
import json,numpy as np,glob,os
from scipy.spatial.transform import Rotation as Ro
from scipy.optimize import minimize
from scipy import ndimage as nd
from concurrent.futures import ProcessPoolExecutor
from recal_tr import carte,pix
c=sys.argv[1];x0,x1=(355,530) if c=='dx' else (480,680);z0,z1=2545,2731
L=lambda n:np.load(f'/tmp/lz/{n}__v.npy').astype(float)
T1=['talus','calcaneus','os_naviculare','os_cuboideum','os_cuneiforme_mediale','os_cuneiforme_intermedium','os_cuneiforme_laterale']+[f'os_metatarsi_{i}' for i in range(1,6)];o0=np.array([z0-1480,30,x0])[:,None]
rt=json.load(open(f'/tmp/mus/rec_tibia_{c}.json'));R0=Ro.from_rotvec(rt['r']).as_matrix();c0=np.array(rt['c']);t0=np.array(rt['t']);base=lambda v:(v-c0)@R0.T+c0+t0
F=carte(x0,x1,z0,z1)
I=np.load('/tmp/mus/vj.npy',mmap_mode='r')[z0-1480:z1-1480,:,x0-200:x1-200].astype('f4');BR=nd.gaussian_filter(((I[...,1]>95)&(I[...,0]>I[...,2])).astype('f4'),(.6,1.,1.));del I
def ech(n,m):v=L(n);return base(v[np.random.default_rng(0).choice(len(v),min(m,len(v)),replace=False)])
P=np.concatenate([ech(f'{n}_{c}',250) for n in T1]);o=base(L(f'talus_{c}')).mean(0)
W0=60
def sc(p,v,o,s,pen=None):
    m=250 if len(v)==len(P) else len(v)
    q=(v-o)@Ro.from_euler('xyz',p[3:]*3,degrees=True).as_matrix().T+o+p[:3];e=-nd.map_coordinates(F[s],pix(q)-o0,order=1,cval=0).mean()+W0*(1-nd.map_coordinates(BR,pix(((v-np.repeat(v.reshape(-1,m,3).mean(1),m,0))*.7+np.repeat(v.reshape(-1,m,3).mean(1),m,0)-o)@Ro.from_euler('xyz',p[3:]*3,degrees=True).as_matrix().T+o+p[:3])-o0,order=1,cval=0)).mean()
    if pen:e+=1.5*((np.abs(p[:3])/pen[0])**4).sum()+1.5*((np.abs(p[3:]*3)/pen[1])**4).sum()
    return e
def bloc(a):
    p=np.array([0,0,0,*a],float)
    for s in(3,3,1.5,.8):p=minimize(sc,p,args=(P,o,s,(22,60)),method='Powell',options=dict(xtol=.03,ftol=1e-5)).x
    return sc(p,P,o,.8),p
def un(a):
    n,p0=a;R=Ro.from_euler('xyz',p0[3:]*3,degrees=True).as_matrix();f=lambda v:(v-o)@R.T+o+p0[:3];v=f(ech(n,2500));oo=v.mean(0);p=np.zeros(6)
    for s in(1.5,.8):p=minimize(sc,p,args=(v,oo,s,(5,10)),method='Powell',options=dict(xtol=.03,ftol=1e-5)).x
    R2=Ro.from_euler('xyz',p[3:]*3,degrees=True).as_matrix();g=lambda v:(f(base(v))-oo)@R2.T+oo+p[:3];C=L(n).mean(0)
    json.dump(dict(t=(g(C[None])[0]-C).tolist(),r=Ro.from_matrix(R2@R@R0).as_rotvec().tolist(),c=C.tolist()),open(f'/tmp/mus/rec_{n}.json','w'));return n,sc(p,v,oo,.8),p
if __name__=='__main__':
    with ProcessPoolExecutor(4) as E:
        R=sorted(E.map(bloc,[(a/3,b/3,g/3) for a in(-15,10) for b in(-12,12) for g in(-35,-15,10,30)]),key=lambda r:r[0]);[print(round(r[0],2),(r[1]*[1,1,1,3,3,3]).round(1)) for r in R[:4]]
        p0=R[0][1];np.save(f'/tmp/mus/pied_{c}.npy',p0)
        for n,e,p in E.map(un,[(f'{n}_{c}',p0) for n in T1]):print(n,round(e,1),(p*[1,1,1,3,3,3]).round(1))
