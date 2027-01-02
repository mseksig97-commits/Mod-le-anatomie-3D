"""Recalage d'un groupe d'os d'un bloc, puis affinage os par os (faible débattement). recal_grp.py x0 x1 z0 z1 t0 dt_os dr_os(deg) groupe=os,os"""
import sys;sys.path.insert(1,'/tmp/mus')
import json,numpy as np
from recal_tr import carte,pix,nd,Ro,minimize
from concurrent.futures import ProcessPoolExecutor
Z=np.load('/tmp/ep/lisse.npz')
def opt(v,p0,F,o0,sig,pen=None,k=60.):
    o=v.mean(0)
    def sc(p,s):
        q=(v-o)@Ro.from_rotvec(p[3:]/k).as_matrix().T+o+p[:3];e=-nd.map_coordinates(F[s],pix(q)-o0[:,None],order=1,cval=0).mean()
        if pen:e+=.6*(np.maximum(np.linalg.norm(p[:3])-pen[0]*.4,0)**2/pen[0]**2*4+np.maximum(np.linalg.norm(p[3:]/k)*57.3-pen[1]*.4,0)**2/pen[1]**2*4)*3
        return e
    p=np.array(p0,float)
    for s in sig:p=minimize(sc,p,args=(s,),method='Powell',options=dict(xtol=.02,ftol=1e-5)).x
    return sc(p,.8),p,o
def ech(n,m):
    v=Z[n+'/v'].astype(float);return v[np.random.default_rng(0).choice(len(v),min(m,len(v)),replace=False)]
def grp(a):
    N,t,F,o0=a;return opt(np.concatenate([ech(n,250) for n in N]),[*t,0,0,0],F,o0,(3,1.5,.8))
def un(a):
    n,R1,t1,o1,F,o0,pen=a;v0=ech(n,2500);v=(v0-o1)@R1.T+o1+t1;e,p,o=opt(v,[0]*6,F,o0,(1.5,.8),pen);R2=Ro.from_rotvec(p[3:]/60).as_matrix();c=Z[n+'/v'].astype(float).mean(0);f=lambda x:((x-o1)@R1.T+o1+t1-o)@R2.T+o+p[:3];t=f(c[None])[0]-c
    json.dump(dict(t=t.tolist(),r=Ro.from_matrix(R2@R1).as_rotvec().tolist(),c=c.tolist()),open(f'/tmp/mus/rec_{n}.json','w'));return n,e,p
if __name__=='__main__':
    x0,x1,z0,z1=map(int,sys.argv[1:5]);T=[float(x) for x in sys.argv[5].split(',')];pen=(float(sys.argv[6]),float(sys.argv[7]));N=sys.argv[8].split(',');F=carte(x0,x1,z0,z1);o0=np.array([z0-1480,30,x0])
    with ProcessPoolExecutor(4) as P:
        import os;S=[np.array(T)+(a,b,0) for a in(-6,6) for b in(-6,6)];R=(np.float64(0),np.r_[T,0,0,0],np.zeros(3)) if os.environ.get('FIXE') else min(P.map(grp,[(N,t,F,o0) for t in S]),key=lambda r:r[0]);print('bloc',R[0].round(2),R[1].round(2));R1=Ro.from_rotvec(R[1][3:]/60).as_matrix()
        for n,e,p in P.map(un,[(n,R1,R[1][:3],R[2],F,o0,pen) for n in N]):print(n,round(e,1),p.round(1))
