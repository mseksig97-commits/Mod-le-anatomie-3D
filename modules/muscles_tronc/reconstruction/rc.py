import sys;sys.path[:0]=['/tmp/mus']
import json,os,shutil,numpy as np
from scipy.spatial.transform import Rotation as Ro
from scipy import ndimage as nd
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
V=np.load('/tmp/mus/vt.npy',mmap_mode='r');_q=np.load('/tmp/ep/lisse.npz');Z={k:_q[k] for k in _q.files if k.startswith('costa_')}
T0={'dx':(19.5,33.,-2.2),'sn':(18.5,33.,-1.5)}
def un(n):
    f=f'/tmp/mus/rec_{n}.json'
    if not os.path.exists(f'rec0/{n}.json'):shutil.copy(f,f'rec0/{n}.json')
    r=json.load(open(f'rec0/{n}.json'));v=Z[n+'/v'].astype(float);t=Z[n+'/t'];c=v.mean(0);w=v+T0[n[-2:]]
    nn=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);s=np.sign(np.einsum('ij,ij->',v[t[:,0]]-c,nn));N=np.zeros_like(v)
    for j in range(3):np.add.at(N,t[:,j],nn*s)
    N/=np.linalg.norm(N,axis=1)[:,None].clip(1e-9)
    X=lambda p:np.stack([963-p[:,2]-1001,(568-p[:,1]/.33)/2-.25-30,(1024+p[:,0]/.33)/2-.25-130])
    k=X(w);lo=np.maximum(k.min(1).astype(int)-18,0);hi=np.minimum(k.max(1).astype(int)+18,V.shape[:3]);I=np.array(V[lo[0]:hi[0],lo[1]:hi[1],lo[2]:hi[2]]).astype('f4');F={};G={}
    # l'os et le cartilage sont clairs : contraste dedans moins dehors, plus le gradient
    for s_ in(2.,1.):
        H=0
        for j in range(3):
            a=nd.gaussian_filter(I[...,j],(s_*.66,s_,s_));g=np.gradient(a);H=H+np.sqrt((g[0]*.66)**2+g[1]**2+g[2]**2)
        F[s_]=np.minimum(H,np.percentile(H,98.5))
    L=nd.gaussian_filter(np.minimum(I[...,1],150),(.5,.8,.8));i=np.random.default_rng(0).choice(len(v),min(4000,len(v)),replace=False);p,n_=w[i],N[i];o=w.mean(0)
    def f_(q,s_,tout=False):
        M=Ro.from_rotvec(q[3:]/60).as_matrix().T;P=(p-o)@M+o+q[:3];Q=n_@M;S=lambda A,B:nd.map_coordinates(A,X(B)-lo[:,None],order=1,mode='nearest')
        a=S(F[s_],P).mean();b=(S(L,P-1.5*Q)-S(L,P+2.*Q)).mean();e=-a-.25*b+.03*(q[:3]**2).sum()+.02*(q[3:]**2).sum();return (e,a,b) if tout else e
    B=[]
    for y in(-5,0,5):
        for z in(-5,0,5):
            q=np.array([0,y,z,0,0,0],float)
            for s_ in(2.,1.):q=minimize(f_,q,args=(s_,),method='Powell',options=dict(xtol=.03,ftol=1e-4)).x
            B.append((f_(q,1.),tuple(q)))
    B.sort();q=np.array(B[0][1]);M=Ro.from_rotvec(q[3:]/60).as_matrix();json.dump(dict(t=(o-c+q[:3]).tolist(),r=(q[3:]/60).tolist(),c=c.tolist()),open(f'lac_{n}.json','w'))
    old=(v-np.array(r['c']))@Ro.from_rotvec(r['r']).as_matrix().T+np.array(r['c'])+r['t'];new=(v-c)@M.T+c+(o-c+q[:3]);d=np.linalg.norm(old-new,axis=1)
    return n,np.round(f_(q,1.,True),1),(q[:3]+T0[n[-2:]]).round(1),q[3:].round(1),'écart %.1f max %.1f'%(d.mean(),d.max()),[round(b[0],1) for b in B[:5]]
if __name__=='__main__':
    with ProcessPoolExecutor(4) as P:
        for r in P.map(un,[f'costa_{i:02d}_{c}' for i in range(5,13) for c in('dx','sn')]):print(*r)
