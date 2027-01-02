import sys;sys.path.insert(0,'/tmp')
import numpy as np
from icp2 import *
from concurrent.futures import ProcessPoolExecutor
def un(a):
    if a[2]!='avantbras':return tout(prep(a),a)
    u=prep((a[0],a[1],'ulna'));r=prep((a[0],a[1],'radius'))
    return tout((np.r_[u[0],r[0]],np.r_[u[1],r[1]],np.r_[u[2],r[2]],np.r_[u[3],r[3]]),a)
def prep(a):
    c,s,o=a;K=np.load(f'/tmp/cryo/cont_{c}.npz')[o];X=np.c_[(K[:,1]-1024)*.33,-(K[:,2]-608)*.33,zz(K[:,0])]
    n=('humerus','ulna','radius').index(o)+1;S_=np.load(f'/tmp/cryo/seg_{c}.npy',mmap_mode='r')
    for a_,b_ in((40,276),(300,500)):
        h=np.asarray(S_[a_:b_]==n)
        if h.sum()<500:continue
        v,_,_,_=marching_cubes(nd.gaussian_filter(np.pad(h,3).astype(np.float32),1.),.5,step_size=3);v=v-3;v=v[(v[:,0]>4)&(v[:,0]<b_-a_-4)]
        X=np.r_[X,np.c_[(v[:,2]+(230 if c=='g' else 1500)-1024)*.33,-(v[:,1]+40-608)*.33,zz(1400)-(v[:,0]+a_)/3.]]
    N=normales(X);zi=np.round(X[:,2]/3).astype(int);cen={k:X[zi==k].mean(0) for k in np.unique(zi)}
    ce=np.stack([cen[k] for k in zi]);N*=np.sign(np.einsum('ij,ij->i',N,X-ce))[:,None]+1e-9
    V=tr0[f'{o}_{s}/v'];r=np.hypot(V[:,0],V[:,1])
    rg={'humerus':(1330,1492),'ulna':(1600 if s=='dx' else 1562,1680),'radius':(1602 if s=='dx' else 1556,1680)}[o]
    T=ctpts(o,s,*rg,700,229);bout=V[(r<215)&((V[:,2]>zz(1330)) if o=='humerus' else (V[:,2]<zz(1690 if s=='dx' else 1672)))][::3]
    G=np.r_[np.zeros(len(T[::2]),int),np.ones(len(bout),int)];T=np.r_[T[::2],bout];w=(T[:,2]<X[:,2].max()-6)&(T[:,2]>X[:,2].min()+6);T=T[w];G=G[w]
    return X,N,T,G
def tout(q,a):
    c,s,o=a;X,N,T,G=q
    a=X[(X[:,2]<T[:,2].max())&(X[:,2]>T[:,2].min())];d0=np.r_[np.median(T[:,:2],0)-np.median(a[:,:2],0),0];B=None
    cc=T.mean(0);kd=cKDTree(X)
    def fit(p,Tq,Gq,fz=False,it=60):
        b=np.zeros(2)
        for k in range(it):
            R=Ro.from_rotvec(p[:3]).as_matrix();S=(Tq-cc-p[3:])@R+cc;d,j=kd.query(S);n=N[j];r=np.einsum('ij,ij->i',S-X[j],n)
            e=r-b[Gq];sg=1.5*np.median(abs(e))+.05;w=(d<6)/np.sqrt(1+(e/sg)**2)**2
            I=np.eye(2)[Gq];A=np.c_[-np.cross(S-cc,n),-n,-I]
            if fz:A=np.delete(A,5,1)
            q_=np.sqrt(w)[:,None];dx=np.linalg.lstsq(A*q_,-(r)*q_[:,0],rcond=None)[0]
            if fz:dx=np.insert(dx,5,0)
            b=dx[6:]*1;p=np.r_[Ro.from_matrix(R@Ro.from_rotvec(dx[:3]).as_matrix()).as_rotvec(),p[3:]+R@dx[3:6]]
            if abs(dx[:6]).max()<1e-4:break
        R=Ro.from_rotvec(p[:3]).as_matrix();S=(Tq-cc-p[3:])@R+cc;d,j=kd.query(S);e=np.einsum('ij,ij->i',S-X[j],N[j])-b[Gq]
        return p,b,e,np.minimum(abs(e),1.5).mean()
    for dz in(-8,-3,3,8):
        r_=fit(np.r_[0,0,0,d0+[0,0,dz]],T[::3],G[::3])
        if B is None or r_[3]<B[3]:B=r_
    p,b,r,m=fit(B[0],T,G);k=T[:,2]
    s_=f"{o} {s} |r| med {np.median(abs(r)):.2f} p80 {np.quantile(abs(r),.8):.2f} cout {m:.3f} gonfl {b.round(2)} rot {np.degrees(p[:3]).round(1)} t {p[3:].round(1)}\n   par z "+str([(int(h),round(float(np.median(abs(r[(k>=h)&(k<h+25)]))),2)) for h in range(-800,-250,25) if ((k>=h)&(k<h+25)).sum()>30])
    for dz in(-4,-2,-1,1,2,4):
        s_+=f' | dz{dz} {fit(p+np.r_[0,0,0,0,0,dz],T[::3],G[::3],True,25)[3]:.3f}'
    return f'{o}_{s}',np.r_[p,cc,b],s_
if __name__=='__main__':
    with ProcessPoolExecutor(4) as e:
        R=list(e.map(un,[(c,s,o) for c,s in(('g','dx'),('d','sn')) for o in('humerus','ulna','radius','avantbras')]))
    for r in R:print(r[2])
    np.savez('/tmp/cryo/recal.npz',**{r[0]:r[1] for r in R})
