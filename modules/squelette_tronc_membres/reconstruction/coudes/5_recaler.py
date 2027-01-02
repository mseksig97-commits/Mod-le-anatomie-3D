import sys,numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as Ro
from skimage.measure import marching_cubes,find_contours
z=np.load('/tmp/sq/volume.npz');u=z['uh'];C=np.load('/tmp/cryo/contours.npz');tr0=np.load('/tmp/sq/maillages.npz')
O=-239.53;pas=.9375;zz=lambda n:-138-(np.asarray(n)-1101.)
def ctpts(o,s,a,b,niv,rmax):
    V=tr0[f'{o}_{s}/v'];out=[]
    for n in range(a,b):
        g=nd.gaussian_filter(np.asarray(u[n-1101]).astype(np.float32),.5)
        k=V[np.abs(V[:,2]-zz(n))<1.2]
        if len(k)<8:continue
        cx,cy=(np.median(k[:,:2],0)-O)/pas
        best=None
        for q in find_contours(g,niv):
            if len(q)<25:continue
            p=q[:,::-1]*pas+O
            d=np.hypot(*(p.mean(0)-k[:,:2].mean(0)))
            if d<14 and (best is None or np.ptp(p,0).prod()>np.ptp(best,0).prod()):best=p
        if best is not None:
            best=best[np.hypot(*best.T)<rmax];out.append(np.c_[best,np.full(len(best),zz(n))])
    return np.concatenate(out)
def normales(P,k=24):
    _,j=cKDTree(P).query(P,k=k);Q=P[j]-P[j].mean(1,keepdims=True);return np.linalg.eigh(np.einsum('nki,nkj->nij',Q,Q))[1][:,:,0]
def icp(X,N,T,x0,it=60,q=.85):
    p=x0.copy();c=T.mean(0);kd=cKDTree(X)
    for k in range(it):
        R=Ro.from_rotvec(p[:3]).as_matrix();S=(T-c-p[3:])@R+c   # CT ramene dans le repere cryo
        d,j=kd.query(S);n=N[j];r=np.einsum('ij,ij->i',S-X[j],n)
        w=(np.abs(r)<=np.quantile(np.abs(r),q))&(d<np.quantile(d,.95)+.5)
        # S' = S - dt - w x (S-c)
        A=np.c_[-np.cross(S-c,n),-n][w]
        dx=np.linalg.lstsq(A,-r[w],rcond=None)[0]
        Rn=R@Ro.from_rotvec(dx[:3]).as_matrix();p=np.r_[Ro.from_matrix(Rn).as_rotvec(),p[3:]+R@dx[3:]]
        if np.abs(dx).max()<1e-5:break
    R=Ro.from_rotvec(p[:3]).as_matrix();S=(T-c-p[3:])@R+c;d,j=kd.query(S);r=np.einsum('ij,ij->i',S-X[j],N[j])
    return p,c,r,d,S
if __name__=='__main__':
    res={}
    for c,s in(('g','dx'),('d','sn')):
        for o,rg in(('humerus',(1330 if s=='sn' else 1362,1488)),('ulna',(1600 if s=='dx' else 1558,1759)),('radius',(1602 if s=='dx' else 1552,1759))):
            K=C[f'{c}_{o}'];X=np.c_[(K[:,1]-1024)*.33,-(K[:,2]-608)*.33,zz(K[:,0])]
            T=ctpts(o,s,*rg,700,229);
            if o=='humerus' or s=='sn':
                e=ctpts(o,s,1492 if o=='humerus' else 1520,1545 if o=='humerus' else 1560,450,221);S_=np.load(f'/tmp/cryo/seg_{c}.npy',mmap_mode='r');h=S_[280:560]=={'humerus':1,'ulna':2,'radius':3}[o]
                v,_,_,_=marching_cubes(nd.gaussian_filter(np.pad(h[:,::1],3).astype(np.float32),1.),.5,step_size=3);v=v-3
                X=np.r_[X[(X[:,2]>zz(1492))|(X[:,2]<zz(1580))],np.c_[(v[:,2]+(230 if c=='g' else 1500)-1024)*.33,-(v[:,1]+40-608)*.33,zz(1400)-(v[:,0]+280)/3.]]
                T=np.r_[T,e];print('coude',len(e),end=' ')
            T=T[(T[:,2]<X[:,2].max()-3)&(T[:,2]>X[:,2].min()+3)];N=normales(X)
            a=X[(X[:,2]<T[:,2].max())&(X[:,2]>T[:,2].min())];d0=np.r_[np.median(T[:,:2],0)-np.median(a[:,:2],0),0]
            B=None
            for dz in(-10,-5,0,5,10):
              for tw in(-12,0,12):
                p,cc,r,d,S=icp(X,N,T[::4],np.r_[0,0,np.radians(tw),d0+[0,0,dz]]);m=np.median(np.abs(r))+np.quantile(np.abs(r),.8)
                if B is None or m<B[0]:B=(m,p)
            p,cc,r,d,S=icp(X,N,T,B[1]);R=Ro.from_rotvec(p[:3]).as_matrix()
            q=T[:,2]
            print('par z',[(int(h),len(r[(q>=h)&(q<h+15)]),round(float(np.median(abs(r[(q>=h)&(q<h+15)]))),2)) for h in range(-800,-370,15) if ((q>=h)&(q<h+15)).sum()>30])
            for dz in(-3,-1.5,1.5,3):
                p2=p.copy();p2[5]+=dz;kd=cKDTree(X)
                for k in range(25):
                    R2=Ro.from_rotvec(p2[:3]).as_matrix();S2=(T[::4]-cc-p2[3:])@R2+cc;d2,j=kd.query(S2);nn=N[j];r2=np.einsum('ij,ij->i',S2-X[j],nn);w=np.abs(r2)<=np.quantile(np.abs(r2),.85);A=np.c_[-np.cross(S2-cc,nn),-nn[:,:2]][w];dx=np.linalg.lstsq(A,-r2[w],rcond=None)[0];p2=np.r_[Ro.from_matrix(R2@Ro.from_rotvec(dx[:3]).as_matrix()).as_rotvec(),p2[3:]+R2@np.r_[dx[3:],0]]
                print('dz',dz,'%.2f/%.2f'%(np.median(abs(r2)),np.quantile(abs(r2),.8)),end=' ')
            print(o,s,'n',len(T),'z',T[:,2].min().round(),T[:,2].max().round(),'|r| med %.2f p80 %.2f p95 %.2f biais %.2f'%(np.median(abs(r)),*np.quantile(abs(r),(.8,.95)),np.median(r)),'rot deg',np.degrees(p[:3]).round(1),'t',p[3:].round(1),flush=True)
            res[f'{o}_{s}']=np.r_[p,cc]
    np.savez('/tmp/cryo/recal.npz',**res)
