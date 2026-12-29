import sys;sys.path.insert(0,'/tmp/ep')
from crop import *
from scipy import ndimage as nd
from scipy.optimize import minimize
M=np.load('/tmp/ep/minces.npz')
def contour(v,t,z):
    s=coupe(v,t,z+.013)
    if len(s)<20:return None
    from collections import defaultdict
    k=lambda p:(round(p[0]*1e3),round(p[1]*1e3));g=defaultdict(list)
    for a,b in s:g[k(a)].append(tuple(b));g[k(b)].append(tuple(a))
    L=[];vu=set()
    for q in list(g):
        if q in vu:continue
        c=[];p=q
        while p is not None and p not in vu:
            vu.add(p);nx=[r for r in g[p] if k(r) not in vu];c.append((p[0]/1e3,p[1]/1e3));p=k(nx[0]) if nx else None
        L.append(np.array(c))
    c=max(L,key=lambda a:np.ptp(a,0).prod() if len(a)>5 else 0);d=np.r_[0,np.cumsum(np.hypot(*np.diff(np.r_[c,c[:1]],axis=0).T))];u=np.linspace(0,d[-1],200,endpoint=False);cc=np.r_[c,c[:1]]
    c=np.stack([np.interp(u,d,cc[:,i]) for i in(0,1)],1);T=np.roll(c,-2,0)-np.roll(c,2,0);N=np.stack([T[:,1],-T[:,0]],1);N/=np.linalg.norm(N,axis=1)[:,None]+1e-9
    A=.5*np.sum(c[:,0]*np.roll(c[:,1],-1)-c[:,1]*np.roll(c[:,0],-1));return c,(N if A>0 else -N),abs(A)
im={}
def ima(z):
    if z not in im:a=np.asarray(Image.open(f'/tmp/ep/{963-z}a.png').convert('RGB')).astype(np.float32);im[z]=(nd.gaussian_filter(a[...,1],.7),nd.gaussian_filter(a[...,1],4),a)
    return im[z]
def ajuste(c,N,z,p0,recherche):
    G,Gf,_=ima(z);c0=c.mean(0)
    def ev(p,F,h):
        a=p[2];R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);q=(c-c0)@R.T+c0+p[:2];n=N@R.T;q=q+n*p[3]
        g=lambda s:nd.map_coordinates(F,[568-(q[:,1]+s*n[:,1])/.33,1024+(q[:,0]+s*n[:,0])/.33],order=1);return np.clip(g(-h)-g(h),-20,80).mean()
    best=max(((ev((p0[0]+x,p0[1]+y,0,0),Gf,2.),x,y) for x in np.arange(-recherche,recherche+.1,1.5) for y in np.arange(-recherche,recherche+.1,1.5)));p=np.array([p0[0]+best[1],p0[1]+best[2],0,0.])
    for F,h in((Gf,1.5),(G,.5),(G,.35)):
        r=minimize(lambda p:-ev(p,F,h),p,method='Nelder-Mead',options=dict(initial_simplex=np.array([p]+[p+e for e in np.diag([.8,.8,.06,.4])]),maxiter=400));p=r.x
    return p,ev(p,G,.35)
if __name__=='__main__':
    S={-1000:((688,468),(1417,521)),-1050:((713,484),(1368,537))}
    for z in(-1000,-1050,-1100,-1150,-1400,-1450,-1500,-1550):
        for o in(('femur',) if z>-1300 else('tibia','fibula')):
            for c in('dx','sn'):
                n=f'{o}_{c}';A=contour(Z[n+'/v'],Z[n+'/t'],z);B=contour(M[n+'/v'],Z[n+'/t'],z);p0=(18.,31.) if o=='femur' else (0.,25.);p,e=ajuste(A[0],A[1],z,p0,24);q,f=ajuste(B[0],B[1],z,p[:2],4)
                print(z,n,'decal ancien %.2f nouveau %.2f'%(p[3],q[3]),'nettete %.0f %.0f'%(e,f),'t',p[:2].round(1),'aire %.0f %.0f'%(A[2],B[2]),flush=True)
