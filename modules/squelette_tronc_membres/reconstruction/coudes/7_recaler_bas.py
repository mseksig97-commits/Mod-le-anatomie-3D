import sys;sys.path.insert(0,'/tmp')
import numpy as np
from scipy import ndimage as nd
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro
from skimage.measure import marching_cubes
q=dict(np.load('/tmp/cryo/recal.npz'));u=np.load('/tmp/sq/volume.npz')['uh'];O=-239.53;pas=.9375
Uz=np.asarray(u[380:480]).astype(np.float32);Uz=np.clip(Uz,-100,1000);Uz=nd.gaussian_filter(Uz,(.4,.6,.6))
for c,s in(('g','dx'),('d','sn')):
    S=np.load(f'/tmp/cryo/seg_{c}.npy',mmap_mode='r')
    def surf(n,a,b):
        h=np.asarray(S[a:b]==n);g=nd.gaussian_filter(np.pad(h,4).astype(np.float32),1.2);v,f,nn,_=marching_cubes(g,.5,step_size=2,gradient_direction='descent');v=v-4
        w=(v[:,0]>3)&(v[:,0]<b-a-3) if n!=1 else (v[:,0]>3)
        X=np.c_[(v[:,2]+(230 if c=='g' else 1500)-1024)*.33,-(v[:,1]+40-608)*.33,-138-299-(v[:,0]+a)/3.];N=np.c_[nn[:,2],-nn[:,1],-nn[:,0]];N/=np.linalg.norm(N,axis=1)[:,None]
        # sens : vers l'exterieur
        e=np.asarray(h)[tuple(np.clip(np.round(v+1.5*nn/np.linalg.norm(nn,axis=1)[:,None]).astype(int),0,np.array(h.shape)-1).T)]
        if e.mean()>.5:N=-N
        return X[w][::3],N[w][::3]
    def prof(p,X,N,k):
        R=Ro.from_rotvec(p[:3]).as_matrix();Y=(X-p[6:9])@R.T+p[6:9]+p[3:6]+k*(N@R.T)
        r=np.hypot(Y[:,0],Y[:,1]);return nd.map_coordinates(Uz,[-138-Y[:,2]-380,(Y[:,1]-O)/pas,(Y[:,0]-O)/pas],order=1,mode='nearest'),r
    def score(p,X,N):
        i,r=prof(p,X,N,-1.);e,r2=prof(p,X,N,1.6);w=(r<229)&(r2<229);return (i-e)[w].mean() if w.sum()>300 else 0
    X,N=surf(1,300,460);p0=q[f'humerus_{s}'];B=None
    for dz in np.arange(-3,9,1.):
        for dx in(-2,0,2):
            for dy in(-2,0,2):
                p=p0.copy();p[3:6]+=[dx,dy,dz];v=score(p,X,N)
                if B is None or v>B[0]:B=(v,p,(dx,dy,dz))
    f=lambda d,p,rot:-score(np.r_[(Ro.from_rotvec(np.radians(d[3:]))*Ro.from_rotvec(p[:3])).as_rotvec() if rot else p[:3],p[3:6]+d[:3],p[6:9]],X,N)+ (0.6*(d[3:]**2).sum() if rot else 0)
    # rotation autour du centre du coude pour decoupler
    cE=X.mean(0);R0=Ro.from_rotvec(p0[:3]).as_matrix();
    def rc(p):
        R=Ro.from_rotvec(p[:3]).as_matrix();return np.r_[p[:3],R@(cE-p[6:9])+p[6:9]+p[3:6]-cE,cE]
    b=rc(B[1]);m=minimize(f,np.zeros(3),args=(b,False),method='Nelder-Mead',options=dict(xatol=.02,fatol=.05,initial_simplex=np.r_[[np.zeros(3)],np.eye(3)*1.]))
    b1=b.copy();b1[3:6]+=m.x;m2=minimize(f,np.zeros(6),args=(b1,True),method='Nelder-Mead',options=dict(xatol=.02,fatol=.05,maxiter=600,initial_simplex=np.r_[[np.zeros(6)],np.eye(6)*1.]))
    b2=np.r_[(Ro.from_rotvec(np.radians(m2.x[3:]))*Ro.from_rotvec(b1[:3])).as_rotvec(),b1[3:6]+m2.x[:3],cE]
    pc=rc(p0);fa=rc(q[f'avantbras_{s}'])
    print(s,'score initial %.0f grille %.0f %s, translation %.0f, avec rotation %.0f'%(score(p0,X,N),B[0],B[2],-m.fun,score(b2,X,N)),'\n  deplacement / haut humerus',(b1[3:6]-pc[3:6]).round(2),(b2[3:6]-pc[3:6]).round(2),'rot',m2.x[3:].round(1),'\n  ecart / position donnee par avant-bras',(b2[3:6]-fa[3:6]).round(2),'| score place par avant-bras %.0f'%score(fa,X,N))
    print('  profil dz',[(d,round(score(b2+np.r_[0,0,0,0,0,d,0,0,0],X,N))) for d in(-3,-2,-1,0,1,2,3)])
    q[f'humerusbas_{s}']=b2;q[f'humerusbasT_{s}']=b1
    for o,n in(('ulna',2),('radius',3)):
        X,N=surf(n,350,520);print('  ',o,'score avantbras / seul',round(score(q[f'avantbras_{s}'],X,N)),round(score(q[f'{o}_{s}'],X,N)),[(d,round(score(q[f'avantbras_{s}']+np.r_[0,0,0,0,0,d,0*q['ulna_dx'][6:]][:len(q['ulna_dx'])],X,N))) for d in(-2,-1,0,1,2)])
np.savez('/tmp/cryo/recal2.npz',**q)
