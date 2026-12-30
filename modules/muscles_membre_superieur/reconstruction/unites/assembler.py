"""corps.npz (page) et epais.npz (exports) : muscles, autres pièces reposées, ligne blanche. assembler.py"""
import numpy as np,json
from scipy.ndimage import gaussian_filter1d as gf
F=dict(np.load('finis.npz'))
from scipy.sparse import coo_matrix,diags
for k in[k for k in F if k.endswith('/p')]:                                    # fibres : direction lissée sur 1 cm environ, pour des stries régulières
    t=F[k[:-1]+'t'];n=len(F[k]);i=np.concatenate([t[:,0],t[:,1],t[:,2]]);j=np.concatenate([t[:,1],t[:,2],t[:,0]]);A=coo_matrix((np.ones(len(i)),(i,j)),shape=(n,n)).tocsr();A=A+A.T;A=(diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A).tocsr();p=F[k].astype(float)
    for _ in range(200):p=.5*p+.5*(A@p)
    F[k]=p.astype('f4')
a,b=(F[f'musculus_obliquus_externus_abdominis_{s}/v'] for s in('dx','sn'))
def bord(v,sg):
    LT_=json.load(open('ligne_tendue.json'));Z=np.arange(LT_['zS']+1,LT_['zT']-1,2.);P=[]
    for z in Z:
        q=v[(np.abs(v[:,2]-z)<2.5)&(v[:,1]<-40)];q=q[np.argsort(-sg*q[:,0])[:12]];P.append(q.mean(0) if len(q)>5 else [np.nan]*3)
    P=np.array(P);o=np.isfinite(P[:,0]);return Z,gf(np.stack([np.interp(Z,Z[o],P[o,i]) for i in(0,1)],1),3,axis=0)
Z,A=bord(a,1);_,D=bord(b,-1);l=D[:,0]-A[:,0];print('ligne blanche mm',np.round(l[::20],1));json.dump(dict(min=int(round(l.min())),max=int(round(l.max()))),open('ligne_blanche.json','w'))
LT=json.load(open('ligne_tendue.json'));yl=np.interp(Z,[LT['zS'],LT['zT']],[LT['yS'],LT['yT']]);A=A.copy();D=D.copy();A[:,0]-=1.;D[:,0]+=1.;A[:,1]=yl;D[:,1]=yl;m=24;w=np.linspace(0,1,m);g=A[:,None]*(1-w[None,:,None])+D[:,None]*w[None,:,None];e=1.25;zz=np.broadcast_to(Z[:,None,None],(*g.shape[:2],1))
f=np.concatenate([np.concatenate([g[...,:1],g[...,1:]-e,zz],2),np.concatenate([g[...,:1],g[...,1:]+e,zz],2)[:,::-1]],1);n,k=f.shape[:2];v=f.reshape(-1,3)
i=np.arange(n-1)[:,None]*k;j=np.arange(k)[None];p0=i+j;p1=i+(j+1)%k;t=[np.stack([p0,p1,p1+k],-1).reshape(-1,3),np.stack([p0,p1+k,p0+k],-1).reshape(-1,3)]
for r,s in((0,1),(n-1,-1)):t.append((np.array([[x,k-2-x,x+1] for x in range(m-1)]+[[x,k-1-x,k-2-x] for x in range(m-1)])+r*k)[:,::s])
L={'linea_alba/v':v.astype('f4'),'linea_alba/t':np.concatenate(t).astype('i4')}
for s,o in(('autres_page_m.npz','corps.npz'),('autres_m.npz','epais.npz')):
    q=dict(np.load(s));q={k:x for k,x in q.items() if not k.startswith('linea_alba')};np.savez(o,**F,**q,**L);print(o,len({k.split('/')[0] for k in(*F,*q,*L)}))
