"""Ligaments : du relevé des insertions au maillage.

Un point d'insertion est relevé sur l'os droit (ou médian), puis reporté sur l'os gauche par superposition
de l'os droit en miroir. Les fibres sont tendues au plus court entre les deux insertions, sans traverser les os.
"""
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree as KT
from vue import os_,NOMS,Z
def voxel(v,t,o,n,P):
    """intérieur d'un maillage fermé, par parité le long de z"""
    q=(v-o)/P+np.array([.0137,.0071,0]);a,b,c=q[t[:,0]],q[t[:,1]],q[t[:,2]];lo=np.ceil(np.minimum(np.minimum(a,b),c)[:,:2]).astype(int);hi=np.floor(np.maximum(np.maximum(a,b),c)[:,:2]).astype(int)
    D=np.zeros((n[0],n[1],n[2]+1),np.int32);w=(hi-lo+1).clip(0);K=w.max(0);d=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0])
    for i in range(K[0]):
        for j in range(K[1]):
            k=np.where((w[:,0]>i)&(w[:,1]>j)&(abs(d)>1e-12))[0]
            if not len(k):continue
            x,y=lo[k,0]+i,lo[k,1]+j;A,B,C,dd=a[k],b[k],c[k],d[k]
            u=((x-A[:,0])*(C[:,1]-A[:,1])-(y-A[:,1])*(C[:,0]-A[:,0]))/dd;s=((B[:,0]-A[:,0])*(y-A[:,1])-(B[:,1]-A[:,1])*(x-A[:,0]))/dd
            g=(u>=0)&(s>=0)&(u+s<=1)&(x>=0)&(y>=0)&(x<n[0])&(y<n[1]);z=A[:,2]+u*(B[:,2]-A[:,2])+s*(C[:,2]-A[:,2]);z=np.ceil(z[g]).clip(0,n[2]).astype(int)
            np.add.at(D,(x[g],y[g],z),1)
    return np.cumsum(D,2)[:,:,:-1]%2==1
_k={}
def surf(n):
    """points denses et normales sortantes"""
    if n not in _k:
        v,t=os_(n);a,b,c=v[t[:,0]],v[t[:,1]],v[t[:,2]];N=np.cross(b-a,c-a)
        if np.einsum('ij,ij->',a,N)<0:N=-N
        N/=np.linalg.norm(N,axis=1)[:,None].clip(1e-12);q=(a+b+c)/3;_k[n]=(q,N,KT(q))
    return _k[n]
def snap(n,p):
    q,N,K=surf(n);d,i=K.query(p,k=12);w=np.exp(-(d-d[...,:1])*2);m=(N[i]*w[...,None]).sum(-2);return q[i[...,0]],m/np.linalg.norm(m,axis=-1)[...,None].clip(1e-9)
AX={'A':(0,2,1,-1),'P':(0,2,1,1),'R':(1,2,0,-1),'L':(1,2,0,1),'S':(0,1,2,1),'I':(0,1,2,-1)}
def releve(p,rep=None):
    """('os',vue,h,w) : premier point de l'os rencontré depuis la vue ; ('os','N',x,y,z) : point le plus proche."""
    n,vue,*c=p;q,N,K=surf(n)
    if vue=='W':return n,snap(n,np.array(c,float))[0]
    if vue=='N':
        x=np.array(c,float);x=x if rep is None else rep[0]+x@rep[1];return n,snap(n,x)[0]
    h,w,d,sd=AX[vue];Q=q if rep is None else (q-rep[0])@rep[1].T;r=np.hypot(Q[:,h]-c[0],Q[:,w]-c[1]);m=r<1.
    if not m.any():
        e=r.min();m=r<e+.6
        if e>4:print('   relevé hors de l os',p,round(e,1))
    i=np.where(m)[0];i=i[np.argmax(Q[i,d]*sd)];return n,q[i]
_t={}
def recale(src,dst,miroir=True,affine=False,n=1500):
    """transformation de src (en miroir) vers dst, par plus proches voisins"""
    k=(src,dst,miroir,affine)
    if k in _t:return _t[k]
    M=np.diag([-1.,1,1]) if miroir else np.eye(3);a=os_(src)[0];b=os_(dst)[0];r=np.random.default_rng(0);p=surf(src)[0];w=None;p=p[r.integers(0,len(p),n)]@M;q=surf(dst)[0];qs=q[r.integers(0,len(q),n)]
    R=np.eye(3);T=qs.mean(0)-p.mean(0);S=1.
    ca,cb=p-p.mean(0),qs-qs.mean(0);best=None
    ea,eb=np.linalg.eigh(ca.T@ca)[1],np.linalg.eigh(cb.T@cb)[1];ini=[np.eye(3)]
    for sg in((1,1),(1,-1),(-1,1),(-1,-1)):
        X=eb@np.diag([sg[0],sg[1],1])@ea.T;X=X if np.linalg.det(X)>0 else eb@np.diag([sg[0],sg[1],-1])@ea.T;ini.append(X)
    KD=surf(dst)[2]
    for j,A0 in enumerate(ini):
        ang=np.degrees(np.arccos(np.clip((np.trace(A0)-1)/2,-1,1)))
        if ang>75:continue
        A=A0;T=qs.mean(0)-p.mean(0)@A.T
        for it in range(40):
            x=p@A.T+T;d,i=KD.query(x);g=d<=np.quantile(d,.9);X,Y=p[g],q[i[g]];mx,my=X.mean(0),Y.mean(0)
            if affine and it>20:A=np.linalg.lstsq(X-mx,Y-my,rcond=None)[0].T
            else:
                U,sv,Vt=np.linalg.svd((X-mx).T@(Y-my));D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))]);A=Vt.T@D@U.T
                if affine:A=A*(sv*np.diag(D)).sum()/((X-mx)**2).sum()
            T=my-A@mx
        e=np.median(KD.query(p@A.T+T)[0])
        if best is None or e<best[0]:best=(e,A,T)
    e,A,T=best;_t[k]=(A@M,T,e);return _t[k]
def reporte(src,dst,x,miroir=True,affine=False):
    A,T,e=recale(src,dst,miroir,affine);return snap(dst,np.atleast_2d(x)@A.T+T)[0]
def champ(oss,lo,hi,P=.5):
    lo=np.asarray(lo);n=np.ceil((np.asarray(hi)-lo)/P).astype(int)+1;B=np.zeros(n,bool)
    for o in oss:
        v,t=os_(o)
        if (v.max(0)<lo).any() or (v.min(0)>hi).any():continue
        m=((v[t].max(1)[:,:2]>=lo[:2])&(v[t].min(1)[:,:2]<=np.asarray(hi)[:2])).all(1)
        if m.any():B|=voxel(v,t[m],lo,n,P)
    d=(nd.distance_transform_edt(~B,sampling=P)-nd.distance_transform_edt(B,sampling=P)).astype('f4');d=nd.gaussian_filter(d,.7);G=np.stack([np.gradient(d,P,axis=i) for i in range(3)]);return lo,P,d,G
def lit(C,x):
    lo,P,d,G=C;i=((x-lo)/P).reshape(-1,3).T;f=lambda a:nd.map_coordinates(a,i,order=1,mode='nearest').reshape(x.shape[:-1]);g=np.stack([f(a) for a in G],-1);return f(d),g/np.linalg.norm(g,axis=-1)[...,None].clip(.2)
def reech(p,n):
    p=np.asarray(p,float);l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];x=np.linspace(0,l[-1],n);return np.stack([np.interp(x,l,p[:,i]) for i in range(3)],1)
def largeur(n,p,axe,w):
    """segment de largeur w, tangent à l'os et perpendiculaire aux fibres"""
    N=snap(n,p)[1];d=np.cross(axe,N)
    if np.linalg.norm(d)<.25:d=np.cross(axe,[0,0,1.]) if abs(axe[2])<.8 else np.cross(axe,[1.,0,0])
    d/=np.linalg.norm(d);q=p+np.linspace(-w/2,w/2,7)[:,None]*d;return snap(n,q)[0]
def fibres(a,b,na,nb,e,via=None,obst=None,it=120,marge=.2,fixe=False,mmax=120):
    """a,b : lignes d'insertion (k,3) ; e : épaisseur ; via : liste de lignes intermédiaires"""
    L=[a]+(via or [])+[b];w=max(np.linalg.norm(np.diff(x,axis=0),axis=1).sum() for x in L);n=int(np.clip(w/.8,6,70)) ;L=[reech(x,n) if len(x)>1 else np.repeat(x,n,0) for x in L]
    for i in range(1,len(L)):
        if np.linalg.norm(L[i-1]-L[i],axis=1).sum()>np.linalg.norm(L[i-1]-L[i][::-1],axis=1).sum():L[i]=L[i][::-1]
    X=np.stack(L);lg=np.linalg.norm(np.diff(X,axis=0),axis=2).mean(1).sum();m=int(np.clip(lg/.8,10,mmax));P=np.stack([reech(X[:,i],m) for i in range(n)],1)   # (m,n,3)
    lo,hi=P.reshape(-1,3).min(0)-9,P.reshape(-1,3).max(0)+9;tous=obst or NOMS;ex=(hi-lo).max();C=champ(tous,lo,hi,.5 if ex<90 else .8)
    etages=[m] if fixe else [q for q in(10,20,40,80) if q<m*.75]+[m]
    for q in etages:
        P=np.stack([reech(P[:,i],q) for i in range(n)],1);s=np.linspace(0,1,q)*lg;r=np.minimum(s,s[::-1]);cl=np.clip(r/2.5,0,1)[:,None]*(e/2+marge);cl[1:-1]=np.maximum(cl[1:-1],.3*(e/2+marge))
        for k in range(0 if fixe else it if q<m or len(etages)==1 else 80):
            P[1:-1]+=.5*((P[:-2]+P[2:])/2-P[1:-1])
            if n>2:P[1:-1,1:-1]+=.15*((P[1:-1,:-2]+P[1:-1,2:])/2-P[1:-1,1:-1])
            d,g=lit(C,P);x=np.clip(cl-d,0,1.2)[...,None]*g;x[0]=x[-1]=0;P+=x
        for i in range(n):P[1:-1,i]=reech(P[:,i],q)[1:-1]
    for _ in range(12 if fixe else 3):
        d,g=lit(C,P);x=np.clip(cl-d,0,2)[...,None]*g;x[0]=x[-1]=0;P+=x;P[1:-1]+=.3*((P[:-2]+P[2:])/2-P[1:-1])
    return P,C
def solide(P,e,na=None,nb=None,bord=2.5):
    """solide fermé d'épaisseur e, bords arrondis ; extrémités enfoncées de 0,5 mm dans l'os"""
    m,n,_=P.shape;u_=np.gradient(P,axis=0);v_=np.gradient(P,axis=1);N=np.cross(u_,v_);N=nd.gaussian_filter1d(nd.gaussian_filter1d(N,1.5,axis=0),1.,axis=1);N/=np.linalg.norm(N,axis=2)[...,None].clip(1e-9)
    A=P[0]-P[1];B=P[-1]-P[-2];A/=np.linalg.norm(A,axis=1)[:,None].clip(1e-9);B/=np.linalg.norm(B,axis=1)[:,None].clip(1e-9);P=np.concatenate([[P[0]+.5*A],P,[P[-1]+.5*B]]);N=np.concatenate([N[:1],N,N[-1:]]);m+=2
    x=np.linspace(-1,1,n);w=np.linalg.norm(np.diff(P,axis=1),axis=2).sum(1).mean();pw=2 if w<2.5*e else 2*np.clip(w/(2.5*e),1,6);h=e/2*np.sqrt(np.clip(1-np.abs(x)**pw,0,1))
    c=np.concatenate([P+N*h[None,:,None],(P-N*h[None,:,None])[:,-2:0:-1]],1);k=c.shape[1];v=c.reshape(-1,3);i=np.arange(m-1)[:,None]*k+np.arange(k);j=np.arange(m-1)[:,None]*k+(np.arange(k)+1)%k
    t=np.concatenate([np.stack([i,j,j+k],-1).reshape(-1,3),np.stack([i,j+k,i+k],-1).reshape(-1,3)]);v=np.concatenate([v,[c[0].mean(0),c[-1].mean(0)]]);z=len(v);r=np.arange(k);rr=(r+1)%k;b=(m-1)*k
    t=np.concatenate([t,np.stack([np.full(k,z-2),rr,r],1),np.stack([np.full(k,z-1),b+r,b+rr],1)]);q=v[t]
    if np.einsum('ij,ij->',q[:,0]-v.mean(0),np.cross(q[:,1]-v.mean(0),q[:,2]-v.mean(0)))<0:t=t[:,::-1]
    return v,t
def cons(d,cote='dx',rep=None):
    """d : dict(a=[points],b=[points],e,w,wb,via)"""
    def pts(L):
        o=[]
        for p in L:
            n,x=releve(p,rep)
            if cote=='sn':
                D=n[:-3]+'_sn' if n.endswith('_dx') else n[:-3]+'_dx' if n.endswith('_sn') else n;x=reporte(n,D,x)[0];n=D
            o.append((n,x))
        return o
    a,b=pts(d['a']),pts(d['b']);na,nb=a[0][0],b[0][0];A,B=np.array([x for _,x in a]),np.array([x for _,x in b]);via=[]
    for V in d.get('via',[]):
        x=np.array([np.array(q,float) if rep is None else rep[0]+np.array(q,float)@rep[1] for q in (V if hasattr(V[0],'__len__') else [V])])
        if cote=='sn':
            T,t,_=recale(d['a'][0][0],na);T2,t2,_=recale(d['b'][0][0],nb);x=((x@T.T+t)+(x@T2.T+t2))/2
        via.append(x)
    ax=B.mean(0)-A.mean(0);ax/=np.linalg.norm(ax);w=d.get('w',d['e'])
    va=(via[0].mean(0)-A.mean(0)) if via else ax;vb=(B.mean(0)-via[-1].mean(0)) if via else ax
    if len(A)==1:A=largeur(na,A[0],va/np.linalg.norm(va),d.get('wa',w))
    else:A=np.concatenate([[x] for x in A]);A=multi(a,A)
    if len(B)==1:B=largeur(nb,B[0],vb/np.linalg.norm(vb),d.get('wb',w))
    else:B=multi(b,B)
    via=[largeur_libre(x[0],ax,A,w) if len(x)==1 else x for x in via]
    return bande(na,nb,A,B,via,**{k:v for k,v in d.items() if k in('e','obst','marge','fixe','mmax')})
def bande(na,nb,A,B,via=None,e=1.5,obst=None,marge=.2,fixe=False,mmax=120):
    """ligament tendu entre deux lignes d'insertion déjà placées sur les os na et nb"""
    P,C=fibres(np.asarray(A,float),np.asarray(B,float),na,nb,e,[np.asarray(x,float) for x in via or []],obst,marge=marge,fixe=fixe,mmax=mmax);v,t=solide(P,e)
    dd,_=lit(C,v);l=np.linalg.norm(np.diff(P,axis=0),axis=2).sum(0);g=np.linalg.norm(np.diff(P,axis=1),axis=2).sum(1);m=len(P);f=max(2,int(3/(l.mean()/m)));dc,_=lit(C,P[f:-f] if m>12 else P[2:-2])
    return dict(v=v,t=t,os=[na,nb],long=l.mean(),lmin=l.min(),lmax=l.max(),larg=float(np.median(g)),e=e,dedans=float((dd<-.8).mean()),axe=float(dc.min()) if dc.size else 0.)
def multi(L,A):
    q=reech(A,max(7,len(A)*4));i=np.linalg.norm(q[:,None]-A[None],axis=2).argmin(1);return np.array([snap(L[j][0],x)[0] for x,j in zip(q,i)])
def largeur_libre(p,ax,A,w):
    d=A[-1]-A[0];d=d-ax*(d@ax)
    if np.linalg.norm(d)<.5:return p[None]
    d/=np.linalg.norm(d);return p+np.linspace(-w/2,w/2,7)[:,None]*d
def montre(defs,out,oss,lo,hi,vues='APRL',pas=.25,rep=None,n=2,cote='dx',gr=10,res=None):
    from vue import rendre,planche
    res=res if res is not None else faire(defs,cote,rep);P=[os_(o) for o in oss]+[(r['v'],r['t']) for r in res.values()];cp=[(.90,.83,.68)]*len(oss)+[[(.35,.75,.95),(.98,.55,.45),(.55,.88,.45),(.85,.55,.95),(.98,.80,.25)][i%5] for i in range(len(res))]
    planche([rendre(P,q,lo,hi,pas,rep,gr,cp) for q in vues],out,n);return res
def _f(x):
    k,d,c,r=x
    try:return k,bande(**d) if 'na' in d else cons(d,c,r)
    except Exception as ex:
        print('ECHEC',k,repr(ex)[:150]);return k,None
def faire(defs,cote='dx',rep=None,bavard=True):
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as e:R=dict(e.map(_f,[(k,d,cote,rep) for k,d in defs.items()]))
    if bavard:
        for k,r in R.items():
            if r:print(f"{k:42s} L {r['long']:6.1f} [{r['lmin']:.0f}-{r['lmax']:.0f}] l {r['larg']:5.1f} e {r['e']:.1f} dans l'os {100*r['dedans']:.0f}% axe {r['axe']:.1f}")
    return {k:r for k,r in R.items() if r}
