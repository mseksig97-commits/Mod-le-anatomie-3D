"""Insertions : chaque extrémité épouse la surface de l'os, s'y étale en s'amincissant, puis s'y enfonce.
Fibres rasantes : la face profonde passe sous la surface et la bande est prolongée de quelques mm le long de l'os.
Fibres qui arrivent de face : l'extrémité s'évase et entre dans l'os.
Usage : MAILLAGES=<os.npz> python epouser.py <maillages.npz> <sortie.npz> [appuis.npz]   (appuis : ménisques et cartilages qui reçoivent des ligaments)"""
import sys,os,json,numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree as KT
sys.path.insert(0,__file__.rsplit('/',1)[0])
import lig;from lig import champ,lit,voxel
from det import grille
from aspect import longueurs
O={};NOM=[];ARBRE=None
sm=lambda x:(lambda y:y*y*(3-2*y))(np.clip(x,0,1))
nz=lambda x:x/np.linalg.norm(x,axis=-1)[...,None].clip(1e-9)
def preparer(appuis):
    global ARBRE,NOM
    Z=dict(np.load(os.environ['MAILLAGES']));A=dict(np.load(appuis)) if appuis else {}
    for k in Z:
        if k.endswith('/v'):O[k[:-2]]=(Z[k].astype(float),Z[k[:-2]+'/t'].astype(np.int64))
    for k in A:
        if k.endswith('/v') and k.startswith(('meniscus','cartilago')):O.setdefault(k[:-2],(A[k].astype(float),A[k[:-2]+'/t'].astype(np.int64)))
    NOM=sorted(O);lig._z=None;lig.os_=lambda n:O[n];q=[O[n][0][O[n][1]].mean(1) for n in NOM];ARBRE=(KT(np.concatenate(q)),np.repeat(np.arange(len(NOM)),[len(x) for x in q]))
def hauteur(C,q,h,it=5):
    """amène les points q à la hauteur signée h de l'os"""
    q=q.copy();h=np.broadcast_to(h,q.shape[:-1])
    for _ in range(it):d,g=lit(C,q);q+=np.clip(h-d,-1.5,1.5)[...,None]*g
    return q
def bout(P,D,prof,ferme):
    """traite l'extrémité de la rangée 0. P milieu, D demi-épaisseur (m,n,3) ; prof (n,) : 0 au bord latéral, 1 au centre"""
    m,n,_=P.shape;s=longueurs(P);L=s[-1];z=min(4.,.22*L);mode='wrap' if ferme else 'nearest';G=lambda x,k:nd.gaussian_filter1d(x,k,axis=0,mode=mode)
    p0=P[0];d,i=ARBRE[0].query(p0);c=np.bincount(ARBRE[1][i[d<4]],minlength=len(NOM));os_=[NOM[k] for k in np.where(c>=max(1,.05*n))[0]]
    if not os_ or (d<5).mean()<.5:return P,D,0.,0.,None           # bord libre (nuque) : laissé tel quel
    r=(s<z+3);bo=np.concatenate([(P+D)[r],(P-D)[r]]).reshape(-1,3);C=champ(os_,bo.min(0)-7,bo.max(0)+7,.4)
    k=max(1,int(np.searchsorted(s,min(6.,.3*L))));dir_=nz(G(P[0]-P[k],1.5));p=hauteur(C,p0,0.);_,g=lit(C,p);cosi=float(np.median(-(dir_*g).sum(1)));sg=np.sign(np.median(lit(C,(P+D)[:k+2])[0]-lit(C,(P-D)[:k+2])[0])) or 1.;e=2*np.linalg.norm(D,axis=2)
    lar=np.zeros_like(p) if ferme else nz(np.gradient(p0,axis=0)) if n>2 else np.zeros_like(p);xx=np.zeros(n) if ferme else np.linspace(-1,1,n)
    def glisse(q,t,X,N):
        """avance de X mm sur la surface dans la direction t ; renvoie les N rangées"""
        o=[];_,g=lit(C,q);t=nz(t-(t*g).sum(1)[:,None]*g+1e-9)
        for _ in range(N):q=hauteur(C,q+t*(X/N),0.,3);_,g=lit(C,q);t=t-(t*g).sum(1)[:,None]*g;t=nz(G(nz(t),1.));o.append(q)
        return np.stack(o)
    if cosi>.8:                                             # de face : chaque face s'évase sur l'os, comme un pavillon
        X=float(np.clip(.55*np.median(e.max(1))+.7,.9,2.6));X=min(X,.3*L);N=4;R=[]
        for s1 in(1,-1):
            M=P+s1*D;d=lit(C,M)[0];M=np.where(((d<.25)&(s<z)[:,None])[...,None],hauteur(C,M,.25),M);tt=nz(s1*D[min(1,m-1)]+1e-9)*prof[:,None]+lar*(xx*(1-prof))[:,None];b=hauteur(C,M[0],0.);E=glisse(b,tt,X,N)
            u=np.arange(1,N+1)/N;h=.22*(1-u)**1.5-.5*u**1.5;E=np.stack([hauteur(C,q,a,4) for q,a in zip(E,h)]);M=np.concatenate([E[::-1],hauteur(C,b,.22)[None],M[1:]])
            k=N+1+int(np.searchsorted(s,min(2.5,.2*L)));S=nd.gaussian_filter1d(M,1.1,axis=0,mode='nearest');w=np.clip((k+2-np.arange(len(M)))/3,0,1);w[0]=0;M=M*(1-w[:,None,None])+S*w[:,None,None];R.append(M)
        if not ferme:
            for q in(0,-1):a=(R[0][:,q]+R[1][:,q])/2;R[0][:,q]=R[1][:,q]=a
        return (R[0]+R[1])/2,(R[0]-R[1])/2,X,X+min(5.,.16*L),cosi
    X=float(np.clip(.15*L,1.6,6.)*np.sqrt(max(0,1-cosi**2)));z=min(6.,.25*L);N=max(4,int(np.ceil(X/.6)))
    ext=glisse(p,dir_+.22*lar*xx[:,None],X,N)[::-1];x=np.r_[-np.arange(N,0,-1)*X/N,s]                      # x : distance à l'insertion, négative sur le prolongement
    Q=np.concatenate([ext,P]);Q[N]=p;e0=np.concatenate([np.repeat(e[1:2],N,0),e]);w=(1-sm((x-.1*z)/(.9*z)))[:,None];amin=np.clip((x+X)/(X+.8*z),0,1)[:,None]**1.15
    # face superficielle : épaisseur qui s'annule au bout du prolongement ; face profonde : sous la surface
    hs=e0*amin*(prof[None,:]>0)-.3-.25*(1-amin);hp=np.full(hs.shape,-.6)
    En=np.concatenate([np.repeat(D[1:2],N,0),D]);A,B=Q+sg*En,Q-sg*En;dA,dB=lit(C,A)[0],lit(C,B)[0]
    f=lambda M,dM,h:hauteur(C,M,dM+(h-dM)*w*(np.where(x[:,None]<=0,1,np.clip((5-dM)/2.5,0,1))),6)
    A2,B2=f(A,dA,hs),f(B,dB,hp);y=(x>z)
    A2[y],B2[y]=A[y],B[y];return (A2+B2)/2,sg*(A2-B2)/2,X,X+min(7.,.18*L),cosi
def solide_grille(F,B):
    """bande fermée : faces F et B (m,n,3) ayant leurs bords latéraux en commun"""
    m,n,_=F.shape;c=np.concatenate([F,B[:,-2:0:-1]],1);k=c.shape[1];i=np.arange(m-1)[:,None]*k+np.arange(k);j=np.arange(m-1)[:,None]*k+(np.arange(k)+1)%k
    t=np.concatenate([np.stack([i,j,j+k],-1).reshape(-1,3),np.stack([i,j+k,i+k],-1).reshape(-1,3)]);v=np.concatenate([c.reshape(-1,3),[c[0].mean(0),c[-1].mean(0)]]);z=len(v);r=np.arange(k);rr=(r+1)%k;b=(m-1)*k
    return v,np.concatenate([t,np.stack([np.full(k,z-2),rr,r],1),np.stack([np.full(k,z-1),b+r,b+rr],1)])
def solide_nappe(F,B):
    m,n,_=F.shape;v=np.concatenate([F.reshape(-1,3),B.reshape(-1,3)]);i=np.arange(m-1)[:,None];j=np.arange(n)[None];a,b=i*n+j,i*n+(j+1)%n;d,e=a+n,b+n;f=np.concatenate([np.stack(x,-1).reshape(-1,3) for x in((a,b,d),(b,e,d))]);k=m*n;J=np.arange(n);K=(J+1)%n;h=(m-1)*n
    return v,np.concatenate([f,f[:,::-1]+k,np.stack([J,J+k,K],1),np.stack([K,J+k,K+k],1),np.stack([J+h,K+h,J+h+k],1),np.stack([K+h,K+h+k,J+h+k],1)])
def vol(v,t):return np.einsum('ij,ij->',v[t[:,0]]-v[0],np.cross(v[t[:,1]]-v[0],v[t[:,2]]-v[0]))/6
def piece(a):
    n,v,t=a
    if n.startswith('capsula'):
        N=next(k for k in(144,150,72,75) if len(v)%(2*k)==0 and {abs(int(t[0][x])-int(t[0][y]))%(len(v)//2) for x,y in((0,1),(1,2),(0,2))}&{k});c=v.reshape(2,-1,N,3).astype(float);P,D=c.mean(0),(c[0]-c[1])/2;prof=np.ones(N);ferme=True
        if N==150:P,D=P,D
    else:
        m,k,cap=grille(v,t);nn=k//2+1;c=v[:m*k].reshape(m,k,3).astype(float);F=c[:,:nn];B=np.concatenate([F[:,:1],c[:,nn:][:,::-1],F[:,-1:]],1);P,D=(F+B)/2,(F-B)/2;s=longueurs(P);ferme=False
        w=np.median(np.linalg.norm(np.diff(P,axis=1),axis=2).sum(1));e=np.linalg.norm(D,axis=2).max(1);x=np.linspace(-1,1,nn);prof=np.sqrt(np.clip(1-np.abs(x)**2.4,0,1))
        pl=np.linalg.norm(D,axis=2);pl=pl/pl.max(1)[:,None].clip(1e-9)
        if w>40:                                             # membrane : bords amincis sur 3 mm seulement, faces bien séparées ailleurs
            y=np.minimum(1+x,1-x)*w/2;prof=np.sqrt(np.clip(1-(1-np.clip(y/3,0,1))**2,0,1));D=D*np.clip(prof/np.maximum(pl.mean(0),.05),0,8)[None,:,None]
        elif w>5*np.median(e):D=D*np.minimum(1,prof/np.where(pl.mean(0)>.02,pl.mean(0),1))[None,:,None]
        P,D=P[1:-1],D[1:-1]                                 # rangées ajoutées par solide(), déjà enfoncées de 0,5 mm
    I=[]
    for _ in(0,1):P,D,f,X,co=bout(P,D,prof,ferme);I+=[f,X,-9 if co is None else co];P,D=P[::-1],D[::-1]
    V,T=(solide_nappe if ferme else solide_grille)(P+D,P-D)
    if vol(V,T)<0:T=T[:,::-1]
    return n,V.astype('f4'),T.astype('i4'),np.array([len(P),P.shape[1],*I],'f4')
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    Z=dict(np.load(sys.argv[1]));preparer(sys.argv[3] if len(sys.argv)>3 else None);S={};filtre=os.environ.get('FILTRE');J=[]
    for k in Z:
        if k.endswith('/v'):
            n=k[:-2]
            if n.startswith(('labrum','zona','cartilago','discus','meniscus')) or (filtre and filtre not in n):S.update({n+x:Z[n+x] for x in('/v','/t','/comble')})
            else:J.append((n,Z[k],Z[n+'/t']))
    J.sort(key=lambda a:-len(a[1]))
    with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as e:R=list(e.map(piece,J,chunksize=4))
    for n,v,t,g in R:S[n+'/v']=v;S[n+'/t']=t;S[n+'/comble']=np.zeros(len(v),bool);S[n+'/grille']=g
    np.savez(sys.argv[2],**S);I=np.array([r[3] for r in R]);print(len(R),'pièces ; bouts de face',int((I[:,[4,7]]>.8).sum()),'sans os',int((I[:,[4,7]]==-9).sum()),[r[0] for r in R if (r[3][[4,7]]==-9).any()][:20])
