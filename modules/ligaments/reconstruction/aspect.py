"""Aspect fibreux : affine les bords et les extrémités des pièces en grille, et leur donne des coordonnées de texture en mm.
u : travers des fibres, v : le long des fibres. Le tracé, les insertions et la largeur ne changent pas.
Usage : aspect.py <maillages.npz> <sortie.npz>"""
import sys,numpy as np
from scipy import ndimage as nd
sys.path.insert(0,'/tmp/fb')
from det import grille
def longueurs(M):
    """abscisse cumulée le long de chaque colonne, puis moyenne : (m,)"""
    return np.r_[0,np.cumsum(np.median(np.linalg.norm(np.diff(M,axis=0),axis=2),axis=1))]
def bande(v,t,m,k,affine=True):
    n=k//2+1;c=v[:m*k].reshape(m,k,3).astype(float);F=c[:,:n];B=np.concatenate([F[:,:1],c[:,n:][:,::-1],F[:,-1:]],1);P=(F+B)/2;D=(F-B)/2
    s=longueurs(P);w=np.r_[0,np.cumsum(np.median(np.linalg.norm(np.diff(P,axis=1),axis=2),axis=0))];L=s[-1]
    if affine:
        e=np.linalg.norm(D,axis=2).max(1);r=min(4.,L*.22);g=.35+.65*np.sin(np.clip(np.minimum(s,L-s)/r,0,1)*np.pi/2)
        x=np.linspace(-1,1,n);W=w[-1];bord=np.sqrt(np.clip(1-np.abs(x)**2.4,0,1));pl=np.linalg.norm(D,axis=2);pl=pl/pl.max(1)[:,None].clip(1e-9)
        q=np.minimum(1,bord/np.where(pl.mean(0)>.02,pl.mean(0),1)) if W>2.5*2*np.median(e) else np.ones(n);D=D*g[:,None,None]*q[None,:,None]
    F,B=P+D,P-D;c=np.concatenate([F,B[:,-2:0:-1]],1);U=np.broadcast_to(np.r_[w,w[-2:0:-1]],(m,k));V=np.broadcast_to(s[:,None],(m,k));uv=np.stack([U,V],-1).reshape(-1,2)
    o=c.reshape(-1,3)
    if len(v)>m*k:o=np.concatenate([o,[c[0].mean(0),c[-1].mean(0)]]);uv=np.concatenate([uv,[[w[-1]/2,0],[w[-1]/2,L]]])
    return o,uv,L
def nappe(v,m,n):
    """capsule : deux nappes (2,m,n) fermées en n ; fibres d'un os à l'autre"""
    c=v.reshape(2,m,n,3).astype(float);P=c.mean(0);s=longueurs(P);R=np.linalg.norm(np.roll(P,-1,1)-P,axis=2).sum(1);tour=float(np.median(R));u=np.arange(n)/n*tour;uv=np.stack(np.broadcast_arrays(u[None,None],s[None,:,None]),-1)
    return np.broadcast_to(uv,(2,m,n,2)).reshape(-1,2),tour,s[-1]
def anneau(v):
    """disque : u le long du tour, v le long de l'axe puis vers le centre"""
    c=v.mean(0);E=np.linalg.svd(v-c,full_matrices=False)[2];q=(v-c)@E.T;r=np.linalg.norm(q[:,:2],axis=1);R=np.percentile(r,95);a=np.arctan2(q[:,1],q[:,0])/(2*np.pi)%1;tour=2*np.pi*R
    return np.stack([a*tour,q[:,2]+(R-r)],1),tour
def aspect(n,v,t,g=None):
    """renvoie v, uv (mm), tour (mm, 0 si pas de boucle), L (0 si pas d'extrémité à estomper), genre"""
    if n.startswith('cartilago'):return v,None,0,0,''
    if g is not None:                                        # pièce passée par epouser.py : grille connue, bords et bouts déjà amincis
        m,k=int(g[0]),int(g[1])
        if len(v)==2*m*k:uv,T,L=nappe(v,m,k);return v,uv,T,L,'capsule'
        o,uv,L=bande(v,t,m,2*k-2,False);return o,uv,0,L,'fibres'
    if n.startswith('discus'):
        uv,T=anneau(v.astype(float));return v,uv,T,0,'lamelles'
    if n.startswith(('capsula','zona')):
        for k in(144,150,72,75):
            if len(v)%(2*k)==0 and {abs(int(a)-int(b))%(len(v)//2) for a,b in(t[0][[0,1]],t[0][[1,2]],t[0][[0,2]])}&{k}:
                uv,T,L=nappe(v,len(v)//2//k,k);z=n[0]=='z';return (v,uv[:,::-1],T,0,'anneau') if z else (v,uv,T,L,'capsule')
        raise ValueError(n+str((len(v),t[:2].tolist())))
    m,k,c=grille(v,t);o,uv,L=bande(v,t,m,k,not n.startswith(('labrum','meniscus','zona')));return o,uv,0,L if c and not n.startswith(('labrum','meniscus','zona')) else 0,'lamelles' if n.startswith(('labrum','meniscus')) else 'fibres'
if __name__=='__main__':
    Z=np.load(sys.argv[1]);O={};import collections;C=collections.Counter()
    for x in Z.files:
        if not x.endswith('/v'):continue
        n=x[:-2];v,t=Z[x],Z[n+'/t'];G=Z[n+'/grille'] if n+'/grille' in Z.files else None;o,uv,T,L,g=aspect(n,v,t,G);O[n+'/v']=np.asarray(o,'f4');O[n+'/t']=t;O[n+'/comble']=Z[n+'/comble'];C[g]+=1
        if uv is not None:
            uv=np.array(uv,float);large=T if g!='anneau' and T else np.ptp(uv[:,0]);a=np.clip(large,6,16);b=3*a if g in('fibres','capsule','anneau') else a     # taille d'une répétition de la texture, en mm
            if T:                                                # nombre entier de répétitions sur le tour
                if g=='anneau':b=T/max(1,round(T/b))
                else:a=T/max(1,round(T/a))
            tu,tv=(0,T/b) if g=='anneau' else (T/a,0);O[n+'/uv']=(uv/[a,b]).astype('f4');O[n+'/tour']=np.array([tu,tv,b,L,*(G[[2,3,5,6]] if G is not None else (0,0,0,0))],'f4')        # répétitions du tour (u, v), mm par répétition en v, longueur en mm (0 : sans extrémité), puis pour chaque bout : estompe et ancrage en mm
        if g=='fibres':assert np.abs(o-v).max()<6,(n,np.abs(o-v).max())
    np.savez(sys.argv[2],**O);print(C)
