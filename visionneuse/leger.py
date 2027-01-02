"""Version légère d'une pièce fibreuse pour la page web : lignes de la grille gardées, coordonnées de texture suivies, couture du tour dédoublée."""
import numpy as np
from scipy.spatial import cKDTree
from det import grille
def garde(s,pas,mini,maxi,T=(0,)*8):
    """indices régulièrement espacés le long de s, plus serrés aux deux bouts"""
    L=s[-1];k=int(np.clip(L/pas,mini,maxi));x=np.r_[np.linspace(0,L,k),min(1.2,L*.08),min(3.,L*.18),L-min(3.,L*.18),L-min(1.2,L*.08)];x=np.r_[x,*[a if i==0 else L-a for i in(0,1) if T[5+2*i]>0 for a in [np.minimum(T[5+2*i]*np.array([.18,.4,.65,.9,1.25,1.7]),L*.45)]]];return np.unique(np.abs(s[:,None]-x).argmin(0))
def ferme(q,m):
    i=np.arange(q-1)[:,None];j=np.arange(m)[None];a,b=i*m+j,i*m+(j+1)%m;return a,b
def leger(n,v,t,uv,T,simplifie):
    if n.startswith(('capsula','zona')):
        N=next(k for k in(144,150,72,75) if len(v)%(2*k)==0 and {abs(int(t[0][a])-int(t[0][b]))%(len(v)//2) for a,b in((0,1),(1,2),(0,2))}&{k})
        M=len(v)//2//N;c=v.reshape(2,M,N,3);s=np.r_[0,np.cumsum(np.median(np.linalg.norm(np.diff(c[0],axis=0),axis=2),1))];petit=len(v)<6000;r=garde(s,1.8 if petit else 2.2,6,30,T);pc=4 if N==72 else 3;j=np.arange(0,N,pc);q,m=len(r),len(j)
        ix=(np.array([0,1])[:,None,None]*M+r[None,:,None])*N+j[None,None];ix=ix.ravel();a,b=ferme(q,m);d,e=a+m,b+m;f=np.concatenate([np.stack(x,-1).reshape(-1,3) for x in((a,b,d),(b,e,d))]);k=q*m;J=np.arange(m);K=(J+1)%m;h=(q-1)*m
        g=np.concatenate([f,f[:,::-1]+k,np.stack([J,J+k,K],1),np.stack([K,J+k,K+k],1),np.stack([J+h,K+h,J+h+k],1),np.stack([K+h,K+h+k,J+h+k],1)]);x,y=v[ix],uv[ix]
    elif n.startswith('discus'):
        x,g=simplifie(v,t);y=uv[cKDTree(v).query(x)[1]]
    else:
        M,k,cap=grille(v,t);c=v[:M*k].reshape(M,k,3);nf=k//2+1;s=np.r_[0,np.cumsum(np.median(np.linalg.norm(np.diff(c[:,:nf],axis=0),axis=2),1))];w=np.r_[0,np.cumsum(np.median(np.linalg.norm(np.diff(c[:,:nf],axis=1),axis=2),0))]
        gros=n.startswith(('labrum','meniscus'));r=garde(s,1.5 if gros else 2.4,6,150,T);col=np.unique(np.abs(w[:,None]-np.r_[np.linspace(0,w[-1],7 if w[-1]<8 else 9 if w[-1]<20 else 13 if w[-1]<60 else 25),min(1.5,w[-1]*.03),w[-1]-min(1.5,w[-1]*.03)]).argmin(0));col=np.r_[col,(k-col[1:-1][::-1])];q,m=len(r),len(col)
        ix=(r[:,None]*k+col).ravel();a,b=ferme(q,m);y=(np.arange(m)>=len(col)//2)[None,:,None];g=np.concatenate([np.where(y,np.stack([a,b,a+m],-1),np.stack([a,b,b+m],-1)).reshape(-1,3),np.where(y,np.stack([b,b+m,a+m],-1),np.stack([a,b+m,a+m],-1)).reshape(-1,3)])   # même diagonale devant et derrière
        if cap:
            z=len(ix);J=np.arange(m);K=(J+1)%m;h=(q-1)*m;ix=np.r_[ix,M*k,M*k+1];g=np.concatenate([g,np.stack([np.full(m,z),K,J],1),np.stack([np.full(m,z+1),h+J,h+K],1)])
        else:J=np.arange(m);K=(J+1)%m;h=(q-1)*m;g=np.concatenate([g,np.stack([h+J,h+K,K],1),np.stack([h+J,K,J],1)])
        x,y=v[ix],uv[ix]
        if not cap:                                              # anneau fermé dans le sens des fibres
            T=[0,round(uv[:,1].max()*(M+0.)/(M-1)),*T[2:]];y=y.copy();y[:,1]*=T[1]/(uv[:,1].max()*M/(M-1)) if T[1] else 1
    q=x[g];
    if np.einsum('ij,ij->',q[:,0].astype(float),np.cross(q[:,1].astype(float),q[:,2].astype(float)))<0:g=g[:,::-1]
    # couture : les sommets du début du tour sont dédoublés, avec un tour de plus
    x,y,g=x.copy(),y.astype(float).copy(),g.copy()
    for ax in(0,1):
        if T[ax]:
            u=y[g][:,:,ax];lo=(np.ptp(u,axis=1)>T[ax]/2)[:,None]&(u<u.max(1)[:,None]-T[ax]/2);old=np.unique(g[lo]);new=np.full(len(x),-1);new[old]=np.arange(len(old))+len(x);g[lo]=new[g[lo]];x=np.concatenate([x,x[old]]);yy=y[old].copy();yy[:,ax]+=T[ax];y=np.concatenate([y,yy])
    k,inv=np.unique(g,return_inverse=True);return x[k].astype('f4'),inv.reshape(-1,3).astype('i4'),y[k].astype('f4')
