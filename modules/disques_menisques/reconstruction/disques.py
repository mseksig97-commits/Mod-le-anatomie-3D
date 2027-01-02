"""Disques intervertébraux : espace entre les deux plateaux vertébraux du sujet, limité au contour commun des corps."""
import sys;sys.path[:0]=['/tmp/lg','/tmp/men']
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
from d_axe import VT,A,vert
from retablir import lisseur
M=np.load('/tmp/ep/lisse.npz');u=np.load('/tmp/sq/volume.npz')['uh'] if __name__=='__main__' else None;H=.4
def echant(n):   # nuage dense de la surface
    v,t=M[n+'/v'].astype(float),M[n+'/t'];a=v[t];w=np.array([[1/3,1/3,1/3],[.6,.2,.2],[.2,.6,.2],[.2,.2,.6]]);return np.r_[v,np.einsum('kj,ijd->kid',w,a).reshape(-1,3)]
def centre(n):
    V=vert(n);y=V['y0']+(9 if 'cerv' in n else 14);return np.array([V['xm'],y,(V['zt']+V['zb'])/2]),V
def disque(h,b):
    ch,Vh=centre(h);cb,Vb=centre(b);ph,pb=echant(h),echant(b);cerv='cerv' in h;R=15 if cerv else 30
    o=np.array([(ch[0]+cb[0])/2,(ch[1]+cb[1])/2,(Vh['zb']+Vb['zt'])/2])
    if b=='os_sacrum':o=np.array([ch[0],(ch[1]+cb[1])/2,(Vh['zb']+Vb['zt'])/2])
    n=np.array([0,0,1.])
    for it in range(6):
        e1=np.cross([0,1.,0],n);e1/=np.linalg.norm(e1);e2=np.cross(n,e1);E=np.stack([e1,e2,n]);N=int(2*R/H)+1
        def champ(p,haut):
            q=(p-o)@E.T;k=(abs(q[:,0])<R)&(abs(q[:,1])<R)&(abs(q[:,2])<(9 if cerv else 14));q=q[k];i=((q[:,:2]+R)/H).round().astype(int);F=np.full((N,N),np.inf);s=1 if haut else -1
            np.minimum.at(F,(i[:,0],i[:,1]),s*q[:,2]);return s*F
        U,L=champ(ph,1),champ(pb,0)
        # comble les cases vides isolées
        def plein(F):
            G=np.where(np.isfinite(F),F,np.nan);m=np.isfinite(G);m2=nd.binary_closing(m,iterations=2);j=nd.distance_transform_edt(~m,return_indices=True)[1];return np.where(m2,G[tuple(j)],np.nan)
        U,L=plein(U),plein(L);g=U-L;X,Y=np.meshgrid(-R+H*np.arange(N),-R+H*np.arange(N),indexing='ij')
        z=np.hypot(X,Y)<(5 if cerv else 9);z&=np.isfinite(g)
        P=np.c_[X[z],Y[z],np.ones(z.sum())];a=np.linalg.lstsq(P,((U+L)/2)[z],rcond=None)[0]
        n2=n-a[0]*e1-a[1]*e2;n2/=np.linalg.norm(n2);o=o+n*a[2]
        if np.dot(n,n2)>.99999 and abs(a[2])<.05:break
        n=n2
    gm=np.nanmedian(g[z]);m=np.isfinite(g)&(g>-.3)&(g<gm+(3.5 if cerv else 6))
    ligne=m[abs(X[:,0])<2.5].mean(0)>.5;k=N//2                         # mur postérieur sur la ligne médiane
    while k<N-1 and ligne[k:k+4].any():k+=1
    yb=-R+H*k;m&=Y<yb+(1 if cerv else 2.5)
    # coupes manuelles, relues sur le scanner : débord derrière l'uncus gauche (C2-C3, C3-C4) et cornes postéro-latérales sur le sacrum
    if h.endswith('c2') or A(h)=='c2':m&=~((X<-6)&(Y>-6))
    if A(h)=='c3':m&=~((X<-5.5)&(Y>-4))
    if b=='os_sacrum':m&=abs(X)<29-1.3*np.clip(Y-6,0,None)
    S=np.hypot(*np.mgrid[-20:21,-20:21])<=(6 if cerv else 20 if b=='os_sacrum' else 12)
    m=nd.binary_closing(np.pad(m,20),iterations=8)[20:-20,20:-20];m=nd.binary_opening(m,S);l,_=nd.label(m);i=N//2;c=l[i-6:i+7,i-6:i+7];c=c[c>0];m=nd.binary_fill_holes(l==np.bincount(c).argmax())
    if b=='os_sacrum' or A(h) in('c2','c3'):   # la fermeture ne doit pas rétablir ce qui a été coupé
        if A(h)=='c2':m&=~((X<-6)&(Y>-6))
        elif A(h)=='c3':m&=~((X<-5.5)&(Y>-4))
        else:m&=abs(X)<29-1.3*np.clip(Y-6,0,None)
    # contour en coordonnées polaires, adouci
    nt,nr=120,26;cx,cy=X[m].mean(),Y[m].mean();th=np.linspace(0,2*np.pi,nt,endpoint=False);rr=np.arange(0,R*1.4,.1)
    pr=nd.map_coordinates(m.astype(float),[(cx+rr[:,None]*np.cos(th)+R)/H,(cy+rr[:,None]*np.sin(th)+R)/H],order=1)>.5
    rb=nd.gaussian_filter1d(np.array([rr[pr[:,a]].max() for a in range(nt)]),3,mode='wrap')
    # marches locales (bord qui remonte sur le pédicule) : hors contour pour le calcul des plateaux
    ok=np.isfinite(g)&m;dist=nd.distance_transform_edt(m)*H
    for F in((U,) if cerv else (U,L,U,L)):   # au cou, l'uncus fait remonter le plateau inférieur : il est gardé
        F0=np.where(ok,F,np.nan);med=nd.generic_filter(F0[::2,::2],np.nanmedian,size=15);med=np.kron(med,np.ones((2,2)))[:N,:N];ok&=~((abs(F-med)>(1.3 if cerv else 1.8))&(dist<6))
    rem=lambda F:nd.gaussian_filter(F[tuple(nd.distance_transform_edt(~ok,return_indices=True)[1])],1.8)
    U,L=rem(U),rem(L);f1=np.linspace(0,1,nr+1)[1:]**.8
    px=lambda F,x,y:nd.map_coordinates(F,[(x+R)/H,(y+R)/H],order=1,mode='nearest')
    x=cx+np.outer(f1*1,rb*np.cos(th));y=cy+np.outer(f1,rb*np.sin(th));a,b2=px(U,x,y),px(L,x,y);mi=(a+b2)/2;e=np.maximum((a-b2)/2-.12,.15);a,b2=mi+e,mi-e
    c0=np.array([[cx,cy,px(U,np.array([cx]),np.array([cy]))[0]-.12],[cx,cy,px(L,np.array([cx]),np.array([cy]))[0]+.12]])
    bul=min(.8,.12*gm);xm=cx+(rb+bul)*np.cos(th);ym=cy+(rb+bul)*np.sin(th)
    v=np.r_[c0,np.stack([x,y,a],-1).reshape(-1,3),np.stack([xm,ym,mi[-1]],1),np.stack([x,y,b2],-1)[::-1].reshape(-1,3)];K=2*nr+1;q=lambda r,k:2+r*nt+k%nt;f=[]
    for k in range(nt):
        f+=[[0,q(0,k),q(0,k+1)],[1,q(K-1,k+1),q(K-1,k)]]
        for r in range(K-1):f+=[[q(r,k),q(r+1,k),q(r+1,k+1)],[q(r,k),q(r+1,k+1),q(r,k+1)]]
    f=np.array(f);w=v@E+o
    if np.einsum('ij,ij->i',w[f[:,0]],np.cross(w[f[:,1]],w[f[:,2]])).sum()<0:f=f[:,::-1]
    X1,Y1=X[m],Y[m];info=dict(largeur=np.ptp(X1),profondeur=np.ptp(Y1),avant=float(np.nanmedian((U-L)[m&(Y<np.quantile(Y1,.12))])),milieu=float(np.nanmedian((U-L)[m&(np.hypot(X-X1.mean(),Y-Y1.mean())<4)])),arriere=float(np.nanmedian((U-L)[m&(Y>np.quantile(Y1,.88))])),o=o,E=E,volume=m.sum()*H*H*np.mean((U-L)[m])/1000)
    return w.astype('f4'),f.astype('i4'),info
if __name__=='__main__':
    import pickle
    O={};I={}
    for h,b in zip(VT[1:-1],VT[2:]):
        nom=f'discus_intervertebralis_{A(h)}_{A(b)}';w,f,i=disque(h,b)
        q=(w.mean(0)+(w[::9]-w.mean(0))*.6);uh=nd.map_coordinates(u,[-138-q[:,2],(q[:,1]+239.53)/.9375,(q[:,0]+239.53)/.9375],order=1)
        O[nom+'/v'],O[nom+'/t']=w,f;I[nom]=i;print('%-36s l %.0f p %.0f h av/mi/ar %.1f %.1f %.1f vol %.1f  UH %s'%(nom,i['largeur'],i['profondeur'],i['avant'],i['milieu'],i['arriere'],i['volume'],np.percentile(uh,(10,50,90)).round()))
    np.savez('/tmp/men/disques.npz',**O);pickle.dump(I,open('/tmp/men/disques.pkl','wb'))
