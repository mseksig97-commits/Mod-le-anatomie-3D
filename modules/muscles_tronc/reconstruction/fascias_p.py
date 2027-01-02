"""Aponévroses et fascias du reste du tronc, construits par calcul entre les bords des muscles relevés. Épaisseurs choisies."""
import sys;sys.path[:0]=['/tmp/mus','/tmp/mus/tr2']
from fascias_tr import *
import tendons as TT
P=dict(np.load('/tmp/mus/ventres_p.npz'));LG=np.load('/mnt/project-files/squelette/donnees-de-travail/ligaments-772.npz')
SG=lambda c:-1 if c=='dx' else 1
ARC=-770.    # ligne arquée : hauteur choisie, voir la fiche
_S={}
def surf(n,c=None):
    """points denses de la surface d'une pièce"""
    k=n+(f'_{c}' if c else '')
    if k not in _S:
        v,t=P[k+'/v'].astype(float),P[k+'/t'];_S[k]=np.concatenate([v,v[t].mean(1)])
    return _S[k]
if __import__('os').path.exists('/tmp/mus/tendons_p.npz'):P.update(np.load('/tmp/mus/tendons_p.npz'))
def droit(c):return np.concatenate([surf('musculus_rectus_abdominis',c),surf('intersectiones_tendineae_musculi_recti_abdominis',c),surf('tendo_musculi_recti_abdominis',c)])
def rempl(a,s):
    a=np.asarray(a,float);w=np.isfinite(a).astype(float);b=np.where(w>0,a,0)
    for q in(s,3*s,9*s):
        n=nd.gaussian_filter(b,q)/np.maximum(nd.gaussian_filter(w,q),1e-9);ok=nd.gaussian_filter(w,q)>.03
        if q==s:out=np.where(ok,n,np.nan);m=ok
        else:out=np.where(m,out,np.where(ok,n,np.nan));m|=ok
    if not m.all():i=nd.distance_transform_edt(~m,return_distances=False,return_indices=True);out=out[tuple(i)]
    return out
def bords(c,zz):
    """bords médial et latéral du droit, à chaque hauteur (|x|)"""
    p=droit(c);x=SG(c)*p[:,0];A=[];B=[]
    for z in zz:
        q=x[np.abs(p[:,2]-z)<2.5]
        A.append(np.quantile(q,.01) if len(q)>40 else np.nan);B.append(np.quantile(q,.99) if len(q)>40 else np.nan)
    B=np.array(B);A=np.array(A);k=np.isfinite(B);B[k]=np.maximum(B[k],nd.median_filter(B[k],25)-3);A[k]=np.minimum(A[k],nd.median_filter(A[k],25)+3);return rempl(A,4.),rempl(B,5.)
def face(c,zz,X,avant,ec):
    """hauteur y de la face avant ou arrière du droit sur la grille (z, |x|)"""
    p=droit(c);x=SG(c)*p[:,0];Y=np.full(X.shape,np.nan)
    for i,z in enumerate(zz):
        k=np.abs(p[:,2]-z)<2.5;u,y=x[k],p[k,1]
        for j,a in enumerate(X[i]):
            q=y[np.abs(u-a)<2.2]
            if len(q)>4 and np.ptp(q)>1.5:Y[i,j]=q.min() if avant else q.max()
    Y=rempl(nd.generic_filter(Y,np.nanmedian,5,mode='nearest') if np.isfinite(Y).all() else Y,2.);return Y+(-ec if avant else ec)
def lame(c,avant):
    zz=np.arange(-892,-522,3.) if avant else np.arange(ARC,-562,3.);A,B=bords(c,zz);s=np.linspace(0,1,34)[None,:];X=(A[:,None]-1)*(1-s)+(B[:,None]+1)*s;Y=face(c,zz,X,avant,.7);G=np.stack([SG(c)*X,Y,np.repeat(zz[:,None],34,1)],-1);return G,zz,A,B
def lamina_anterior(c):G=lame(c,True)[0];return grille(G)
def lamina_posterior(c):
    G=lame(c,False)[0];v,t=grille(G);return v,t
def linea_alba(_):
    zz=np.arange(-890,-520,3.);E=[]
    for c in('dx','sn'):
        A,_b=bords(c,zz);Y1=face(c,zz,np.stack([A+2,A+4],1),True,0).mean(1);Y2=face(c,zz,np.stack([A+2,A+4],1),False,0).mean(1);E.append(np.stack([SG(c)*(A-.3),(Y1+Y2)/2,zz],1))
    s=np.linspace(0,1,12)[None,:,None];return grille(E[0][:,None]*(1-s)+E[1][:,None]*s)
def bord_med(n,c,zz,k=.012):
    p=surf(n,c);x=SG(c)*p[:,0];O=np.full((len(zz),2),np.nan)
    for i,z in enumerate(zz):
        m=np.abs(p[:,2]-z)<2
        if m.sum()<40:continue
        # bord le plus proche du droit : le plus en avant et en dedans
        w=x[m]*.75+p[m,1]*.66;j=np.argsort(w)[:max(8,int(k*m.sum()))];O[i]=x[m][j].mean(),p[m,1][j].mean()
    return O
def ruban(c,zz,E,D,n=22,bomb=0):
    s=np.linspace(0,1,n)[None,:,None];Q=lambda a:np.concatenate([SG(c)*a[:,:1],a[:,1:],zz[:,None]],1)[:,None];G=Q(E)*(1-s)+Q(D)*s;return grille(G)
def lat_droit(c,zz,avant):
    A,B=bords(c,zz);X=np.stack([B-3,B-1.5,B],1);Yf=face(c,zz,X,True,0)[:,1];Yb=face(c,zz,X,False,0)[:,1];return np.stack([B-.5,(Yf if avant else Yb if avant is False else (Yf+Yb)/2)],1)
def apo_externe(c):
    zz=np.arange(-890,-560,3.);E=bord_med('musculus_obliquus_externus_abdominis',c,zz);li=LG[f'ligamentum_inguinale_{c}/v'].astype(float);bas=np.nanmin(np.where(np.isfinite(E[:,0]),zz,np.nan))
    for i,z in enumerate(zz):
        if z<bas+10:
            q=li[np.abs(li[:,2]-z)<3]
            E[i]=(np.quantile(SG(c)*q[:,0],.5),np.quantile(q[:,1],.2)) if len(q)>3 else (np.nan,np.nan)
    k=np.isfinite(E[:,0]);k=np.arange(k.argmax(),len(k)-k[::-1].argmax());zz,E=zz[k],E[k];E=np.stack([rempl(E[:,0],2.5),rempl(E[:,1],2.5)],1);D=lat_droit(c,zz,True);D[:,1]-=.7;E[:,0]=np.maximum(E[:,0],D[:,0]+1);return ruban(c,zz,E,D)
def apo_interne(c):
    n='musculus_obliquus_internus_abdominis';z=P[f'{n}_{c}/v'][:,2];zz=np.arange(z.min()+6,z.max()-4,3.);E=bord_med(n,c,zz);E=np.stack([rempl(E[:,0],3.),rempl(E[:,1],3.)],1);D=lat_droit(c,zz,None);E[:,0]=np.maximum(E[:,0],D[:,0]+1);return ruban(c,zz,E,D,14)
def apo_transverse(c):
    n='musculus_transversus_abdominis';z=P[f'{n}_{c}/v'][:,2];zz=np.arange(z.min()+6,z.max()-4,3.);E=bord_med(n,c,zz);E=np.stack([rempl(E[:,0],3.),rempl(E[:,1],3.)],1);D=lat_droit(c,zz,False);D[:,1]+=.7;w=E[:,0]<D[:,0]+1;E[w,0]=D[w,0]+1;return ruban(c,zz,E,D,14)
def transversalis(c):
    """face profonde de la paroi : rayon intérieur des muscles autour de l'axe du ventre"""
    zz=np.arange(-838,-598,3.);T=np.radians(np.arange(4,150,2.2));C=(0,-15);p=np.concatenate([surf(f'musculus_{n}',c) for n in('transversus_abdominis','obliquus_internus_abdominis','obliquus_externus_abdominis')]+[droit(c)]);x=SG(c)*p[:,0]-C[0];y=-(p[:,1]-C[1]);a=np.arctan2(x,y);r=np.hypot(x,y);R=np.full((len(zz),len(T)),np.nan)
    for i,z in enumerate(zz):
        m=np.abs(p[:,2]-z)<2.5;am,rm=a[m],r[m]
        for j,t in enumerate(T):
            q=rm[np.abs(am-t)<.03]
            if len(q)>4:R[i,j]=q.min()
    has=np.isfinite(R);ok=nd.binary_closing(np.pad(has,12,mode='edge'),iterations=8)[12:-12,12:-12];lim=np.array([np.where(o)[0].max() if o.any() else 0 for o in ok]);lim=nd.gaussian_filter1d(nd.median_filter(lim,9).astype(float),3);ok=np.arange(len(T))[None]<=lim[:,None]
    R=rempl(R,2.)-1.6;G=np.stack([SG(c)*(C[0]+R*np.sin(T)),C[1]-R*np.cos(T),np.repeat(zz[:,None],len(T),1)],-1);return grille(G,ok)
def erectoris(c):
    """lame tendineuse postérieure : face arrière des muscles érecteurs, de L2 au sacrum"""
    zz=np.arange(-818,-640,3.);p=np.concatenate([surf(n,c) for n in('musculus_longissimus_thoracis','musculus_iliocostalis','musculi_transversospinales')]);x=SG(c)*p[:,0];L=np.interp(zz,[-818,-800,-770,-745,-700,-640],[22,34,46,58,60,40]);s=np.linspace(0,1,34);X=3+(L[:,None]-3)*s[None];Y=np.full(X.shape,np.nan)
    for i,z in enumerate(zz):
        m=np.abs(p[:,2]-z)<2.5
        for j,a in enumerate(X[i]):
            q=p[m,1][np.abs(x[m]-a)<2.2]
            if len(q)>3:Y[i,j]=q.max()
    G=np.stack([SG(c)*X,rempl(Y,2.)+.1,np.repeat(zz[:,None],34,1)],-1);return grille(G)
def dentele(c):
    n='musculus_serratus_posterior_inferior';p=surf(n,c);x=SG(c)*p[:,0];zz=np.arange(p[:,2].min()+4,p[:,2].max()-3,3.);e=np.concatenate([surf(q,c) for q in('musculus_longissimus_thoracis','musculus_iliocostalis','musculi_transversospinales')]);ex=SG(c)*e[:,0];X0=[];Y0=[]
    for z in zz:
        m=np.abs(p[:,2]-z)<2.5;q=np.argsort(x[m])[:15];X0.append(x[m][q].mean() if m.sum()>30 else np.nan);Y0.append(p[m,1][q].mean() if m.sum()>30 else np.nan)
    X0,Y0=rempl(X0,4.),rempl(Y0,4.);s=np.linspace(0,1,40)[None,:];X=X0[:,None]*(1-s)+2.5*s;Y=np.full(X.shape,np.nan)
    for i,z in enumerate(zz):
        m=np.abs(e[:,2]-z)<2.5
        for j,a in enumerate(X[i]):
            q=e[m,1][np.abs(ex[m]-a)<2.2]
            if len(q)>3 and j>3:Y[i,j]=q.max()+.6
        Y[i,:2]=Y0[i]
    return grille(np.stack([SG(c)*X,rempl(Y,1.8),np.repeat(zz[:,None]-0.,40,1)],-1))
NOM=dict(lamina_anterior='lamina_anterior_vaginae_musculi_recti_abdominis',lamina_posterior='lamina_posterior_vaginae_musculi_recti_abdominis',linea_alba='linea_alba',apo_externe='aponeurosis_musculi_obliqui_externi_abdominis',apo_interne='aponeurosis_musculi_obliqui_interni_abdominis',apo_transverse='aponeurosis_musculi_transversi_abdominis',transversalis='fascia_transversalis',erectoris='aponeurosis_erectoris_spinae',dentele='aponeurosis_musculi_serrati_posterioris_inferioris')
def faire_(a):
    k,c=a;v,t=globals()[k](c);return NOM[k]+(f'_{c}' if c else ''),lisse_o(v,t,20)[0].astype('f4'),t.astype('i4')
if __name__=='__main__':
    J=[(k,c) for k in NOM for c in(('dx','sn') if k!='linea_alba' else (None,))]
    with ProcessPoolExecutor(5) as Q:R_=list(Q.map(faire_,J))
    np.savez('/tmp/mus/nappes_p.npz',**{n+s:x for n,v,t in R_ for s,x in(('/v',v),('/t',t))})
    for n,v,t in R_:print(n,len(v),v.min(0).round(),v.max(0).round())
