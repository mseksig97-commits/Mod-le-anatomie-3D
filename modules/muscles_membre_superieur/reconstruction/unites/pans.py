"""Pans du tronc : comble les trous de l'oblique externe et du grand dorsal, prolonge le droit de l'abdomen et la gaine jusqu'aux cartilages 5 à 7.
Travail en coordonnées cylindriques autour de l'axe du tronc, puis réunion avec le relief existant. pans.py <dossier> (modifie sur place)"""
import sys,numpy as np,open3d as o3d,edt
from scipy import ndimage as nd
from scipy.spatial import cKDTree as K
from skimage.measure import marching_cubes as mc
import fast_simplification as fs
D=sys.argv[1];H=.8;DT=np.radians(.7);DZ=1.5;TH=np.arange(-np.pi,np.pi,DT)   # angle 0 : avant
O=dict(np.load('/tmp/ep/lisse.npz'));C0=np.array([0.,-5.])
from champ import champ
def scene(L):
    s=o3d.t.geometry.RaycastingScene()
    for v,t in L:s.add_triangles(np.asarray(v,'f4'),np.asarray(t).astype('u4'))
    return s
def rayons(s,Z,dehors):
    t,z=np.meshgrid(TH,Z,indexing='ij');u=np.stack([np.sin(t),-np.cos(t),0*t],-1);c=np.concatenate([np.broadcast_to(C0,(*t.shape,2)),z[...,None]],-1)
    R=np.concatenate([c+u*400,-u],-1) if dehors else np.concatenate([c,u],-1);h=s.cast_rays(R.astype('f4'))['t_hit'].numpy();return (400-h) if dehors else h
def cote(sg,cs):
    sd=np.sign(np.sin(TH))[:,None]==sg;out={}
    os_=[(O[k],O[k[:-1]+'t']) for k in O if k.endswith('/v') and ('cost' in k or 'stern' in k or 'xiph' in k or 'coxae' in k or 'verteb' in k)]
    Z=np.arange(-930,-440,DZ);sup=np.nan_to_num(rayons(scene(os_),Z,1),neginf=0,posinf=0);sup[~np.isfinite(sup)]=0
    M={}
    for n in('rectus_abdominis','obliquus_externus_abdominis','latissimus_dorsi','obliquus_internus_abdominis','transversus_abdominis','serratus_anterior','longissimus_thoracis','iliocostalis'):
        z=dict(np.load(f'{D}/musculus_{n}_{cs}.npz'));M[n]=z
    x=np.sin(TH)[:,None]
    def carte(z):
        s=scene([(z['v'],z['t'])]);ro=rayons(s,Z,1);ri=rayons(s,Z,0);ok=np.isfinite(ro)&np.isfinite(ri)&(ro>10);return np.where(ok,ro,0),np.where(ok,ri,0),ok
    def combler(ro,ri,ok,but,ep0,support,lisse=2.5,appui=None):
        """prolonge r extérieur et épaisseur de ok à but, au-dessus du support"""
        e=np.clip(ro-ri,1.2,None);i=nd.distance_transform_edt(~ok,return_distances=False,return_indices=True);A,B=e[tuple(i)],ri[tuple(i)];f=but&~ok;d=nd.distance_transform_edt(~ok)
        if ep0 is not None:A=np.where(f,A+(ep0-A)*np.clip(d*DZ/12,0,1),A)
        if appui is not None:B=np.where(f&appui,support+.6,B)
        for _ in range(2500):
            for Q in(A,B):Q[f]=((np.roll(Q,1,0)+np.roll(Q,-1,0)+np.roll(Q,1,1)+np.roll(Q,-1,1))/4)[f]
            B[f]=np.maximum(B,support+.6)[f]
            if appui is not None:B[f&appui]=(support+.6)[f&appui]
        w=nd.gaussian_filter((but|ok).astype(float),lisse)+1e-6;B2=nd.gaussian_filter(np.where(but|ok,B,0.),lisse)/w;B=np.where(f,np.maximum(B2,support+.3),B);return B+A,B
    def reunir(z,ro,ri,reg,n,teinte=None):
        """réunit le pan (région reg) au relief sur une grille fine"""
        v=z['v'];I=np.argwhere(reg);r=ro[reg];P=np.stack([C0[0]+np.sin(TH[I[:,0]])*r,C0[1]-np.cos(TH[I[:,0]])*r,Z[I[:,1]]],1)
        lo=np.minimum(v.min(0),P.min(0))-4;hi=np.maximum(v.max(0),P.max(0))+4;n3=np.ceil((hi-lo)/H).astype(int);w=champ(scene([(v,z['t'])]),lo,n3,H)
        g=[lo[i]+np.arange(n3[i])*H for i in range(3)];X_,Y_=np.meshgrid(g[0],g[1],indexing='ij');bord=(nd.distance_transform_edt(reg)-nd.distance_transform_edt(~reg))*DZ
        it=((np.arctan2(X_-C0[0],-(Y_-C0[1]))-TH[0])/DT)%len(TH);rr=np.hypot(X_-C0[0],Y_-C0[1]);i_=nd.distance_transform_edt(~reg,return_distances=False,return_indices=True);ro_,ri_=ro[tuple(i_)],ri[tuple(i_)]
        # pente du pan, pour une distance vraie
        gz=np.gradient(nd.gaussian_filter(ro_,2),DZ,axis=1);gt=np.gradient(nd.gaussian_filter(ro_,2),axis=0)/(DT*np.maximum(ro_,30));co=1/np.sqrt(1+gz**2+gt**2)
        for k in range(n3[2]):
            kz=(g[2][k]-Z[0])/DZ
            if not 0<=kz<len(Z)-1:continue
            f=lambda m:nd.map_coordinates(m,[it,np.full(it.shape,kz)],order=1,mode='nearest');ed=f(bord);j=ed>-4
            if not j.any():continue
            m_=(f(ro_)+f(ri_))/2;h=np.maximum((f(ro_)-f(ri_))/2,1.1)/np.maximum(f(co),.4)*np.sqrt(np.clip(ed/3.,0,1));w[:,:,k]=np.maximum(w[:,:,k],np.where(j,np.minimum((h-np.abs(rr-m_))*f(co),ed+1),-4.5).clip(-4.5,4.5))
        w=nd.gaussian_filter(w,1.);V_,T_,_,_=mc(w,0,spacing=(H,)*3);V_+=lo
        V_,T_=fs.simplify(V_.astype('f4'),T_.astype('i4')[:,::-1],target_count=min(len(T_),240000),agg=3);q=V_[T_]
        if np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))<0:T_=T_[:,::-1]
        from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc
        l=cc(coo_matrix((np.ones(3*len(T_)),(T_.ravel(),np.roll(T_,1,1).ravel())),shape=(len(V_),)*2),False)[1];c=np.bincount(l);keep=c[l]>.02*len(V_);j=np.cumsum(keep)-1;T_=j[T_[keep[T_[:,0]]]];V_=V_[keep]
        d,i=K(v).query(V_,k=4);w=1/(d+.2);w/=w.sum(1,keepdims=True);T=(z['T'][i]*w).sum(1);p=(z['p'][i]*w[...,None]).sum(1)
        if teinte is not None:T=teinte(V_,T,d[:,0])
        R=dict(z);R.update(v=V_.astype('f4'),t=T_.astype('i4'),T=T.astype('f4'),p=p.astype('f4'));np.savez(f'{D}/musculus_{n}_{cs}.npz',**{k:R[k] for k in('v','t','T','p')});print(cs,n,'ajout',round(float((reg).sum()*DZ*DT*110/100)),'cm2',flush=True)
    # droit de l'abdomen
    ro,ri,ok=carte(M['rectus_abdominis']);zz=Z[None];X=x*np.where(ro>0,ro,nd.maximum_filter(sup,3))
    X=np.sin(TH)[:,None]*np.maximum(sup,80);av=np.cos(TH)[:,None]>0;xa=X*sg
    haut=-487+(np.clip(xa,8,70)-8)*.5
    ext=av&sd&(xa>8)&(xa<74-np.clip(-505-zz,0,60)*0)&(zz>-545)&(zz<haut);but=ok|ext;but=nd.binary_closing(np.pad(but,20),iterations=12)[20:-20,20:-20]&sd&(zz<haut+2)|ok
    sm=lambda s:np.maximum(s,nd.gaussian_filter(nd.maximum_filter(s,(5,7)),2.))
    S1=sm(np.where(av,sup,0));RO,RI=combler(ro,ri,ok,but,7.,S1,appui=zz>haut-14);reg=nd.binary_dilation(but&~ok,iterations=3)&(but|ok);reunir(M['rectus_abdominis'],RO,RI,reg,'rectus_abdominis',lambda V,T,d:np.where(V[:,2]>-520,np.clip((V[:,2]-(-494+(np.abs(V[:,0])-8)*.5))/8,0,1),T))
    Rr=np.where(but,RO,0)
    # oblique externe : devant le droit
    ro,ri,ok=carte(M['obliquus_externus_abdominis']);cible=ok|(but&(zz>-890));cible=nd.binary_closing(np.pad(cible,30),iterations=22)[30:-30,30:-30]&sd;cible=nd.binary_fill_holes(cible)|ok
    cible&=~((np.cos(TH)[:,None]<-.2)&~ok);S2=np.maximum(sm(sup),nd.gaussian_filter(nd.maximum_filter(Rr,5),1.5));RO,RI=combler(ro,ri,ok,cible,2.6,S2,appui=(zz>haut-12)&(xa<80))
    reg=nd.binary_dilation(cible&~ok,iterations=3)&cible
    def te(V,T,d):
        xa=V[:,0]*sg;return np.where((d>4)&(V[:,2]>-560),np.clip((78-xa)/14+.0,0,1),T)
    reunir(M['obliquus_externus_abdominis'],RO,RI,reg,'obliquus_externus_abdominis',te)
    # grand dorsal et aponévrose dorsale
    ro,ri,ok=carte(M['latissimus_dorsi']);bas=zz<-500;c=nd.binary_closing(np.pad(ok&bas,30),iterations=20)[30:-30,30:-30];c=(nd.binary_fill_holes(c)&bas&sd)|ok
    prof=np.zeros_like(ro)
    for n in('longissimus_thoracis','iliocostalis','serratus_anterior'):a,_,k=carte(M[n]);prof=np.maximum(prof,np.where(k,a,0))
    RO,RI=combler(ro,ri,ok,c,2.4,np.maximum(sm(sup),nd.gaussian_filter(prof,1.)));reg=nd.binary_dilation(c&~ok,iterations=3)&c;reunir(M['latissimus_dorsi'],RO,RI,reg,'latissimus_dorsi')
if __name__=='__main__':cote(*((-1,'dx') if sys.argv[2]=='dx' else (1,'sn')))
