"""Muscles larges de l'abdomen refaits en trois nappes continues et superposées : oblique externe, oblique interne, transverse.
Limites tirées des os du modèle (côtes, crête iliaque, épine iliaque antéro-supérieure, tubercule pubien) et de descriptions ; épaisseur = médiane de la pièce relevée.
Coordonnées cylindriques autour de l'axe du tronc. larges.py <finis.npz> <sortie.npz> [image]"""
import sys,json,numpy as np,open3d as o3d
from scipy import ndimage as nd
from matplotlib.path import Path
from champ import scene
F=np.load(sys.argv[1]);O=np.load('/tmp/ep/lisse.npz');RE=json.load(open('/tmp/web/p/reliefs.json'))
C0=np.array([0.,-5.]);DT=np.radians(.7);DZ=1.5;A=(np.arange(int(np.pi/DT))+.5)*DT;Z=np.arange(-940,-398,DZ);RB=130.;import os;GONFLE=float(os.environ.get('GONFLE',.25))
sst=lambda x:np.clip(x,0,1)**2*(3-2*np.clip(x,0,1))
def os_(f):return [(O[k],O[k[:-1]+'t']) for k in O.files if k.endswith('/v') and f(k[:-2])]
def rayons(L,sg,dehors=True):
    """rayon de la première surface rencontrée, de dehors ou depuis l'axe ; nan si rien"""
    a,z=np.meshgrid(A,Z,indexing='ij');u=np.stack([sg*np.sin(a),-np.cos(a),0*a],-1);c=np.concatenate([np.broadcast_to(C0,(*a.shape,2)),z[...,None]],-1)
    R=np.concatenate([c+u*400,-u],-1) if dehors else np.concatenate([c,u],-1);h=scene(L).cast_rays(o3d.core.Tensor(R.astype('f4')))['t_hit'].numpy();r=(400-h) if dehors else h
    return np.where(np.isfinite(r)&(r>15)&(r<390),r,np.nan)
def remplir(M,ok,but,n=3000):
    """prolonge M de ok à but (moyenne des voisins)"""
    i=nd.distance_transform_edt(~ok,return_distances=False,return_indices=True);B=M[tuple(i)].copy();f=but&~ok
    for _ in range(n):B[f]=((np.roll(B,1,0)+np.roll(B,-1,0)+np.roll(B,1,1)+np.roll(B,-1,1))/4)[f]
    return B
def lisse(M,m,s=2.):
    w=nd.gaussian_filter(m.astype(float),s)+1e-6;return np.where(m,nd.gaussian_filter(np.where(m,M,0.),s)/w,M)
def nappe(m,Rc,e,T,pf,sg,appui=None):
    """maillage fermé d'une nappe : faces externe et interne sur la grille, bord cousu"""
    m=nd.binary_opening(m,np.ones((3,3)));m=nd.binary_fill_holes(m);C=m[:-1,:-1]&m[1:,:-1]&m[:-1,1:]&m[1:,1:]
    for _ in range(4):
        d1=C[:-1,:-1]&C[1:,1:]&~C[1:,:-1]&~C[:-1,1:];d2=C[1:,:-1]&C[:-1,1:]&~C[:-1,:-1]&~C[1:,1:];C[:-1,:-1]|=d1|d2;C[1:,1:]|=d1|d2;C[1:,:-1]|=d1|d2;C[:-1,1:]|=d1|d2
    l,n=nd.label(C);C=l==(np.bincount(l.ravel())[1:].argmax()+1);N=np.zeros(m.shape,bool);N[:-1,:-1]|=C;N[1:,:-1]|=C;N[:-1,1:]|=C;N[1:,1:]|=C
    d=nd.distance_transform_edt(N)*1.55;e0=e;e=1.+(np.maximum(e,1.)-1.)*sst(d/7.);Rc=Rc-(e0-e)/2*appui if appui is not None else Rc;ix=np.full(m.shape,-1);k=N.sum();ix[N]=np.arange(k);a,z=np.meshgrid(A,Z,indexing='ij')
    def P(r):return np.stack([C0[0]+sg*np.sin(a[N])*r[N],C0[1]-np.cos(a[N])*r[N],z[N]],1)
    V=np.concatenate([P(Rc+e/2),P(Rc-e/2)]);i,j=np.nonzero(C);q=np.stack([ix[i,j],ix[i+1,j],ix[i+1,j+1],ix[i,j+1]],1);to=np.concatenate([q[:,[0,1,2]],q[:,[0,2,3]]])
    E=np.concatenate([q[:,[0,1]],q[:,[1,2]],q[:,[2,3]],q[:,[3,0]]]);key=E[:,0].astype(np.int64)*k+E[:,1];rev=E[:,1].astype(np.int64)*k+E[:,0];b=E[~np.isin(key,rev)];u,v=b[:,0],b[:,1]
    nx=np.full(k,-1);pv=np.full(k,-1);nx[u]=v;pv[v]=u;bb=np.flatnonzero((nx>=0)&(pv>=0))                      # bord adouci : chaque point du bord vers le milieu de ses deux voisins
    for _ in range(6):
        for o_ in(0,k):V[bb+o_]=.5*V[bb+o_]+.25*(V[nx[bb]+o_]+V[pv[bb]+o_])
    t=np.concatenate([to,to[:,::-1]+k,np.stack([v,u,u+k],1),np.stack([v,u+k,v+k],1)]);qq=V[t]
    if np.einsum('ij,ij->',qq[:,0],np.cross(qq[:,1],qq[:,2]))<0:t=t[:,::-1]
    return dict(v=V.astype('f4'),t=t.astype('i4'),T=np.tile(T[N],2).astype('f4'),p=np.tile(pf[N],(2,1)).astype('f4')),N
def cote(sg,cs):
    a,z=np.meshgrid(A,Z,indexing='ij');X=a*RB
    def carte(n):
        v,t=F[f'musculus_{n}_{cs}/v'],F[f'musculus_{n}_{cs}/t'];ro=rayons([(v,t)],sg);ri=rayons([(v,t)],sg,False);return ro,ri,np.isfinite(ro)&np.isfinite(ri)&(ro>ri)
    cage=lambda k:('costa_' in k or 'cartilago_costalis' in k) and k.endswith(cs) or 'sterni' in k or 'xiphoid' in k
    ko=rayons(os_(cage),sg);ki=rayons(os_(cage),sg,False);co=rayons(os_(lambda k:k=='os_coxae_'+cs),sg);ci=rayons(os_(lambda k:k=='os_coxae_'+cs),sg,False)
    # rebord costal : point le plus bas de la cage pour chaque angle
    has=np.isfinite(ko);zcm=np.where(has.any(1),Z[np.argmax(has,1)],np.nan);zcm=nd.gaussian_filter1d(nd.median_filter(zcm,7),2.5);izc=np.clip(((zcm-Z[0])/DZ).astype(int)+2,0,len(Z)-1)
    def au_bord(M,dz=0):
        r=np.array([np.nanmedian(M[i,max(0,izc[i]+dz-1):izc[i]+dz+4]) if np.isfinite(M[i,max(0,izc[i]+dz-1):izc[i]+dz+4]).any() else np.nan for i in range(len(A))]);o=np.isfinite(r);return nd.gaussian_filter1d(np.interp(A,A[o],r[o]),2)
    rmo,rmi=au_bord(ko),au_bord(ki)
    # crête iliaque et ligne inguinale
    R_=RE['os_coxae_'+cs];pt=lambda s:np.array(next(x for x in R_ if s in x['la'])['p']).reshape(-1,4)[:,:3].mean(0);asis,tub=pt('Spina iliaca anterior superior'),pt('Tuberculum pubicum')
    cyl=lambda p:(np.arctan2(sg*(p[...,0]-C0[0]),-(p[...,1]-C0[1])),p[...,2],np.hypot(p[...,0]-C0[0],p[...,1]-C0[1]))
    L=tub+(asis-tub)*np.linspace(0,1,60)[:,None];la,lz,lr=cyl(L);aA=la[-1];hc=np.isfinite(co);zic=np.where(hc.any(1),Z[len(Z)-1-np.argmax(hc[:,::-1],1)],np.nan)
    zlow=np.where(A<aA,np.interp(A,la,lz),zic);o=np.isfinite(zlow);zlow=np.interp(A,A[o],zlow[o]);zlow=np.where(A<aA,zlow,np.maximum(nd.gaussian_filter1d(zlow,2),zlow-1));rlig=np.interp(A,la,lr)
    icr=np.clip(((zlow-Z[0])/DZ).astype(int)-3,0,len(Z)-1);rco=np.array([np.nanmax(co[i,max(0,icr[i]-4):icr[i]+1]) if np.isfinite(co[i,max(0,icr[i]-4):icr[i]+1]).any() else np.nan for i in range(len(A))]);rci=np.array([np.nanmin(ci[i,max(0,icr[i]-4):icr[i]+1]) if np.isfinite(ci[i,max(0,icr[i]-4):icr[i]+1]).any() else np.nan for i in range(len(A))])
    for r in(rco,rci):o=np.isfinite(r)&(A>=aA);r[:]=nd.gaussian_filter1d(np.interp(A,A[o],r[o]),2)
    rci=np.minimum(rci,rco-5)
    # digitations : extrémité antérieure de chaque côte osseuse, de la 5e à la 12e
    Tk=[]
    for k in range(5,13):
        m=np.isfinite(rayons(os_(lambda n:n==f'costa_{k:02d}_{cs}'),sg));cols=np.flatnonzero(m.sum(1)>1);a0=cols[0];zc=lambda i:(Z[None]*m[i]).sum()/m[i].sum();i=min(a0+int({9:48,10:52,11:44,12:14}.get(k,38)/RB/DT),cols[-1]);Tk.append((A[i],zc(i)+7))
    zx=O['processus_xiphoideus/v'][:,2].mean();poly=[(0,zx+4)]
    for k,(ta,tz) in enumerate(Tk):
        poly.append((ta,tz))
        if k<7:poly.append((ta-10/RB,(tz+Tk[k+1][1])/2-3))
    v=F[f'musculus_iliocostalis_{cs}/v'];q=v[(v[:,2]<-640)&(v[:,2]>-730)];aES=np.percentile(cyl(q)[0],3);aTA=aES-.03;aOI=aTA-.07;aP=min(Tk[-1][0]-.02,aOI-.1);print(cs,'digitations (deg)',[round(np.degrees(x)) for x,_ in Tk]);poly+=[(aP,np.interp(aP,A,zlow))]+[(x,np.interp(x,A,zlow)+.3) for x in A[A<aP][::-1]]+[(0,zlow[0])]
    mOE=Path(poly).contains_points(np.stack([a.ravel(),z.ravel()],1)).reshape(a.shape)
    # pièces relevées : face externe, épaisseurs, bord latéral du droit, bord médial
    ro,ri,ok=carte('obliquus_externus_abdominis');rro,rri,rok=carte('rectus_abdominis');ep={}
    for n in('obliquus_internus_abdominis','transversus_abdominis'):b,c,k=carte(n);ep[n]=float(np.median((b-c)[k&(nd.distance_transform_edt(k)>5)]))
    lat=ok&(X>95)&(z<zcm[:,None]-25)&(z>zlow[:,None]+35);ep['oe']=float(np.median((ro-ri)[lat]));print(cs,'épaisseurs relevées mm',{k:round(v,1) for k,v in ep.items()})
    hr=rok.any(0);ar=np.where(hr,A[len(A)-1-np.argmax(rok[::-1],0)],np.nan);o=np.isfinite(ar);ar=nd.gaussian_filter1d(np.interp(Z,Z[o],ar[o]),4)                       # bord latéral du droit (angle) selon z
    v=F[f'musculus_obliquus_externus_abdominis_{cs}/v'];xm=np.full(len(Z),np.nan)
    for i,zz in enumerate(Z):
        q=np.abs(v[(np.abs(v[:,2]-zz)<2)&(v[:,1]<-55),0])
        if len(q)>8:xm[i]=np.sort(q)[:6].mean()
    o=np.isfinite(xm);xm=np.clip(nd.gaussian_filter1d(np.interp(Z,Z[o],xm[o]),4),1.5,6)
    # --- paroi tendue : la ligne blanche est la droite qui va de la pointe du processus xiphoïde au bord supérieur de la symphyse pubienne ;
    # la nappe moyenne (plan de la ligne blanche, milieu des muscles droits, milieu de l'oblique interne) est tendue entre cette droite, le rebord costal, la crête iliaque et la ligne inguinale
    abd=ok&(z<zcm[:,None]-6)&(nd.distance_transform_edt(ok)>3);tout0=(z>zlow[:,None]-5)&(z<zcm[:,None]+25)&(a<aTA+.3)
    Rv=lisse(remplir(np.where(abd,nd.median_filter(np.where(ok,ro,0),5),0),abd,tout0,1500),tout0,5.)-ep['oe']-.5-ep['obliquus_internus_abdominis']/2
    xv=O['processus_xiphoideus/v'];tp=xv[xv[:,2]<xv[:,2].min()+4].mean(0);sy=[]
    for c_ in('dx','sn'):
        pc=O[f'os_coxae_{c_}/v'];pc=pc[np.abs(pc[:,0])<12];sy.append([(pc[pc[:,2].argmax(),1]+pc[:,1].min())/2,pc[:,2].max()])
    sy=np.mean(sy,0);rT,zT,rS,zS=C0[1]-tp[1],tp[2],C0[1]-sy[0],sy[1];rl=np.interp(Z,[zS,zT],[rS,rT]);print(cs,'ligne blanche : xiphoïde y',round(tp[1],1),'z',round(zT),' symphyse y',round(sy[0],1),'z',round(zS))
    Dm=(z<zcm[:,None])&(z>zlow[:,None])&(a<aOI);B=np.where(z>=zcm[:,None],((rmo+rmi)/2)[:,None],np.where(A>=aA,rco-3.8,rlig-2.4)[:,None]);B=np.where(a>=aOI-.05,Rv,B);B[0]=rl;B[0,Z>zT]=rT;B[0,Z<zS]=rS;libre=Dm&(a<aOI-.05);libre[0]=False
    import scipy.sparse as sp
    from pypardiso import spsolve
    idx=-np.ones(B.shape,int);n=libre.sum();idx[libre]=np.arange(n);I,J=np.nonzero(libre);vals=[B,np.sin(a)*B,-np.cos(a)*B];rhs=[np.zeros(n) for _ in vals];rw=[];cl=[]
    for di,dj in((1,0),(-1,0),(0,1),(0,-1)):
        ii,jj=I+di,J+dj;f=libre[ii,jj];rw.append(idx[I,J][f]);cl.append(idx[ii,jj][f])
        for b_,V_ in zip(rhs,vals):np.add.at(b_,idx[I,J][~f],V_[ii,jj][~f])
    rw=np.concatenate(rw);cl=np.concatenate(cl);Mx=sp.csr_matrix((np.concatenate([-np.ones(len(rw)),4*np.ones(n)]),(np.concatenate([rw,np.arange(n)]),np.concatenate([cl,np.arange(n)]))),shape=(n,n));sol=[]
    for b_,V_ in zip(rhs,vals):W_=V_.copy();W_[libre]=spsolve(Mx,b_);sol.append(W_)
    al_=np.maximum.accumulate(np.arctan2(sol[1],-sol[2]),0)+np.arange(len(A))[:,None]*1e-9;ro_=np.hypot(sol[1],sol[2]);Rt=np.stack([np.interp(A,al_[:,j],ro_[:,j]) for j in range(len(Z))],1)
    Rm=np.where(Dm,(1-GONFLE)*Rt+GONFLE*sol[0],B);Rm[1:]=lisse(Rm,np.ones(Rm.shape,bool),1.2)[1:]
    for zz in(-600,-700,-780,-860):
        j=int((zz-Z[0])/DZ);print(cs,'z',zz,'nappe moyenne (x,y) :',[(round(float(np.sin(A[i])*Rm[i,j])),round(float(C0[1]-np.cos(A[i])*Rm[i,j]))) for i in range(0,150,18)],'ancienne y au milieu',round(float(C0[1]-Rv[0,j])))
    # muscle droit : même pièce, reposée sur la nappe moyenne ; largeur gardée (longueur d'arc), épaisseur et relief gardés ; rien ne bouge sur les côtes ni au pubis
    kr=f'musculus_rectus_abdominis_{cs}';vr=F[kr+'/v'];Rco=remplir(np.where(rok,(rro+rri)/2,0),rok,nd.binary_dilation(rok,iterations=40),300);Rco=nd.gaussian_filter(Rco,4.)
    arc=lambda R_:np.cumsum(np.hypot(R_,np.gradient(R_,DT,axis=0))*DT,0);so,sn_=arc(Rco),arc(Rm);Ap=np.stack([np.interp(so[:,j],sn_[:,j],A) for j in range(len(Z))],1)
    Wt=nd.gaussian_filter(sst((zcm[:,None]-z)/40)*sst((z-vr[:,2].min())/25),3.);dA=Wt*(Ap-a);dR=Wt*(np.stack([np.interp(Ap[:,j],A,Rm[:,j]) for j in range(len(Z))],1)-Rco)
    def tordre(v):
        v=np.asarray(v,float);x_=sg*(v[:,0]-C0[0]);y_=v[:,1]-C0[1];al=np.arctan2(x_,-y_);s_=np.where(al<0,-1.,1.);al=np.abs(al);r_=np.hypot(x_,y_);co=[al/DT-.5,(v[:,2]-Z[0])/DZ]
        al2=(al+nd.map_coordinates(dA,co,order=1,mode='nearest'))*s_;r2=r_+nd.map_coordinates(dR,co,order=1,mode='nearest');return np.stack([C0[0]+sg*np.sin(al2)*r2,C0[1]-np.cos(al2)*r2,v[:,2]],1).astype('f4')
    vn=tordre(vr).astype(float);zc_=np.arange(vn[:,2].min(),vn[:,2].max(),3.);me=np.array([(sg*vn[np.abs(vn[:,2]-q_)<3,0]).min() for q_ in zc_]);me=nd.gaussian_filter1d(me,3)   # bord médial du droit ramené à côté de la ligne blanche, à égale distance des deux côtés
    dec=np.clip(np.interp(zc_,Z,xm)+1.3-me,-6,8)*sst((zT+10-zc_)/30)*sst((zc_-zS)/40);mz=np.interp(vn[:,2],zc_,me);vn[:,0]+=sg*np.interp(vn[:,2],zc_,dec)*sst(1-(sg*vn[:,0]-mz)/40);vn=vn.astype('f4');print(cs,'bord médial du droit décalé de',round(float(dec.min()),1),'à',round(float(dec.max()),1),'mm')
    json.dump(dict(yT=float(tp[1]),zT=float(zT),yS=float(sy[0]),zS=float(zS)),open('ligne_tendue.json','w'))
    print(cs,'muscle droit déplacé de',round(float(np.linalg.norm(vn-vr,axis=1).max()),1),'mm au plus',flush=True);out={kr+'/v':vn,**{f'{kr}/{h}':F[f'{kr}/{h}'] for h in('t','T','p')},'_dA_'+cs:dA.astype('f4'),'_dR_'+cs:dR.astype('f4')}
    rro,rri=rayons([(vn,F[kr+'/t'])],sg),rayons([(vn,F[kr+'/t'])],sg,False);rok=np.isfinite(rro)&np.isfinite(rri)&(rro>rri)
    hr=rok.any(0);ar0=ar.copy();ar=np.where(hr,A[len(A)-1-np.argmax(rok[::-1],0)],np.nan);o=np.isfinite(ar);ar=nd.gaussian_filter1d(np.interp(Z,Z[o],ar[o]),4);out['_wl_'+cs]=sst((ar0[None]+30/RB-a)*RB/30).astype('f4')
    # teinte de l'oblique externe : chair en dehors d'une ligne parallèle au bord du droit, rejoignant l'épine iliaque ; rien de charnu sous l'épine
    zA=asis[2];ab=np.where(Z>zA+70,ar+14/RB,np.interp(Z,[zA,zA+70],[aA+.02,np.interp(zA+70,Z,ar)+14/RB]));T1=np.maximum(sst((ab[None]-a)*RB/7+.5),sst((zA+6-z)/8))
    e1=1.6+(ep['oe']-1.6)*(1-T1);w=sst((z-zcm[:,None])/20);e1=e1*(1-w)+np.minimum(e1,4.)*w
    # appui : cage fermée d'un espace à l'autre, et droit de l'abdomen
    S=np.where(np.isfinite(ko),ko,0);S=nd.grey_closing(S,size=(3,19));S=np.maximum(S,np.where(rok,rro,0));S=np.maximum(S,nd.gaussian_filter(S,1.2)*(S>0));sup=S>0
    tout=nd.binary_dilation(mOE,iterations=40)|(a<aP+.6)&(z>zlow[:,None]-5)&(z<zcm[:,None]+25);
    Ro=Rm+(.5+ep['obliquus_internus_abdominis']/2)*nd.gaussian_filter(((z<zcm[:,None]+2.5)&(a>ar[None]+1/RB)&(a<aOI)).astype(float),5)+e1;Ro=np.where(sup,np.maximum(Ro,S+.4+e1),Ro);Ro=lisse(Ro,tout,1.5);Ro=np.where(sup,np.maximum(Ro,S+.4+e1),Ro);surcote=np.isfinite(ko)&(z>zcm[:,None]+3)&(a>ar[None]+28/RB);Ro=np.where(surcote,np.minimum(Ro,np.maximum(ko+.3,np.where(rok,rro+.4,0))+e1),Ro)
    mOE&=(Ro*np.sin(a)>=xm[None]-2.2)
    # vers la crête et le ligament inguinal : les trois nappes viennent se poser sur les lèvres de la crête
    wl=sst(1-(z-zlow[:,None])/22);cr=(A>=aA)[:,None]
    def poser(Rc,e,cible_crete,cible_lig,ef):
        c=np.where(cr,cible_crete[:,None],cible_lig[:,None]);return Rc*(1-wl)+c*wl,e*(1-wl)+ef*wl
    Rc1,E1=poser(Ro-e1/2,e1,rco-1.2,rlig,2.)
    pres=lambda m:nd.gaussian_filter(m.astype(float),5);e1s=e1*pres(mOE)
    # oblique interne : sous le rebord costal, de la ligne semi-lunaire au fascia thoraco-lombal
    mOI=(z<zcm[:,None]+2.5)&(z>zlow[:,None]+.3)&(a>ar[None]+1/RB)&(a<aOI)&(Ro*np.sin(a)>xm[None]+8);e2=np.full(a.shape,ep['obliquus_internus_abdominis']);T2=np.maximum(sst((ar[None]+14/RB-a)*RB/7+.5),0)
    e2=1.6+(e2-1.6)*(1-T2);Rc2=Ro-e1s-.5-e2/2;wm=sst(1-(zcm[:,None]-z)/14);Rc2=Rc2*(1-wm)+((rmo+rmi)/2)[:,None]*wm;E2=e2*(1-wm)+2.2*wm;Rc2,E2=poser(Rc2,E2,rco-3.8,rlig-2.4,2.2);e2s=e2*pres(mOI)
    # transverse : face interne des cartilages, crête, fascia thoraco-lombal ; aponévrose en avant et en arrière
    print(cs,'angles (deg) : épine',round(np.degrees(aA)),'12e côte',round(np.degrees(aP)),'bord post. OI',round(np.degrees(aOI)),'TA',round(np.degrees(aTA)))
    KI=np.where(np.isfinite(ki),ki,999);KI=nd.grey_opening(KI,size=(3,19));KI=np.where(KI>900,rmi[:,None],KI);KI=nd.gaussian_filter(KI,1.5)
    mTA=(z<zcm[:,None]+9)&(z>zlow[:,None]+.3)&(a>ar[None]+1/RB)&(a<aTA);ant=np.where(Z>zA+90,ar+3/RB,np.interp(Z,[zA,zA+90],[np.interp(zA,Z,ar)+30/RB,np.interp(zA+90,Z,ar)+3/RB]))
    T3=np.maximum(sst((ant[None]-a)*RB/7+.5),sst((a-aOI+.06)*RB/8));e3=1.6+(ep['transversus_abdominis']-1.6)*(1-T3);Rc3=Ro-e1s-.5-e2s-.5-e3/2;wm=np.where(z<zcm[:,None],sst(1-(zcm[:,None]-z)/16),1.);Rc3=Rc3*(1-wm)+(KI-.6-1.25)*wm;E3=e3*(1-wm)+2.5*wm
    Rc3,E3=poser(Rc3,E3,rco-6.4,rlig-4.8,2.)
    # fibres : éventail de l'oblique externe (vers le bas et le dedans), éventail de l'oblique interne depuis l'épine iliaque, transverse horizontal
    def pol(xf,zf,R=220.):s=np.arctan2(xf-X,zf-z)*R;return np.stack([s*sg,0*s,0*s+zf],-1)
    p1=pol(aP*RB+50,Tk[0][1]+70);p2=pol(aA*RB+45,zA-35);p3=np.stack([0*z+sg*100,0*z,z],-1)
    Rc1,E1,Rc2,E2,Rc3,E3=lisse(Rc1,mOE,1.5),lisse(E1,mOE,1.5),lisse(Rc2,mOI,1.5),lisse(E2,mOI,1.5),lisse(Rc3,mTA,1.5),lisse(E3,mTA,1.5)
    g=np.where(mOE&mOI,(Rc1-E1/2)-(Rc2+E2/2),9);print(cs,'écart mini OE/OI avant ordre',round(float(g.min()),1),'à',[round(float(x)) for x in(np.degrees(a[np.unravel_index(g.argmin(),g.shape)]),z[np.unravel_index(g.argmin(),g.shape)])]);Rc2=np.where(mOE,np.minimum(Rc2,Rc1-E1/2-.5-E2/2),Rc2)
    g=np.where(mTA&mOI,(Rc2-E2/2)-(Rc3+E3/2),9);print(cs,'écart mini OI/TA avant ordre',round(float(g.min()),1),'à',[round(float(x)) for x in(np.degrees(a[np.unravel_index(g.argmin(),g.shape)]),z[np.unravel_index(g.argmin(),g.shape)])]);Rc3=np.where(mOI,np.minimum(Rc3,Rc2-E2/2-.5-E3/2),Rc3)
    g=np.where(mTA&mOE&~mOI,(Rc1-E1/2)-(Rc3+E3/2),9);Rc3=np.where(mOE&~mOI,np.minimum(Rc3,Rc1-E1/2-.5-E3/2),Rc3)
    for n,m,Rc,E,T,p in(('obliquus_externus_abdominis',mOE,Rc1,E1,T1,p1),('obliquus_internus_abdominis',mOI,Rc2,E2,T2,p2),('transversus_abdominis',mTA,Rc3,E3,T3,p3)):
        q,N=nappe(m,Rc,E,T,p,sg,sup.astype(float) if 'externus' in n else None);vv=q['v'][q['t']].astype(float);vol=abs(np.einsum('ij,ij->',vv[:,0],np.cross(vv[:,1],vv[:,2])))/6000;print(cs,n,len(q['v']),'points',round(vol,1),'cm3',flush=True)
        for h in q:out[f'musculus_{n}_{cs}/{h}']=q[h]
    # dentelé antérieur : digitations basses ajoutées, des côtes 5 à 9 vers l'angle inférieur de la scapula, réunies à la pièce relevée
    import manifold3d as M
    from scipy.spatial import cKDTree as K
    k=f'musculus_serratus_anterior_{cs}';v0,t0=F[k+'/v'],F[k+'/t'];b,c,kk=carte('serratus_anterior');es=float(np.clip(np.median((b-c)[kk&(nd.distance_transform_edt(kk)>4)]),3,7));sc=O[f'scapula_{cs}/v'];I=sc[sc[:,2].argmin()];aI,zI,_=cyl(I)
    Sk=[(ta+5/RB,tz) for ta,tz in Tk[:5]];pol=[]
    for i,(ta,tz) in enumerate(Sk):
        pol.append((ta,tz))
        if i<4:pol.append((ta+16/RB,(tz+Sk[i+1][1])/2+3))
    pol+=[(aI+.05,zI-8),(aI+.05,zI+70),(Sk[0][0]+.1,Sk[0][1]+55)];mS=Path(pol).contains_points(np.stack([a.ravel(),z.ravel()],1)).reshape(a.shape)&sup
    Sr=nd.grey_closing(np.where(np.isfinite(ko),ko,0),size=(3,19));Sr=np.maximum(Sr,nd.gaussian_filter(Sr,1.2)*(Sr>0));ps=pol_=np.stack([np.arctan2(aI*RB-X,zI-z)*200*sg,0*z,0*z+zI],-1)
    q,N=nappe(mS,lisse(Sr+.4+es/2,mS,2.),np.full(a.shape,es),0*a,ps,sg);S_=lambda v,t:M.Manifold(M.Mesh(np.asarray(v,'f4'),np.asarray(t,'u4')));u=S_(v0,t0)+S_(q['v'],q['t']);D=u.decompose();D.sort(key=lambda x:-x.volume());o=D[0].to_mesh()
    V=np.asarray(o.vert_properties)[:,:3].astype('f4');d1,i1=K(v0).query(V);d2,i2=K(q['v']).query(V);w=d1<=d2+.5
    out[k+'/v']=V;out[k+'/t']=np.asarray(o.tri_verts).astype('i4');out[k+'/T']=np.where(w,F[k+'/T'][i1],0).astype('f4');out[k+'/p']=np.where(w[:,None],F[k+'/p'][i1],q['p'][i2]).astype('f4')
    print(cs,'dentelé antérieur',round(S_(v0,t0).volume()/1000,1),'->',round(D[0].volume()/1000,1),'cm3, morceaux',len(D),'épaisseur',round(es,1),flush=True)
    # dentelé postéro-inférieur : trous comblés à l'intérieur de son contour relevé
    k=f'musculus_serratus_posterior_inferior_{cs}';b,c,kk=carte('serratus_posterior_inferior');mP=nd.binary_fill_holes(nd.binary_closing(np.pad(kk,12),iterations=9)[12:-12,12:-12])|kk;ee=float(np.median((b-c)[kk]));Rp=remplir(np.where(kk,(b+c)/2,0),kk,mP,800)
    q,N=nappe(mP,lisse(Rp,mP,2.5),np.full(a.shape,ee),0*a,ps,sg);d,i=K(F[k+'/v']).query(q['v']);q['T']=F[k+'/T'][i];q['p']=F[k+'/p'][i];print(cs,'dentelé postéro-inférieur : surface',round(kk.sum()*DZ*DT*RB/100),'->',round(mP.sum()*DZ*DT*RB/100),'cm2, épaisseur',round(ee,1))
    for h in q:out[f'{k}/{h}']=q[h]
    dv=(a<ar[None]+2/RB)&(z<zcm[:,None]+20)&(z>zlow[:,None]-5);rin=remplir(np.where(rok,rri,0),rok,dv,400)-2.2;out[f'_ti_{cs}']=np.where(mTA,Rc3-E3/2,np.where(dv,rin,np.nan)).astype('f4');return out
if __name__=='__main__':
    R={};[R.update(cote(sg,cs)) for sg,cs in((-1,'dx'),(1,'sn'))];np.savez(sys.argv[2],**R)
