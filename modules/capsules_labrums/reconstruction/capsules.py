"""Labrums et capsules des grandes articulations ; usage : MAILLAGES=os.npz capsules.py sortie.pkl [filtre]
Une capsule est une nappe fermée tendue entre deux anneaux d'insertion et repoussée hors des os, des cartilages et des labrums."""
import sys,pickle,numpy as np;sys.path.insert(0,'/tmp/cp')
from lig import *
from lig import Z as ZZ
from scipy.optimize import least_squares
u1=lambda a:a/np.linalg.norm(a,axis=-1,keepdims=True)
def sphere(v,x0):
    f=least_squares(lambda p:np.linalg.norm(v-p[:3],axis=1)-p[3],x0,loss='soft_l1',f_scale=.3);return f.x[:3],f.x[3]
def tete(os,c):
    v=os_(f'{os}_{c}')[0];s=1 if c=='dx' else -1;q=v[v[:,2]>v[:,2].max()-(46 if os=='femur' else 40)]
    if os=='femur':z=np.load(f'/tmp/cp/lim_{c}.npz');return z['C'],float(z['R'])
    m=q[q[:,0]*s>(q[:,0]*s).max()-20];C,R=sphere(m,np.r_[m.mean(0)-[s*12,0,0],23]);
    for _ in range(3):k=(abs(np.linalg.norm(q-C,axis=1)-R)<1)&((q-C)[:,0]*s>-5);C,R=sphere(q[k],np.r_[C,R])
    return C,R
def base(ax):
    ax=u1(ax);b=u1(np.cross(ax,[0,1,0]) if abs(ax[1])<.9 else np.cross(ax,[1,0,0]));return ax,b,np.cross(ax,b)
NC=144;PH=np.arange(NC)*2*np.pi/NC
def per(ph,x,s=0):
    """valeurs x aux azimuts ph -> grille périodique, lissée"""
    o=np.argsort(ph);ph,x=ph[o],np.asarray(x)[o];ph=np.r_[ph-2*np.pi,ph,ph+2*np.pi];x=np.concatenate([x,x,x])
    y=np.stack([np.interp(PH,ph,x[:,i]) for i in range(x.shape[1])],1);return nd.gaussian_filter1d(y,s,axis=0,mode='wrap') if s else y
def bord(n,C,R,ax,r0,r1,tmax=110,cont=False,face=.45):
    """bord d'une cavité : par azimut, dernier point de l'os qui regarde le centre, entre les rayons r0 et r1"""
    q,N,_=surf(n);v=q-C;r=np.linalg.norm(v,axis=1);k=(r>R+r0)&(r<R+r1);k[k]&=-(N[k]*v[k]).sum(1)/r[k]>face;v=v[k];r=r[k];a,b,d=base(ax);t=np.arccos(np.clip(v@a/r,-1,1));p=np.arctan2(v@d,v@b)%(2*np.pi);T=np.full(NC,np.nan);P=np.full((NC,3),np.nan)
    for i in range(NC):
        m=np.where((abs((p-PH[i]+np.pi)%(2*np.pi)-np.pi)<np.maximum(np.pi/NC*1.3,.6/(r*np.sin(t).clip(.05))))&(t<np.radians(tmax)))[0]
        if len(m)<3:continue
        m=m[np.argsort(t[m])]
        if cont:
            g=np.where(np.diff(t[m])*R>2.5)[0];
            if len(g):m=m[:g[0]+1]
        j=m[-1];T[i]=t[j];P[i]=v[j]+C
    return T,P
def labrum(P,C,R,ax,h,w,ouvert=None,jeu=1.2):
    """section triangulaire : base large de w sur le rebord, bord libre à h, face interne sur la sphère de rayon R+jeu"""
    a,_,_=base(ax);n=len(P);v=P-C;er=u1(v);et=u1(er*(er@a)[:,None]-a);   # et : s'éloigne du fond de la cavité
    r=np.linalg.norm(v,axis=1);S=[]
    for i in range(n):
        ri=min(R+jeu,r[i]-.3);A=C+er[i]*ri-et[i]*1.0;B=C+er[i]*(ri+w[i])-et[i]*1.4;top=C+ (er[i]*np.cos(h[i]/ri)+et[i]*np.sin(h[i]/ri))*(ri+.35)
        # contour arrondi
        poly=np.array([A,(A+top)/2+(-er[i])*0+(er[i])*0,top-.0*et[i],top+er[i]*.7-et[i]*.3,(B+top)/2+er[i]*.3,B,(A+B)/2]);
        mid=C+(er[i]*np.cos(h[i]/2/ri)+et[i]*np.sin(h[i]/2/ri))*ri;poly[1]=mid
        S.append(reech(np.r_[poly,poly[:1]],25)[:-1])
    S=np.array(S);S=nd.gaussian_filter1d(S,.8,axis=1,mode='wrap');return S
def anneau_solide(S,ferme):
    n,k,_=S.shape;v=S.reshape(-1,3);I=np.arange(n if ferme else n-1)[:,None];j=np.arange(k);f=lambda a,b:(a%n)*k+b%k
    t=np.concatenate([np.stack([f(I,j),f(I,j+1),f(I+1,j+1)],-1).reshape(-1,3),np.stack([f(I,j),f(I+1,j+1),f(I+1,j)],-1).reshape(-1,3)])
    if not ferme:
        z=len(v);v=np.concatenate([v,[S[0].mean(0),S[-1].mean(0)]]);t=np.concatenate([t,np.stack([np.full(k,z),(j+1)%k,j],1),np.stack([np.full(k,z+1),(n-1)*k+j,(n-1)*k+(j+1)%k],1)])
    q=v[t]
    if np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))<0:t=t[:,::-1]
    return v,t
def points(L,c):
    o=[]
    for p in L:
        n,x=releve(p)
        if c=='sn':D=n[:-3]+'_sn';x=reporte(n,D,x)[0];n=D
        o.append(x);
    return np.array(o),sorted({(p[0][:-3]+'_'+c) for p in L})
def colle(noms,P,maxi=4):
    B=None
    for n in noms:
        q=snap(n,P)[0];d=np.linalg.norm(q-P,axis=1)
        if B is None:B,e=q.copy(),d
        else:m=d<e;B[m]=q[m];e=np.minimum(e,d)
    m=e>maxi;B[m]=P[m];return B
def nappe(A,B,obst,e,ferme=True,sph=None,marge=.25,extra=(),bords=None,it=70,trans=.25,bombe=0):
    """A,B : (n,3) ; renvoie la surface moyenne P (m,n,3)"""
    lo=np.minimum(A.min(0),B.min(0))-14;hi=np.maximum(A.max(0),B.max(0))+14;h=.7;C=champ(obst,lo,hi,h);dl=nd.gaussian_filter(C[2],1.6);dl=np.minimum(dl,C[2]+.35);C2=(C[0],C[1],dl,np.stack([np.gradient(dl,h,axis=i) for i in range(3)]))
    L=np.linalg.norm(B-A,axis=1).mean();q=12;P=A+(B-A)*np.linspace(0,1,q)[:,None,None]
    if bombe:w=A.mean(0)-B.mean(0);w=w/np.linalg.norm(w);O=(A.mean(0)+B.mean(0))/2;y=P-O;y=y-(y@w)[...,None]*w;P=P+bombe*np.sin(np.linspace(0,np.pi,q))[:,None,None]*y/np.linalg.norm(y,axis=2,keepdims=True).clip(1e-6)
    def pousse(P,cl):
        for _ in range(2):
            d,g=lit(C2,P)
            if sph:
                for S,R in sph:
                    w=P-S;r=np.linalg.norm(w,axis=2);ds=r-R;k=ds<d;d=np.where(k,ds,d);g=np.where(k[...,None],w/r[...,None].clip(1e-6),g)
            x=np.clip(cl-d,0,1.5)[...,None]*g;x[0]=x[-1]=0
            if not ferme:x[:,0]=x[:,-1]=0
            P=P+x
        return P
    md='wrap' if ferme else 'nearest'
    for q in(12,24,48,int(np.clip(L/.8,30,80))):
        P=np.stack([reech(P[:,i],q) for i in range(P.shape[1])],1)
        if bords is not None:P[:,0]=reech(bords[0],q);P[:,-1]=reech(bords[1],q)
        s=np.linspace(0,1,q)*L;r=np.minimum(s,s[::-1]);cl=np.clip(r/3,0,1)[:,None]*(e/2+marge);cl[1:-1]=np.maximum(cl[1:-1],.35*(e/2+marge))
        for k in range(it):
            M=.5*(P[:-2]+P[2:])-P[1:-1];T=np.roll(P,1,1)+np.roll(P,-1,1)-2*P if ferme else np.concatenate([np.zeros_like(P[:,:1]),P[:,:-2]+P[:,2:]-2*P[:,1:-1],np.zeros_like(P[:,:1])],1);D=np.zeros_like(P);D[1:-1]=.5*M+trans*.5*T[1:-1]
            if not ferme:D[:,0]=D[:,-1]=0
            P=pousse(P+D,cl)
            if k%10==9:
                Q=np.stack([reech(P[:,i],q) for i in range(P.shape[1])],1);P[1:-1]=Q[1:-1]
    for _ in range(4):
        P=pousse(P,cl);z=slice(None) if ferme else slice(1,-1);P[1:-1,z]=(.6*P[1:-1]+.2*(P[:-2]+P[2:]))[:,z];continue
        P[1:-1]=.6*P[1:-1]+.2*(P[:-2]+P[2:])
    for _ in range(3):
        Q=nd.gaussian_filter1d(P,1.8,axis=1,mode=md);Q=nd.gaussian_filter1d(Q,1.5,axis=0,mode='nearest');w=np.clip(np.minimum(np.arange(q),np.arange(q)[::-1])/6,.25,1)[:,None,None]
        if not ferme:w=w*np.clip(np.minimum(np.arange(P.shape[1]),np.arange(P.shape[1])[::-1])/5,0,1)[None,:,None]
        P=pousse(P+w*(Q-P),cl)
    for _ in range(2):
        Q=nd.gaussian_filter1d(nd.gaussian_filter1d(P,1.2,axis=1,mode=md),1.,axis=0,mode='nearest');P=P+w*(Q-P)
    for _ in range(8):# dégagement final sur le champ exact, par un déplacement lissé
        d,g=lit(C,P);x=np.clip(cl-d,0,1.2)[...,None]*g;x[0]=x[-1]=0
        if not ferme:x[:,0]=x[:,-1]=0
        x=nd.gaussian_filter1d(nd.gaussian_filter1d(x,1.3,axis=1,mode=md),1.,axis=0,mode='nearest');P=P+w*x
    return P,C
def epais(P,e,ferme=True):
    A=P[0]-P[1];B=P[-1]-P[-2];P=np.concatenate([[P[0]+.5*u1(A+1e-9)],P,[P[-1]+.5*u1(B+1e-9)]]);U=np.gradient(P,axis=0)
    W=(np.roll(P,-1,1)-np.roll(P,1,1))/2 if ferme else np.gradient(P,axis=1);N=np.cross(U,W);N=nd.gaussian_filter1d(N,1.5,axis=0,mode='nearest');N=nd.gaussian_filter1d(N,1.5,axis=1,mode='wrap' if ferme else 'nearest');N=u1(N+1e-12);m,n,_=P.shape
    s=np.clip(np.minimum(np.arange(m),np.arange(m)[::-1])/2.,.35,1)[:,None,None]
    if not ferme:s=s*np.clip(np.minimum(np.arange(n),np.arange(n)[::-1])/2.,.35,1)[None,:,None]
    X=np.stack([P+N*e/2*s,P-N*e/2*s]);v=X.reshape(-1,3);f=lambda k,i,j:k*m*n+i*n+j%n;I,J=np.meshgrid(np.arange(m-1),np.arange(n if ferme else n-1),indexing='ij');I,J=I.ravel(),J.ravel();T=[]
    for k in(0,1):
        a=np.stack([f(k,I,J),f(k,I,J+1),f(k,I+1,J+1)],1);b=np.stack([f(k,I,J),f(k,I+1,J+1),f(k,I+1,J)],1);T+=[a,b] if k==0 else [a[:,::-1],b[:,::-1]]
    J=np.arange(n if ferme else n-1)
    for i,g in((0,1),(m-1,-1)):
        a=np.stack([f(0,i,J),f(1,i,J),f(1,i,J+1)],1);b=np.stack([f(0,i,J),f(1,i,J+1),f(0,i,J+1)],1);T+=[a[:,::g],b[:,::g]]
    if not ferme:
        I=np.arange(m-1)
        for j,g in((0,1),(n-1,-1)):
            a=np.stack([f(0,I,0*I+j),f(0,I+1,0*I+j),f(1,I+1,0*I+j)],1);b=np.stack([f(0,I,0*I+j),f(1,I+1,0*I+j),f(1,I,0*I+j)],1);T+=[a[:,::g],b[:,::g]]
    t=np.concatenate(T);q=v[t]
    if np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))<0:t=t[:,::-1]
    ar=np.sort(np.r_[t[:,:2],t[:,1:],t[:,[2,0]]],1);c=np.unique(ar,axis=0,return_counts=True)[1]
    if (c!=2).any():print('aretes',(c!=2).sum())
    return v,t
def azimut(P,O,ax):
    a,b,d=base(ax);w=P-O;return np.arctan2(w@d,w@b)%(2*np.pi)
def fin(n,P,C,e,os,ferme=True,**k):
    v,t=epais(P,e,ferme);d,_=lit(C,P[4:-4]);l=np.linalg.norm(np.diff(P,axis=0),axis=2).sum(0);print(f'{n:34s} long {l.min():.0f}-{l.max():.0f} mediane {np.median(l):.0f} mm, axe dans l os min {d.min():.1f}, part<0 {100*(d<0).mean():.1f}%',flush=True);return n,dict(v=v,t=t,e=e,os=os,long=float(np.median(l)),lmin=float(l.min()),lmax=float(l.max()),dedans=float((d<0).mean()),P=P,**k)
def ajoute(n,v,t):ZZ[n+'/v'],ZZ[n+'/t']=v,t
def ax_inc(P,C,ax):return P[:,2]<C[2]-6
def hanche(c):
    cx,f='os_coxae_'+c,'femur_'+c;s=1 if c=='dx' else -1;C,R=tete('femur',c);ax=np.array([s*.80,.0,0.60]);ax=np.array([s*.8,.25,.55])   # vers le fond de l'acétabulum
    for _ in range(4):
        T,P=bord(cx,C,R,ax,.8,9);ok=T>np.radians(62);q=P[ok];nn=np.linalg.svd(q-q.mean(0))[2][2];nn=nn*np.sign(nn@ax);ax=nn
    # ap = position antéro-postérieure et haute de chaque azimut
    rim=P.copy();ang=np.degrees(T);
    # incisure : l'azimut où le bord s'interrompt
    T0=np.where(np.isnan(T),0,T);P[np.isnan(T)]=C;Pm=nd.median_filter(T0,5,mode='wrap');ok=Pm>np.radians(np.degrees(np.nanmedian(Pm))-16);low=(P[:,2]<C[2]-8)
    bad=~ok|np.isnan(T)|((ax_inc(P,C,ax))&(T0<np.median(T0)-np.radians(6.5)));L,k=nd.label(np.r_[bad,bad]);sz=np.bincount(L)[1:];
    i=int(sz.argmax())+1;w=np.where(L==i)[0];notch=np.zeros(NC,bool);notch[w%NC]=True
    y=rim[:,1]-C[1];z=rim[:,2]-C[2];nx=u1(np.stack([y,z],1));ant,sup,post=np.clip(-nx[:,0],0,1),np.clip(nx[:,1],0,1),np.clip(nx[:,0],0,1);W=ant**2+sup**2+post**2+1e-6
    h=(5.03*ant**2+6.29*sup**2+6.93*post**2+np.clip(-nx[:,1],0,1)**2*5.5)/(W+np.clip(-nx[:,1],0,1)**2);h=nd.gaussian_filter1d(h,3,mode='wrap')
    st=(w[-1]+1)%NC;idx=(st+np.arange(NC-notch.sum()))%NC;Pr=nd.gaussian_filter1d(rim[idx],1.5,axis=0,mode='nearest');print(c,'hanche bord: polaire median',np.nanmedian(ang).round(),'incisure',int(notch.sum()*360/NC),'deg ; diametre',np.round(2*np.linalg.norm(Pr-Pr.mean(0),axis=1).mean(),1),'axe',ax.round(2))
    # extrémités amincies
    e=np.clip(np.minimum(np.arange(len(idx)),np.arange(len(idx))[::-1])/5,.45,1);S=labrum(Pr,C,R,ax,h[idx]*e,np.full(len(idx),4.5)*e,jeu=1.6);v,t=anneau_solide(S,False);o=[('labrum_acetabuli_'+c,dict(v=v,t=t,os=[cx],h=h[idx],long=float(np.linalg.norm(np.diff(Pr,axis=0),axis=1).sum())))];ajoute('labrum_acetabuli_'+c,v,t)
    # capsule : 5 mm au-delà du labrum en haut et en arrière, au ras du bord en avant
    er=u1(rim-C);rim2=rim.copy();g=np.where(notch)[0]
    a,b=rim[(w[0]-1)%NC],rim[(w[-1]+1)%NC]
    for m,j in enumerate(w):f_=(m+1)/(len(w)+1);p=a+(b-a)*f_;rim2[j%NC]=C+u1(p-C)*(R+5)
    d=3+2.5*np.clip(sup+post,0,1);A=rim2+u1(er-ax*(er@ax)[:,None])*d[:,None]+ax*2.5;A2=colle([cx],A,5);A2[notch]=rim2[notch];A2=nd.gaussian_filter1d(A2,2,axis=0,mode='wrap')
    F='femur_dx';L=[(F,'A',-151,-893),(F,'A',-143,-903),(F,'A',-135,-912),(F,'A',-127,-921),(F,'N',-118,0,-924),(F,'P',-112,-915),(F,'P',-115,-907),(F,'P',-118,-899),(F,'P',-122,-892),(F,'N',-133,12,-890),(F,'N',-144,2,-890)]
    q,_=points(L,c);O=q.mean(0);axf=u1(C-O);B=per(azimut(q,O,axf),np.c_[q],2.5);B=colle([f],B,6);
    # même origine d'azimut pour les deux anneaux
    pa=azimut(A2,C,axf);A3=per(pa,A2,1);pb=azimut(B,O,axf);B=per(pb,B,1.5)
    P,Cc=nappe(A3,B,[cx,f,'labrum_acetabuli_'+c],2.5,sph=[(C,R+1.8)],marge=.4);o.append(fin('capsula_coxae_'+c,P,Cc,2.5,[cx,f]))
    # zone orbiculaire : bande circulaire au plus étroit du col, à la face profonde
    m=len(P);per_=np.linalg.norm(np.roll(P,-1,1)-P,axis=2).sum(1);j=int(per_[m//3:-m//6].argmin()+m//3);k=max(2,int(3.5/(np.linalg.norm(np.diff(P,axis=0),axis=2).mean())));Q=P[max(1,j-k):j+k+1];O2=P[j].mean(0);Q=Q-u1(Q-O2)*1.6;print('   zone orbiculaire : perimetre',per_[j].round(),'mm');v,t=epais(Q,2.,True);o.append(('zona_orbicularis_'+c,dict(v=v,t=t,os=[f],e=2.,long=float(per_[j]))));return o
def epaule(c):
    sc,hu='scapula_'+c,'humerus_'+c;s=1 if c=='dx' else -1;C,R=tete('humerus',c);v=os_(sc)[0];q=v[np.linalg.norm(v-C,axis=1)<R+7];ax=u1(np.median(q,0)-C)
    for _ in range(4):
        T,P=bord(sc,C,R,ax,.5,7.5,60,True,.2);q=P[~np.isnan(T)];nn=np.linalg.svd(q-q.mean(0))[2][2];nn=nn*np.sign(nn@ax);ax=u1(q.mean(0)-C) if 0 else u1(nn+ax)
    T=nd.median_filter(np.where(np.isnan(T),np.nanmedian(T),T),1);k=~np.isnan(P[:,0]);P=per(PH[k],P[k],1.5);print(c,'epaule R',round(R,1),'glene haut/large',np.ptp(P[:,2]).round(1),np.ptp(P@base(ax)[1]).round(1),np.ptp(P@base(ax)[2]).round(1),'polaire',np.degrees(np.nanmedian(T)).round())
    S=labrum(P,C,R,ax,np.full(NC,3.5),np.full(NC,3.5),jeu=1.4);v,t=anneau_solide(S,True);o=[('labrum_glenoideum_'+c,dict(v=v,t=t,os=[sc],long=float(np.linalg.norm(np.roll(P,1,0)-P,axis=1).sum())))];ajoute('labrum_glenoideum_'+c,v,t)
    er=u1(P-C);A=P+u1(er-ax*(er@ax)[:,None])*2+ax*4.5;A=nd.gaussian_filter1d(colle([sc],A,5),2,axis=0,mode='wrap')
    # col anatomique : là où l'humérus quitte la sphère
    v=os_(hu)[0];w=v-C;r=np.linalg.norm(w,axis=1);axh=u1(C-v[(v[:,2]<C[2]-28)&(v[:,2]>C[2]-34)].mean(0)+np.array([s*12,8,0]))
    for _ in range(5):
        a,b,d=base(axh);t_=np.arccos(np.clip(w@a/r.clip(1e-6),-1,1));p=np.arctan2(w@d,w@b)%(2*np.pi);H=[];HP=[]
        for i in range(NC):
            m=np.where((abs((p-PH[i]+np.pi)%(2*np.pi)-np.pi)<.05)&(t_>.5)&(r>R-6)&(r<R+9))[0];m=m[np.argsort(t_[m])];x=abs(nd.median_filter(r[m]-R,5))>1.3;j=np.argmax(x) if x.any() else len(m)-1;H.append(t_[m[j]]);HP.append(v[m[j]])
        H=nd.gaussian_filter1d(nd.median_filter(np.array(H),15,mode='wrap'),4,mode='wrap');HP=C+R*(np.cos(H)[:,None]*a+np.sin(H)[:,None]*(np.cos(PH)[:,None]*b+np.sin(PH)[:,None]*d));n_=np.linalg.svd(HP-HP.mean(0))[2][2];axh=u1(axh+n_*np.sign(n_@axh))
    inf=np.clip(-(HP-C)@np.array([0,0,1.])/R,0,1);B=HP-axh*(1.5+8*inf[:,None]**2);B=nd.gaussian_filter1d(colle([hu],B,8),2.5,axis=0,mode='wrap');print('   col anatomique polaire',np.degrees(H).min().round(),np.degrees(H).max().round(),'axe',axh.round(2))
    ax2=u1(A.mean(0)-B.mean(0));A3=per(azimut(A,A.mean(0),ax2),A,1.5);B3=per(azimut(B,B.mean(0),ax2),B,1.5);P2,Cc=nappe(A3,B3,[sc,hu,'labrum_glenoideum_'+c],2.,sph=[(C,R+1.6)],marge=.4);o.append(fin('capsula_glenohumeralis_'+c,P2,Cc,2.,[sc,hu]));return o
H,U,Ra='humerus_dx','ulna_dx','radius_dx'
def coude(c):
    a,_=points([(H,'A',-256,-553),(H,'A',-247,-546),(H,'A',-238,-542),(H,'A',-228,-539),(H,'A',-219,-546),(H,'N',-215,56,-567),(H,'N',-220,67,-567),(H,'P',-226,-553),(H,'P',-229,-542),(H,'P',-238,-540),(H,'P',-248,-543),(H,'P',-254,-554),(H,'N',-259,60,-566)],c)
    b,_=points([(U,'A',-227,-578),(Ra,'A',-240,-584),(Ra,'A',-249,-585),(Ra,'N',-256,38,-585),(Ra,'N',-253,48,-585),(U,'N',-249,60,-582),(U,'N',-250,68,-572),(U,'S',-247,67),(U,'S',-240,67),(U,'N',-232,66,-566),(U,'N',-229,62,-576),(U,'N',-222,52,-583),(U,'A',-222,-580)],c)
    ax=u1(a.mean(0)-b.mean(0));A=per(azimut(a,a.mean(0),ax),a,2);B=per(azimut(b,b.mean(0),ax),b,2);h,u_,r_=[x[:-3]+'_'+c for x in(H,U,Ra)];A=colle([h],A,5);B=colle([u_,r_],B,4);P,C=nappe(A,B,[h,u_,r_],1.5,marge=.4);return[fin('capsula_cubiti_'+c,P,C,1.5,[h,u_,r_])]
TI,FI,TA='tibia_dx','fibula_dx','talus_dx'
def cheville(c):
    a,_=points([(TI,'A',-66,-1611),(TI,'A',-57,-1610),(TI,'A',-48,-1605),(TI,'A',-40,-1609),(TI,'N',-34,18,-1620),(TI,'N',-33,28,-1621),(TI,'N',-32,38,-1616),(TI,'P',-35,-1610),(TI,'P',-43,-1610),(TI,'P',-52,-1610),(FI,'N',-61,56,-1624),(FI,'N',-62,52,-1634),(FI,'N',-68,44,-1629)],c)
    b,_=points([(TA,'S',-60,16),(TA,'S',-53,11),(TA,'S',-46,10),(TA,'S',-39,13),(TA,'N',-31,22,-1631),(TA,'N',-29,33,-1630),(TA,'N',-29,44,-1627),(TA,'P',-36,-1625),(TA,'P',-44,-1623),(TA,'P',-52,-1626),(TA,'N',-60,48,-1633),(TA,'N',-66,38,-1637),(TA,'N',-66,28,-1632)],c)
    ax=np.array([0,0,1.]);A=per(azimut(a,a.mean(0),ax),a,2);B=per(azimut(b,b.mean(0),ax),b,2);t,f,k=[x[:-3]+'_'+c for x in(TI,FI,TA)];A=colle([t,f],A,4);B=colle([k],B,4);P,C=nappe(A,B,[t,f,k],1.2,marge=.4);return[fin('capsula_talocruralis_'+c,P,C,1.2,[t,f,k])]
F_,T_,PA='femur_dx','tibia_dx','patella_dx'
def genou(c):
    """nappe ouverte en avant, du bord médial au bord latéral de la patella en passant par l'arrière"""
    a,_=points([(PA,'N',-84,-32,-1243),(F_,'A',-66,-1236),(F_,'N',-46,8,-1252-14),(F_,'P',-50,-1245),(F_,'P',-62,-1243),(F_,'P',-80,-1247),(F_,'P',-98,-1246),(F_,'P',-108,-1247),(F_,'N',-116,12,-1250),(F_,'N',-113,-10,-1236),(PA,'N',-112,-32,-1243)],c)
    a,_=points([(PA,'N',-84,-32,-1243),(F_,'N',-62,-14,-1236),(F_,'N',-46,-2,-1250),(F_,'N',-42,16,-1258),(F_,'P',-50,-1244),(F_,'P',-62,-1242),(F_,'P',-80,-1247),(F_,'P',-97,-1244),(F_,'P',-108,-1247),(F_,'N',-116,14,-1256),(F_,'N',-114,-4,-1248),(F_,'N',-112,-16,-1238),(PA,'N',-114,-32,-1243)],c)
    b,_=points([(T_,'N',-76,-12,-1295),(T_,'N',-62,-10,-1296),(T_,'N',-48,0,-1297),(T_,'N',-45,16,-1297),(T_,'P',-50,-1297),(T_,'P',-62,-1297),(T_,'P',-78,-1299),(T_,'P',-94,-1296),(T_,'P',-107,-1294),(T_,'N',-116,30,-1296),(T_,'N',-118,12,-1296),(T_,'N',-112,0,-1296),(T_,'N',-100,-8,-1297)],c)
    n=150;A,B=[nd.gaussian_filter1d(np.stack([np.interp(np.linspace(0,len(x)-1,n),np.arange(len(x)),x[:,i]) for i in range(3)],1),4,axis=0,mode='nearest') for x in(a,b)]
    f,t,p,fi=[x+'_'+c for x in('femur','tibia','patella','fibula')];A0,B0=A[[0,-1]],B[[0,-1]];A=colle([f,p],A,6);B=colle([t],B,6)
    m1,_=points([(PA,'N',-84,-32,-1243),(PA,'N',-78,-34,-1258),(PA,'N',-86,-34,-1270),(PA,'N',-97,-32,-1280)],c);m2,_=points([(PA,'N',-114,-32,-1243),(PA,'N',-120,-34,-1255),(PA,'N',-114,-34,-1268),(PA,'N',-105,-32,-1279)],c)
    bd=[np.r_[A[:1],m1[1:],B[:1]],np.r_[A[-1:],m2[1:],B[-1:]]];ob=[f,t,p,fi,'meniscus_medialis_'+c,'meniscus_lateralis_'+c];P,C=nappe(A,B,ob,2.,ferme=False,marge=.4,bords=bd);return[fin('capsula_genus_'+c,P,C,2.,[f,t,p],False)]
G=dict(hanche=hanche,epaule=epaule,coude=coude,cheville=cheville,genou=genou)
def _j(k):
    n,c=k
    try:return G[n](c)
    except Exception as e:
        import traceback;traceback.print_exc();return []
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    K=[(n,c) for n in G for c in('dx','sn') if len(sys.argv)<3 or n in sys.argv[2].split(',')]
    import os as _o
    O=pickle.load(open(sys.argv[1],'rb')) if _o.path.exists(sys.argv[1]) else {}
    with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as e:
        for r in e.map(_j,K):O.update(dict(r))
    pickle.dump(O,open(sys.argv[1],'wb'));np.savez(sys.argv[1].replace('.pkl','.npz'),**{f'{n}/{q}':(o[q].astype('f4') if q=='v' else o[q].astype('i4')) for n,o in O.items() for q in 'vt'})
