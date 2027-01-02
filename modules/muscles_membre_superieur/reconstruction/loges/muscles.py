from coiffe import *
import sys;sys.path[:0]=['/tmp/sy','/tmp/mu']
from scipy.ndimage import minimum_filter
from fosses import remplir
DOS=np.array([-.45,.84,.31]);VEN=-DOS
sd=lambda *P:[surf(p,DOS,l=14) for p in P]
sv=lambda *P:np.array([surf(p,VEN,l=25) for p in P])
F=np.load('/tmp/mu/finis.npz');fm=lambda *n:[(F[f'musculus_{x}_dx/v'],F[f'musculus_{x}_dx/t']) for x in n]
cotes=[(O[f'costa_0{i}_dx/v'],O[f'costa_0{i}_dx/t']) for i in range(1,8)]
# cible (cm3) ; courbes transversales M (origine) ... L (terminaison) ; profil : début, plein, passage au tendon ; épaisseurs du tendon
M={
'supraspinatus':dict(h=18.,vers=(0,-.1,1),bloc=[B['scapula_dx'],B['clavicula_dx']],
  C=[[(-62,46,-311),(-61,60,-314),(-65,76,-316)],[(-96,44,-312),(-96,57,-311),(-97,73,-306)],[(-127,16,-298),(-126,27,-299),(-126,43,-299)],[(-160,-5,-287),(-160,5,-286),(-160,16,-287)],[tete(338,-301),tete(357,-300),tete(15,-300)]],
  prof=(.34,.40,.90),tend=6.),
'infraspinatus':dict(h=20.,vers=DOS,bloc=[],
  C=[sd((-67,79,-324),(-74,88,-362),(-88,95,-412)),sd((-97,70,-315),(-101,72,-345),(-109,71,-377)),[surf((-127,41,-309),DOS,l=8),surf((-134,40,-328),DOS,l=10),surf((-141,47,-347),DOS,l=10)],[tete(95,-300,3),tete(100,-313,3),tete(98,-330,4)],[tete(12,-299),tete(35,-313),tete(52,-328)]],
  prof=(.36,.42,.95),tend=5.,ext=(.02,.03)),
'teres_minor':dict(h=18.,vers=DOS,bloc=[],
  C=[sd((-119,66,-350),(-115,70,-372),(-112,73,-397)),[(-137,50,-338),(-139,53,-350),(-137,58,-364)],[tete(98,-325,4),tete(98,-336,5),tete(95,-348,6)],[tete(50,-324),tete(50,-337),tete(50,-350)]],
  prof=(.45,.5,.95),tend=4.,emp=.84,ext=(.12,.02)),
'subscapularis':dict(h=17.,vers=VEN,bloc=cotes,
  C=[sv((-63,47,-314),(-69,83,-346),(-91,90,-417)),[p+7*VEN for p in sv((-98,44,-315),(-104,55,-350),(-112,70,-392))],[np.array(p)+5*VEN for p in((-132,10,-312),(-134,18,-332),(-138,38,-354))],[tete(235,-300,3),tete(235,-318,3),tete(228,-338,5)],[tete(285,-297),tete(284,-317),tete(280,-338)]],
  prof=(.45,.55,.99),tend=5.,lis=110,marge=6.)}
def fil():
    """face antérieure du tendon : fil tendu, coupe par coupe, du bord du tubercule mineur au ventre ; aucune bosse possible"""
    from scipy.ndimage import gaussian_filter as g
    v=np.load('coiffe_v4.npz');s=sc([(v['musculus_subscapularis_dx/v'],v['musculus_subscapularis_dx/t'])]);h=sc([B['humerus_dx']]);x=np.arange(-175,-99.);z=np.arange(-345,-289.);X,Z=np.meshgrid(x,z,indexing='ij')
    r=T(np.stack([X,0*X-80,Z,0*X,0*X+1,0*X],-1).astype('f4'));ym=s.cast_rays(r)['t_hit'].numpy()-80;yh=h.cast_rays(r)['t_hit'].numpy()-80
    yy=np.arange(-39.,60,.25);q=np.stack([np.repeat(X[...,None],len(yy),2),np.broadcast_to(yy,X.shape+yy.shape),np.repeat(Z[...,None],len(yy),2)],-1)
    e=lire(OSB,q)-np.interp(X,[-169,-164,-150],[1.8,2.8,3.])[...,None];yh=np.where((e<0).any(-1),yy[(e<0).argmax(-1)],200.);F=np.zeros_like(X)      # os épaissi de 3 mm
    for k in range(len(z)):
        y=np.where(x<-140,yh[:,k],np.where(np.isfinite(ym[:,k]),ym[:,k],200));y[x<-170]=200;P=[]
        for p in zip(x,y):
            if p[1]>150:continue
            while len(P)>1 and (P[-1][0]-P[-2][0])*(p[1]-P[-2][1])-(P[-1][1]-P[-2][1])*(p[0]-P[-2][0])<=0:P.pop()
            P.append(p)
        F[:,k]=np.interp(x,*np.array(P).T)
    F=np.minimum(g(F,(1.2,2.)),np.where(yh<150,yh+.6,200))
    # creux entre le tubercule et le ventre : comblé jusqu'au fil tendu dans les deux sens, 3 mm au plus, sans toucher les bords
    from scipy.ndimage import distance_transform_edt as edt
    A=np.where(np.isfinite(ym),np.maximum(ym,F),200.);C=A.copy()
    def corde(x,y):
        P=[]
        for p in zip(x,y):
            if p[1]>150:continue
            while len(P)>1 and (P[-1][0]-P[-2][0])*(p[1]-P[-2][1])-(P[-1][1]-P[-2][1])*(p[0]-P[-2][0])<=0:P.pop()
            P.append(p)
        return np.interp(x,*np.array(P).T) if len(P)>1 else y
    for _ in range(2):
        for k in range(len(z)):C[:,k]=np.where(A[:,k]<150,corde(x,C[:,k]),200)
        for i in range(len(x)):C[i]=np.where(A[i]<150,corde(z,C[i]),200)
    b=edt(A<150);R=np.where(A<150,np.clip(A-C,0,3),0)*sg(b,1,7)*sg(-X,122,136);R=g(R,1.5)
    return F,np.where(A<150,A,0),R
OSB=gaussian_filter(BRUT,1.6)
FIL=fil() if 'subscapularis' in sys.argv else None
def base(n):
    m=M[n];X=nappe(m['C'],garde=GARDE,ext=m.get('ext',(0,0)));N=normales(X,m['vers']);nu,nv=X.shape[:2]
    P,Q=(X+.5*N).reshape(-1,3),N.reshape(-1,3);H=np.full(nu*nv,40.)
    if m['bloc']:H=np.minimum(H,sc(m['bloc']).cast_rays(T(np.c_[P+Q*1.,Q].astype('f4')))['t_hit'].numpy()+1.5-m.get('marge',.8))
    H=gaussian_filter(minimum_filter(np.minimum(H,40).reshape(nu,nv),7,mode='nearest'),(6,6),mode='nearest')
    s=sc([B['scapula_dx'],B['humerus_dx']]);D0=D=s.cast_rays(T(np.c_[P+Q*2,-Q].astype('f4')))['t_hit'].numpy()-2.5
    D=np.where(D<16,np.clip(D,0,16)+1.2,1.).reshape(nu,nv);uu=np.linspace(0,1,nu)[:,None];D=np.where((uu>.6)&(uu<m.get('emp',.90)),np.clip(D0.reshape(nu,nv)-.8,.6,5),D);D=gaussian_filter(D,(1.5,2),mode='nearest');return X,N,H,D
GARDE=np.interp(np.linspace(0,1,90),[0,.55,.7,.86,.95,1],[.2,.3,1.8,1.8,.3,0])[:,None]
def forme(n,X,N,cap,D,h):
    m=M[n];nu,nv=cap.shape;u=np.linspace(0,1,nu)[:,None];v=np.linspace(0,1,nv)[None];a,b,c=m['prof']
    bord=np.sqrt(np.clip(1-np.abs(2*v-1)**4,0,1));mont=np.sqrt(sg(u,-.03,a))
    tend=m['tend']*np.interp(u,[0,.9,1],[1,1,.25]);w=sg(u,b,c)
    ventre=h*mont*(.86+.14*(1-(2*v-1)**2));H=(1-w)*ventre+w*tend
    k=2.5;H=-k*np.logaddexp(-H/k,-np.maximum(cap,.5)/k);H=np.maximum(H,.3)*bord       # plafond progressif sous l'acromion ou contre les côtes
    Y=X+H[...,None]*N
    Y0=Y.copy();Y=lisser(np.pad(Y,((1,1),(1,1),(0,0)),mode='reflect',reflect_type='odd'),m.get('lis',60),1,1)[1:-1,1:-1]      # la face superficielle est lissée d'un seul tenant : ni pli ni bosse
    e=(sg(u,0,.14)*sg(1-u,0,.12)*sg(1-np.abs(2*v-1),0,.10))[...,None];Y=e*Y+(1-e)*Y0;Y=lisser(Y,3)
    mini=m['tend']*np.interp(u,[0,.6,.75,.95,1],[-9,-9,.8,.8,.4])*bord         # épaisseur minimale du tendon au-dessus de l'os
    for _ in range(12):Y+=(np.maximum(mini-lire(OS,Y),0)[...,None]*grad(Y))*.7;Y=lisser(Y,2)
    return solide(X,N,Y,np.minimum(D,14)*(.3+.7*bord))
def construire(n,avant,h=None,fin=True):
    X,N,cap,D=base(n);avant=[a for a in avant]
    def champm(h,pas):
        V,f=forme(n,X,N,cap,D,h);lo,hi=V.min(0)-8,V.max(0)+8;ech=lambda p:[np.arange(a,b,p) for a,b in zip(lo,hi)];gr=lambda p:np.stack(np.meshgrid(*ech(p),indexing='ij'),-1)
        if n=='infraspinatus':               # raccord entre le remplissage et la face superficielle : adouci, sans arête
            g=gr(2.);A=gaussian_filter(remplir(n,g,dehors(V,f,g)),2.)
        def tout(q):
            d=remplir(n,q,dehors(V,f,q))
            if n=='infraspinatus':x=q[...,0];w=sg(-x,88,104)*sg(x,-164,-150)*sg(q[...,2],-362,-342);d=(1-w)*d+w*map_coordinates(A,((q-lo)/2.).reshape(-1,3).T,order=1,mode='nearest').reshape(d.shape)
            if n=='subscapularis':d=np.minimum(d,np.maximum(lire(OSF,q)-2.2,np.linalg.norm(q-np.array([-167,-13,-310.]),axis=-1)-9))      # lame mince sur le tubercule mineur : bouche une fente
            if n=='subscapularis':               # insertion : lame plate, qui s'amincit jusqu'au bord du tubercule mineur sans déborder dans le sillon
                x=q[...,0];lit=lambda F:map_coordinates(F,[(x+175).ravel(),(q[...,2]+345).ravel()],order=1,mode='nearest').reshape(x.shape)
                d=np.maximum(d,np.where(x<-136,lit(FIL[0])-q[...,1],-99.));ch=lit(FIL[2]);an=lit(FIL[1]);d=np.where(ch>.05,np.minimum(d,np.maximum(an-ch-q[...,1],q[...,1]-an-1.5)),d);d=np.maximum(d,(-x-168)*.8)
            d=np.maximum(d,.25-lire(OSF,q))
            for a in avant:d=np.maximum(d,.35-dehors(a[0],a[1],q))
            return d
        g=gr(3.);d=tout(g)
        if pas>=3:return d,lo
        q=gr(pas);z=map_coordinates(d,((q-lo)/3.).reshape(-1,3).T,order=1,mode='nearest').reshape(q.shape[:-1]);m=np.abs(z)<4;z[m]=tout(q[m])
        return gaussian_filter(z,(1.1 if n=='infraspinatus' else .8)/pas),lo
    vol=lambda h:np.clip(.5-champm(h,3.)[0]/3.,0,1).sum()*27/1000
    
    h=M[n]['h'];vs=[]                                               # épaisseur choisie : ventre plat, au plus près de l'os
    d,lo=champm(h,.8);v,t=mailler(d,.8,lo)
    print(n,'h',round(h,1),'essais',np.round(vs),'volume',round(volume(v,t),1),flush=True);return v,t,X,N
OSF=gaussian_filter(BRUT,.6)
if __name__=='__main__':
    qui=sys.argv[1:];R={}
    def f(L):
        a=[];r={}
        if L[0] in('supraspinatus','subscapularis'):     # le tendon du chef long du biceps, au contact de la tête humérale, est contourné comme un os
            i=np.where((BRUT<(12 if L[0]=='supraspinatus' else 7))&(G[...,2]>-345)&(G[...,0]<-125));g2=np.load('groupe2.npz');w=(g2['musculus_biceps_brachii_dx/v'],g2['musculus_biceps_brachii_dx/t']);d=np.minimum(BRUT[i],dehors(w[0],w[1],G[i]));Z=BRUT.copy();Z[i]=d
            OSF[:]=gaussian_filter(Z,.6)
        for n in L:
            if n in qui:
                v,t,X,N=construire(n,a);k=f'musculus_{n}_dx';r[k+'/v'],r[k+'/t'],r[k+'/X'],r[k+'/N']=v,t,X,N
            a.append((v,t))
        return r
    for r in [f(qui)]:R.update(r)
    np.savez(f'c_{qui[0]}.npz',**R)
