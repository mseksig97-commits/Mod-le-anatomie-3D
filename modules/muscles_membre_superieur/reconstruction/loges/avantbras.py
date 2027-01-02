"""Muscles de l'avant-bras redessinés sur les os. Chaque muscle est une suite de sections elliptiques
(hauteur : centre x, centre y, demi-largeur, demi-épaisseur, angle de la largeur en degrés).
Les muscles se partagent l'espace (aucun ne traverse son voisin), la surface d'ensemble est adoucie,
puis les os et les muscles du bras sont retirés. Sous le poignet, les tendons existants sont gardés."""
import sys;sys.path[:0]=['/tmp/sy','/tmp/mu','/tmp/ep1']
import numpy as np
from scipy.interpolate import PchipInterpolator as PC
from scipy.ndimage import gaussian_filter,map_coordinates
from coiffe import dehors,mailler,volume,O,sg
def S(t):return np.array([[float(x) for x in l.split()] for l in t.split(';')])
M={
'brachioradialis':S("-470 -221 9 4 2.5 90;-500 -227 0 7.5 5 60;-540 -237 -16 12.5 7.5 40;-570 -245 -22 13.5 8 35;-610 -255 -22 13 7 42;-650 -266 -17 10.5 5 55;-690 -276 -12 6 3.2 70;-730 -283 -9 3.2 2.2 80;-776 -291 -7 2.4 1.9 90"),
'extensor_carpi_radialis_longus':S("-522 -223 10 3 2 90;-550 -235 -3 9 6 60;-585 -247 -8 11 7 70;-620 -258 -8 10.5 6.5 75;-660 -270 -7 8 4.5 85;-700 -278 -4 3.8 2.6 90;-730 -284 -2 2.5 2 90;-765 -291 1 2.5 2 90;-800 -296 -4 2.5 2 90"),
'extensor_carpi_radialis_brevis':S("-553 -233 7 3 3 0;-585 -244 3 9.5 6.5 80;-625 -256 3 10.5 6.5 70;-670 -267 4 8.5 5.5 70;-710 -275 6 4.8 3.2 70;-740 -281 6 2.7 2.1 0;-775 -287 3 2.6 2 0;-800 -291 -1 2.6 2 0"),
'extensor_digitorum':S("-558 -229 13 3 3 0;-590 -239 19 8.5 7 40;-630 -248 20 10.5 6.5 35;-680 -259 18 9.5 5 30;-720 -267 16 7.5 3.6 20;-760 -274 11 6.5 2.6 10;-800 -277 5 6 2.2 0"),
'extensor_digiti_minimi':S("-562 -228 16 2 2 0;-600 -235 23 5 3.8 30;-650 -247 25 5 3.8 30;-700 -256 20 4.2 3 20;-750 -264 7 2.5 2 0;-772 -266 0 2.4 2 0;-786 -266 3 2.2 1.8 0;-800 -266 3 2.2 1.8 0"),
'extensor_carpi_ulnaris':S("-560 -222 18 3 3 0;-590 -227 27 7 5.5 20;-630 -235 29 8 6.5 20;-680 -243 25 7 5.5 25;-720 -249 20 5 3.8 30;-750 -254 13 3 2.3 20;-800 -258 1 2.6 2.1 0"),
'anconeus':S("-557 -229 17 7 4.5 45;-575 -228 25 10 5 30;-595 -226 29 8 4 20;-616 -224 29 3.5 2.2 0"),
'supinator':S("-565 -224 11 8 7 0;-585 -233 6 12 11 0;-610 -237 2 12.5 11 0;-635 -247 3 9.5 8.5 0;-655 -256 2 6 5 0"),
'pronator_teres':S("-540 -191 6 5 4 0;-565 -196 -12 11 7 -40;-590 -208 -22 12 7.5 -30;-620 -227 -19 11 6.5 -40;-648 -246 -11 8 4.5 -50;-672 -260 -4 5 2.5 -80"),
'flexor_carpi_radialis':S("-548 -189 7 4 4 0;-580 -194 -13 7.5 6.5 0;-620 -215 -29 9.5 6 0;-660 -239 -28 8 5.5 20;-700 -262 -21 4.5 3.2 20;-740 -280 -17 2.8 2.2 0;-780 -288 -20 2.6 2.1 0;-790 -295 -17 2.6 2.1 0;-800 -299 -13 2.6 2.1 0;-804 -301 -11 2.4 2 0;-809 -303 -9 2.2 1.9 0"),
'flexor_carpi_ulnaris':S("-548 -188 12 4 4 0;-570 -192 13 8 8 60;-600 -199 7 11.5 7 65;-640 -214 4 12 6.5 55;-690 -231 -5 9.5 5.5 50;-730 -244 -13 6 4 50;-765 -251 -19 3.2 2.6 0;-800 -254 -22 3 2.4 0"),
'flexor_digitorum_superficialis':S("-550 -191 9 4 3 0;-575 -200 -5 10 7.5 -20;-600 -208 -12 12.5 7.5 -20;-640 -231 -17 17 8 25;-690 -251 -16 16 7 15;-730 -262 -18 12.5 5.5 10;-765 -268 -21 8.5 3.4 5;-800 -270 -23 7.5 2.8 0"),
'flexor_digitorum_profundus':S("-583 -214 9 6 6 0;-610 -220 7 12.5 10 30;-650 -232 4 15 10 25;-700 -248 0 14 8.5 15;-735 -257 -5 12.5 6.5 10;-765 -264 -12 11 4 5;-800 -267 -18 9.5 3.2 0"),
'flexor_pollicis_longus':S("-605 -240 -5 4 4 0;-640 -254 -8 8 5.5 30;-690 -268 -8 8 5.5 30;-730 -275 -11 5.5 4.5 30;-765 -280 -17 3.8 2.8 20;-800 -282 -22 3.2 2.4 0"),
'pronator_quadratus':S("-733 -258 -2 9 3 -8;-742 -263 -6 16 5 -8;-755 -266 -7 18 5.5 -8;-768 -268 -8 17 5 -8;-778 -268 -8 12 3.5 -8"),
'abductor_pollicis_longus_et_extensor_pollicis_brevis':S("-638 -248 14 4 3 0;-680 -259 7 7.5 4.5 -20;-715 -273 7 8 4.2 -30;-745 -287 0 6 3.5 -70;-768 -296 -9 4 2.6 -80;-800 -301 -19 3.4 2.2 -80"),
'extensor_pollicis_longus':S("-665 -248 12 3 3 0;-700 -257 12 6 3.6 -20;-740 -268 10 4 2.8 -20;-765 -275 7 2.4 2 0;-781 -283 4 2.2 1.9 0;-792 -292 1 2.2 1.9 0;-800 -303 -5 2.2 1.9 0"),
'extensor_indicis':S("-690 -248 12 3 2.5 0;-725 -257 12 6 3.2 -20;-760 -266 8 3 2.2 0;-780 -275 3 2 1.7 0;-792 -282 3 2 1.7 0;-800 -287 5 2 1.7 0;-812 -295 5 1.8 1.6 0;-830 -304 -1 1.8 1.6 0;-848 -309 -1 1.8 1.6 0;-862 -315 -2 1.8 1.6 0;-871 -320 -4 1.8 1.6 0"),
}
SANS_MAIN=("extensor_indicis","flexor_carpi_radialis",'brachioradialis','anconeus','supinator','pronator_teres','pronator_quadratus')
EPAIS={};PROFONDS=('supinator','pronator_quadratus','anconeus','extensor_digitorum','abductor_pollicis_longus_et_extensor_pollicis_brevis')   # dans cet ordre : chacun cède au précédent
# élargissement réglé pour approcher les volumes publiés (Vidt 2012)
K={'brachioradialis':1.1,'extensor_carpi_radialis_longus':1.55,'extensor_carpi_radialis_brevis':1.35,'extensor_digitorum':1.3,'extensor_digiti_minimi':1.25,'extensor_carpi_ulnaris':1.15,'anconeus':1.12,'supinator':1.1,'pronator_teres':1.5,'flexor_carpi_radialis':1.4,'flexor_carpi_ulnaris':1.22,'flexor_digitorum_superficialis':1.25,'flexor_digitorum_profundus':1.35,'flexor_pollicis_longus':1.3,'abductor_pollicis_longus_et_extensor_pollicis_brevis':1.2,'extensor_pollicis_longus':1.35,'extensor_indicis':1.3}
PAS=.75;ECART=.6;COUPE=-790.;EPAIS={}
PROFONDS=("supinator","pronator_quadratus","anconeus","abductor_pollicis_longus_et_extensor_pollicis_brevis","extensor_pollicis_longus","extensor_indicis","extensor_digiti_minimi","extensor_digitorum","extensor_carpi_radialis_brevis")  # dans cet ordre : chacun cède au précédent
SANS_MAIN=("extensor_indicis","flexor_carpi_radialis","brachioradialis","anconeus","supinator","pronator_teres","pronator_quadratus")
def params(n,z):
    s=M[n][::-1].copy();k=K.get(n,1.);m=1+(k-1)*sg(np.minimum(s[:,3],s[:,4]),2.8,5.);s[:,3]*=m;s[:,4]*=m;return [PC(s[:,0],s[:,i])(z) for i in range(1,6)],(s[0,0],s[-1,0])
def champs(ks):
    lo=np.array((-326,-48,-874.));hi=np.array((-172,44,-466.))
    ax=[np.arange(a,b,PAS,dtype='f4') for a,b in zip(lo,hi)];shp=tuple(len(a) for a in ax)
    X,Y=np.meshgrid(ax[0],ax[1],indexing='ij')
    def section(n,zk):
        (x,y,a,b,th),(z0,z1)=params(n,np.clip(zk,M[n][-1,0],M[n][0,0]));c,s=np.cos(np.radians(th)),np.sin(np.radians(th))
        u=(X-x)*c+(Y-y)*s;v=-(X-x)*s+(Y-y)*c;d=np.sqrt(np.abs(u/a)**2.3+np.abs(v/b)**2.3)**(2/2.3)
        dz=max(0,zk-z1,z0-zk);s_=(d-1)*min(a,b)
        if dz>0:s_=np.sqrt(np.maximum(s_,0)**2+dz**2)+np.minimum(s_,0)*max(0,1-dz/3)
        return s_.astype('f4'),(d-1).astype('f4')
    S_={n:np.full(shp,30.,'f4') for n in ks}
    ENV=np.full(shp,30.,'f4');B1=np.full(shp,30.,'f4');B2=np.full(shp,30.,'f4');I1=np.zeros(shp,'i1');N_={n:np.full(shp,30.,'f4') for n in ks}
    for i,n in enumerate(ks):
        z0,z1=M[n][-1,0],M[n][0,0]
        for k,zk in enumerate(ax[2]):
            if zk<z0-6 or zk>z1+6:continue
            s,nn=section(n,zk);nn=np.where((s<3)&(zk>=z0-1.5)&(zk<=z1+1.5),nn,30.);S_[n][:,:,k]=s;N_[n][:,:,k]=nn
    for i,n in enumerate(ks):
        k_=4.;h=np.clip(.5+.5*(S_[n]-ENV)/k_,0,1);ENV=S_[n]*(1-h)+ENV*h-k_*h*(1-h);del h
        m=N_[n]<B1;B2=np.where(m,B1,np.minimum(B2,N_[n]));I1[m]=i;B1=np.where(m,N_[n],B1)
    return lo,ax,S_,ENV,B1,B2,I1,N_
def obstacles(lo,ax,F,A):
    p=2.;g=np.stack(np.meshgrid(*[np.arange(a[0],a[-1]+p,p) for a in ax],indexing='ij'),-1)
    D=np.full(g.shape[:-1],30.)
    L=[(O[b+'/v'],O[b+'/t']) for b in('humerus_dx','radius_dx','ulna_dx','os_scaphoideum_dx','os_lunatum_dx','os_trapezium_dx','os_pisiforme_dx','os_triquetrum_dx') if b+'/v' in O]
    L+=[(F[k],F[k[:-1]+'t']) for k in F if k.endswith('_dx/v') and any(x in k for x in('triceps','biceps_brachii','brachialis'))]
    L+=[(A[k],A[k[:-1]+'t']) for k in A if k.startswith('aponeurosis_tricip') and k.endswith('_dx/v')]
    for v,t in L:
        if v[:,2].min()<ax[2][-1] and v[:,2].max()>ax[2][0]:D=np.minimum(D,dehors(v,t.astype(int),g))
    q=np.stack(np.meshgrid(*[np.arange(len(a))*PAS/p for a in ax],indexing='ij'),0)
    return map_coordinates(D.astype('f4'),q,order=1,mode='nearest')
def tendons(ks,lo,ax):
    """Âme continue de chaque tendon mince : un cordon le long de son axe, repoussé hors des os, pour qu'aucun partage ne le coupe."""
    B=[(O[b+'/v'],O[b+'/t'].astype(int)) for b in('humerus_dx','radius_dx','ulna_dx','os_scaphoideum_dx','os_lunatum_dx','os_trapezium_dx','os_trapezoideum_dx','os_pisiforme_dx','os_triquetrum_dx') if b+'/v' in O]
    dos=lambda p:np.min([dehors(v,t,p) for v,t in B],0)
    X,Y=np.meshgrid(ax[0],ax[1],indexing='ij');T={}
    for n in ks:
        z=np.arange(M[n][-1,0],M[n][0,0]+.1,1.);(x,y,a,b,th),_=params(n,z);m=np.minimum(a,b);r=np.clip(.8*m,1.3,2.2);mince=m<=3.6
        P=np.c_[x,y,z].astype(float)
        for _ in range(6):
            d=dos(P);g=np.stack([(dos(P+e)-d) for e in np.eye(3)*.5],1)/.5;g[:,2]=0;g/=np.maximum(np.linalg.norm(g,axis=1,keepdims=True),1e-6)
            P+=g*np.maximum(r+.5-d,0)[:,None]
        P[:,0]=gaussian_filter(P[:,0],2);P[:,1]=gaussian_filter(P[:,1],2)
        pente=np.sqrt(1+np.gradient(P[:,0])**2+np.gradient(P[:,1])**2)
        f=np.full(tuple(len(a) for a in ax),30.,'f4')
        for k,zk in enumerate(ax[2]):
            if zk<z[0]-1 or zk>z[-1]+1:continue
            j=int(np.argmin(abs(z-zk)))
            if mince[j]:f[:,:,k]=(np.hypot(X-P[j,0],Y-P[j,1])-r[j]*pente[j]**.5)/pente[j]**.5
        T[n]=f
    return T
def construire():
    F=dict(np.load('/tmp/mu/finis_avant_avantbras.npz'));A=np.load('/tmp/mu/autres_m.npz');A={k:A[k] for k in A.files if k.startswith('aponeurosis_tricip')}
    ks=list(M);lo,ax,S_,ENV,B1,B2,I1,N_=champs([n for n in ks if n not in PROFONDS]);os_=obstacles(lo,ax,F,A);R={}
    _,_,SP,*_=champs(list(PROFONDS));PR=np.full(os_.shape,30.,'f4')
    for n in PROFONDS:SP[n]=np.maximum(SP[n],ECART-PR);PR=np.minimum(PR,np.maximum(SP[n],.35-os_))
    TD=tendons(ks,lo,ax)
    for i,n in enumerate(ks):
        if n in PROFONDS:f=np.maximum(SP[n],.35-os_)
        else:
            j=[m for m in ks if m not in PROFONDS].index(n);autre=np.where(I1==j,B2,B1)
            f=np.maximum.reduce([S_[n]-3.5,ENV-.2,(N_[n]-autre)*2.2+ECART/2,.35-os_,ECART-PR])
        for m2 in ks:
            if m2!=n:f=np.maximum(f,ECART-TD[m2])
        f=np.minimum(f,np.maximum(TD[n],.3-os_))
        k=f'musculus_{n}_dx';idx=np.where((f<1.5)|((TD[n]<.5)&((os_>.3)|(n=='flexor_carpi_radialis'))));
        if not len(idx[0]):print('VIDE',n);continue
        i0=np.maximum(np.min(idx,1)-4,0);i1=np.minimum(np.max(idx,1)+5,f.shape);f=f[i0[0]:i1[0],i0[1]:i1[1],i0[2]:i1[2]];l=lo+i0*PAS
        f=gaussian_filter(np.clip(f,-4,4),1.0/PAS)
        ame=tuple(slice(p,q) for p,q in zip(i0,i1));f=np.minimum(f,np.maximum(TD[n][ame],.3-os_[ame]))          # après le lissage, qui effacerait le cordon
        if n=='flexor_carpi_radialis':                       # le tendon passe dans la gouttière du trapèze, non modélisée : le cordon n'y est pas coupé
            kz=np.where(l[2]+np.arange(f.shape[2])*PAS<-795)[0];f[:,:,kz]=np.minimum(f[:,:,kz],TD[n][ame][:,:,kz])
        if n not in SANS_MAIN and k+'/v' in F and F[k+'/v'][:,2].min()<COUPE-8:
            v0,t0=F[k+'/v'].astype(float),F[k+'/t'].astype(int);m=v0[:,2]<COUPE+12
            a=np.minimum(l,v0[m].min(0)-3);b=np.maximum(l+(np.array(f.shape)-1)*PAS,v0[m].max(0)+3);b[2]=l[2]+(f.shape[2]-1)*PAS
            a=l-np.ceil((l-a)/PAS)*PAS;n_=np.ceil((b-a)/PAS).astype(int)+1;g=np.full(n_,4.,'f4');o=np.round((l-a)/PAS).astype(int)
            g[o[0]:o[0]+f.shape[0],o[1]:o[1]+f.shape[1],o[2]:o[2]+f.shape[2]]=f
            zz=a[2]+np.arange(n_[2])*PAS;kz=np.where(zz<COUPE+16)[0]
            q=np.stack(np.meshgrid(a[0]+np.arange(n_[0])*PAS,a[1]+np.arange(n_[1])*PAS,zz[kz],indexing='ij'),-1)
            old=np.clip(dehors(v0,t0,q),-4,4).astype('f4');w=sg(zz[kz],COUPE-9,COUPE+13).astype('f4')
            g[:,:,kz]=g[:,:,kz]*w+old*(1-w)
            f,l=g,a
        v,t=mailler(f,PAS,l)
        (x,y,a_,b_,th),(z0,z1)=params(n,np.clip(v[:,2],M[n][-1,0],M[n][0,0]));c,s=np.cos(np.radians(th)),np.sin(np.radians(th))
        u=((v[:,0]-x)*c+(v[:,1]-y)*s)/a_;w=(-(v[:,0]-x)*s+(v[:,1]-y)*c)/b_
        te=1-sg(np.minimum(a_,b_),2.4,4.6);T_=np.where(v[:,2]<COUPE,1.,te)
        R[k+'/v'],R[k+'/t'],R[k+'/T'],R[k+'/p']=v,t,T_,np.c_[u*M[n][:,3].max()*1.2,w*M[n][:,4].max()*1.2,np.full(len(v),60.*i)]
        print(n,'volume',round(volume(v,t),1),'faces',len(t),flush=True)
    return R
if __name__=='__main__':np.savez('avantbras.npz',**construire())
