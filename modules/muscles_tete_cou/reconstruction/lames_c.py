"""Lames minces du cou et de la tête : platysma et ventre frontal (tracés relevés puis lissés), galéa, fascias temporal, massétérique et cervical (construits par calcul sur les muscles relevés). Épaisseurs choisies."""
import sys;sys.path[:0]=['/tmp/mus','/tmp/mus/co']
from fascias_tr import *
from remplissage import rempl
from tendons_tr import _L
import mailler_c as MC, mailler_tr as MT
from seg_c import lire,reech
for k in _L.files:Z[k]=_L[k]
G=lire('/tmp/mus/g/face.txt');Vt=np.load('/tmp/mus/vt.npy',mmap_mode='r');P=dict(np.load('/tmp/mus/ventres_c.npz'));SG=lambda c:-1 if c=='dx' else 1
def surf(n):v,t=P[n+'/v'].astype(float),P[n+'/t'];return np.concatenate([v,v[t].mean(1)])
def relevee(k,c,n=44,pas=2):
    """nappe passant par les traits relevés, chaque point ramené sur la ligne sombre la plus proche"""
    K=G[f"{k}_{'d' if c=='dx' else 's'}"];ks=sorted(K);T=np.stack([reech(K[a][0],n) for a in ks]);zz=np.arange(ks[0],ks[-1]+1,pas);A=np.stack([[np.interp(zz,ks,T[:,j,i]) for i in(0,1)] for j in range(n)]);A=A.transpose(2,0,1).copy()
    d=np.gradient(A,axis=1);u=np.stack([-d[...,1],d[...,0]],-1);u/=np.linalg.norm(u,axis=-1,keepdims=True)+1e-9;s=np.arange(-4,4.1,.5);C=np.zeros(A.shape[:2]+(len(s),))
    for i,z in enumerate(zz):
        im=nd.gaussian_filter(np.asarray(Vt[z-1001]).astype('f4').sum(-1),.7);q=A[i][:,None]+s[None,:,None]*u[i][:,None];C[i]=nd.map_coordinates(im,[q[...,1]-30,q[...,0]-130],order=1)
    C=nd.gaussian_filter(C,(3,3,.8))+4*np.abs(s);dec=nd.gaussian_filter(s[C.argmin(-1)],(4,4),mode='nearest');A+=dec[...,None]*u;A=nd.gaussian_filter(A,(3,1.5,0),mode='nearest');print(k,c,'recalage du trait : %.1f pixels en moyenne'%np.abs(dec).mean())
    MT.OSM[k]=MC.osm(k,c);v=MT.vers(np.stack([np.repeat(zz[:,None],n,1),A[...,1],A[...,0]],-1).reshape(-1,3).astype(float),np.zeros(3),c,k).reshape(len(zz),n,3);return grille(v)
def platysma(c):return relevee('PLA',c)
def frontal(c):return relevee('FRO',c,30)
CRA=['os_frontale','os_occipitale','os_sphenoideum']+[f'{b}_{c}' for b in('os_parietale','os_temporale','os_zygomaticum') for c in('dx','sn')]
def galea(_):
    v=np.concatenate([os_(b)[0] for b in CRA]);C=np.array([-7.,-5.,-125.]);w=v-C;r=np.linalg.norm(w,axis=1);b=np.degrees(np.arcsin(w[:,0]/r));a=np.degrees(np.arctan2(w[:,2],-w[:,1]));A=np.arange(24,204,2.);B=np.arange(-62,62.1,2.);a=np.where(a<-90,a+360,a);R=np.zeros((len(A)+1,len(B)+1));np.maximum.at(R,(np.clip(((a-A[0])/2+.5).astype(int),0,len(A)),np.clip(((b-B[0])/2+.5).astype(int),0,len(B))),np.where((a>A[0]-1)&(a<A[-1]+1)&(np.abs(b)<63),r,0));R=R[:-1,:-1];R[R<55]=np.nan;R=rempl(R,1.2)+1.6
    a_,b_=np.radians(A)[:,None],np.radians(B)[None];g=np.stack([R*np.sin(b_),-R*np.cos(b_)*np.cos(a_),R*np.cos(b_)*np.sin(a_)],-1)+C
    # bord : du haut des ventres frontaux à la ligne nuchale supérieure, sans descendre sous la ligne temporale
    lim=np.interp(A,[24,40,70,110,150,180,204],[30,34,42,46,46,40,30]);ok=np.abs(B)[None]<=lim[:,None];e=zone('os_occipitale','Protuberantia occipitalis externa').mean(0);ok&=~((A[:,None]>150)&(g[...,2]<e[2]+1.5));return grille(g,ok)
def plan(ns,bs,c,y,z,ec,pas=2.,bord=0.):
    """nappe posée sur la face latérale : x le plus en dehors, sur une grille (y, z)"""
    p=np.concatenate([surf(f'{n}_{c}') for n in ns]);b=np.concatenate([os_(q)[0] for q in bs]);yy=np.arange(y[0],y[1],pas);zz=np.arange(z[0],z[1],pas);s=SG(c)
    def pose(q):
        R=np.full((len(yy)+1,len(zz)+1),-np.inf);i=((q[:,1]-yy[0])/pas+.5).astype(int);j=((q[:,2]-zz[0])/pas+.5).astype(int);k=(q[:,1]>yy[0]-1)&(q[:,2]>zz[0]-1)&(i<=len(yy))&(j<=len(zz));np.maximum.at(R,(i[k],j[k]),s*(q[k,0]+7));return R[:-1,:-1]
    M,Bn=pose(p),pose(b);X=np.maximum(M,Bn);m=nd.binary_closing(np.pad(np.isfinite(M),10),iterations=3)[10:-10,10:-10];X[~np.isfinite(X)|(X<15)]=np.nan;X=rempl(X,.9)+ec;ok=nd.binary_fill_holes(m)
    if bord:ok=nd.distance_transform_edt(~ok)*pas<bord
    ok=nd.gaussian_filter(ok.astype(float),1.5)>.5;return grille(np.stack([s*X-7,np.repeat(yy[:,None],len(zz),1),np.repeat(zz[None],len(yy),0)],-1),ok)
def temporal(c):return plan(['musculus_temporalis'],['os_frontale',f'os_parietale_{c}',f'os_temporale_{c}','os_sphenoideum',f'os_zygomaticum_{c}'],c,(-86,14),(-168,-70),.7,bord=5)
def masseterique(c):return plan(['musculus_masseter'],['mandibula',f'os_zygomaticum_{c}'],c,(-86,-20),(-240,-166),.6,bord=2)
def enveloppe(ns,z,C,ec,garde):
    p=np.concatenate([surf(n) for n in ns if n+'/v' in P]);zz=np.arange(*z,2.5);T=np.arange(-180,180,3.);R=np.full((len(zz),len(T)),np.nan);cy=np.interp(zz,*C)
    for i,a in enumerate(zz):
        q=p[np.abs(p[:,2]-a)<1.8];t=np.degrees(np.arctan2(q[:,0]+7,-(q[:,1]-cy[i])));r=np.hypot(q[:,0]+7,q[:,1]-cy[i]);j=((t+180)/3).astype(int)%len(T)
        for k in np.unique(j):R[i,k]=r[j==k].max()
    w=40;R=np.concatenate([R[:,-w:],R,R[:,:w]],1);R[R>garde]=np.nan;R=rempl(R,1.3)
    for _ in range(12):R=np.maximum(R,nd.gaussian_filter(R,(1.2,2.5),mode='nearest'))   # tend la nappe entre deux muscles
    R=nd.gaussian_filter(R,1)[:,w:-w]+ec;R=np.concatenate([R,R[:,:1]],1);t=np.radians(np.r_[T,180.])+np.radians(1.5);return np.stack([R*np.sin(t)-7,cy[:,None]-R*np.cos(t),np.repeat(zz[:,None],len(t),1)],-1),np.degrees(t),zz,R
CO_=([-330,-190],[8,2])
def ferme(g,ok):
    v,t=grille(g,ok);_,i,j=np.unique(np.round(v,3),axis=0,return_index=True,return_inverse=True);t=j.ravel()[t];t=t[(t[:,0]!=t[:,1])&(t[:,1]!=t[:,2])&(t[:,0]!=t[:,2])];u,t=np.unique(t,return_inverse=True);return v[i][u],t.reshape(-1,3)
def superficielle(_):
    ns=[f'{n}_{c}' for n in('musculus_sternocleidomastoideus','musculus_trapezius','musculi_sternohyoideus_et_sternothyroideus') for c in('dx','sn')]+[]
    g,t,z,R=enveloppe(ns,(-316,-226),CO_,.8,74);a=np.abs(t)[None];ok=(z[:,None]>-258)|(a<np.interp(z,[-316,-285,-258],[62,95,180])[:,None]);return ferme(g,ok&(R<76))
def prevertebrale(_):
    ns=[f'{n}_{c}' for n in('musculus_scalenus_anterior','musculus_scalenus_medius_et_posterior','musculus_levator_scapulae','musculus_splenius_capitis_et_cervicis','musculus_longus_capitis','musculus_longus_colli','musculus_semispinalis_capitis') for c in('dx','sn')];g,t,z,R=enveloppe(ns,(-306,-192),CO_,.6,70);return ferme(g,np.ones(R.shape,bool)&(R<72))
NM=dict(platysma='platysma_{}',frontal='venter_frontalis_musculi_occipitofrontalis_{}',galea='galea_aponeurotica',temporal='fascia_temporalis_{}',masseterique='fascia_masseterica_{}',superficielle='lamina_superficialis_fasciae_cervicalis',prevertebrale='lamina_prevertebralis_fasciae_cervicalis')
def fun(a):
    k,c=a;v,t=globals()[k](c);return NM[k].format(c),lisse_o(v,t,15)[0].astype('f4'),np.asarray(t,'i4')
if __name__=='__main__':
    J=[(k,c) for k in NM for c in(('dx','sn') if '{' in NM[k] else (None,))]
    with ProcessPoolExecutor(5) as Q:R_=list(Q.map(fun,J))
    D={n:(v,t) for n,v,t in R_};L=D['lamina_superficialis_fasciae_cervicalis'][0].astype(float);from scipy.interpolate import griddata
    cyl=lambda p,c=CO_:(lambda cy:(np.arctan2(p[:,0]+7,-(p[:,1]-cy)),np.hypot(p[:,0]+7,p[:,1]-cy),cy))(np.interp(p[:,2],*c))
    a,r,_=cyl(L);k=np.abs(a)<2.4
    for c in('dx','sn'):   # le platysma passe en dehors de la lame superficielle
        p,t=D['platysma_'+c];p=p.astype(float);b,q,cy=cyl(p);m=griddata(np.c_[a[k]*50,L[k,2]],r[k],np.c_[b*50,p[:,2]]);m2=griddata(np.c_[a[k]*50,L[k,2]],r[k],np.c_[b*50,p[:,2]],'nearest');w=np.clip((-216-p[:,2])/10,0,1);e=np.maximum(np.where(np.isfinite(m),m,m2)+1.5-q,0)*w;print('platysma',c,'écarté de %.1f mm en moyenne, %.1f au plus'%(e.mean(),e.max()));q=q+e;p[:,0]=q*np.sin(b)-7;p[:,1]=cy-q*np.cos(b);D['platysma_'+c]=(lisse_o(p,t,8)[0].astype('f4'),t)
    R_=[(n,)+D[n] for n,_,_ in R_]
    np.savez('/tmp/mus/nappes_c.npz',**{n+s:x for n,v,t in R_ for s,x in(('/v',v),('/t',t))})
    for n,v,t in R_:print(n,len(v),v.min(0).round(),v.max(0).round())
