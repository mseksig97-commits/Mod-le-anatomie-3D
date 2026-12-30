"""Masse musculaire d'un homme musclé sur le squelette du modèle : champ de déplacement unique et continu pour tout le corps.
Chaque muscle reçoit une croissance en travers de ses fibres (en épaisseur pour les nappes) ; os, ligaments et parois profondes ne bougent pas ;
le champ u minimise w|grad u - G|^2, donc les voisins se poussent sans se traverser. masse.py <entrée> <sortie> <corps_autres.npz|-> <autres_sortie>"""
import sys,os,glob,re,json,numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree as K
from concurrent.futures import ProcessPoolExecutor
from champ import scene
import open3d as o3d
S=3.;LO=np.array([-300.,-150.,-1790.]);HI=np.array([310.,150.,-40.])
# volume visé / volume actuel. Membre inférieur : moyennes de 31 sprinteurs (Miller 2024, tableau 2), ramenées à la taille du squelette (1,70 m / 1,78 m)^3 = 0,87, par groupe.
E3=(1.70/1.78)**3
def table(V):
    g=lambda *n:sum(V[x] for x in n);R={}
    def grp(cible,*n):
        f=cible*E3/g(*n)
        for x in n:R[x]=f
    grp(1344,'gluteus_maximus');grp(410,'gluteus_medius');grp(173,'gluteus_minimus');grp(413+958+817+542,'rectus_femoris','vastus_lateralis','vastus_intermedius','vastus_medialis')
    grp(332+366+279+137,'semimembranosus','semitendinosus','biceps_femoris_caput_longum','biceps_femoris_caput_breve');grp(864,'adductor_magnus');grp(148,'gracilis');grp(224,'sartorius');grp(94,'tensor_fasciae_latae')
    grp(631,'psoas_major','iliacus');grp(175+268,'gastrocnemius_caput_laterale','gastrocnemius_caput_mediale');grp(526,'soleus');grp(278,'tibialis_anterior','extensor_digitorum_longus_et_fibularis_tertius','extensor_hallucis_longus')
    # sans mesure publiée lue : facteurs choisis
    CH={1.65:'deltoideus',1.9:'pectoralis_major latissimus_dorsi biceps_brachii triceps_brachii_caput_longum triceps_brachii_caput_laterale triceps_brachii_caput_mediale trapezius rectus_abdominis',
        1.6:'brachialis brachioradialis extensor_carpi_radialis_longus extensor_carpi_radialis_brevis extensor_digitorum extensor_carpi_ulnaris flexor_carpi_radialis flexor_carpi_ulnaris flexor_digitorum_superficialis flexor_digitorum_profundus pronator_teres teres_major infraspinatus supraspinatus serratus_anterior obliquus_externus_abdominis longissimus_thoracis iliocostalis adductor_longus adductor_brevis pectineus coracobrachialis fibularis_longus',
        1.15:'sternocleidomastoideus splenius_capitis_et_cervicis masseter temporalis',1.35:'levator_scapulae rhomboideus_major_et_minor teres_minor subscapularis semispinalis_capitis obliquus_internus_abdominis tibialis_posterior flexor_hallucis_longus flexor_digitorum_longus fibularis_brevis flexor_pollicis_longus supinator anconeus'}
    for f,n in CH.items():
        for x in n.split():R[x]=f
    return R
NAP='obliquus_(ext|int)ernus_abd|latissimus|trapezius|serratus_ant|rhomboid|pectoralis_major|rectus_abdominis'
court=lambda n:re.sub('^(musculus|musculi)_','',n)[:-3]
def vol(v,t):q=v[t].astype(float);return abs(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2])))/6000
def ligne(z):
    """axe et demi-largeur choisie de la ligne blanche (mm)"""
    Z=[-950,-890,-740,-715,-680,-560,-500,-460];xc=np.interp(z,[-905,-495],[-7.5,5.]);return xc,np.interp(z,Z,[.8,1.,2.,3.5,3.5,3.,2.,2.])
def bandes(v,T):
    """hauteur des intersections tendineuses, d'après la teinte"""
    m=(T>.5)&(v[:,2]<-560)&(v[:,2]>-800);h,_=np.histogram(v[m,2],np.arange(-800,-556,4));h=nd.gaussian_filter1d(h.astype(float),1.5);i=[k for k in range(1,len(h)-1) if h[k]>h[k-1] and h[k]>=h[k+1] and h[k]>.25*h.max()];return [-798+4*k for k in i]
def lire(f):
    z=np.load(f);n=os.path.basename(f)[:-4];v,t,T,p=z['v'].astype(float),z['t'],z['T'],z['p'].astype(float);a,b,c=v[t[:,0]],v[t[:,1]],v[t[:,2]];N=np.cross(b-a,c-a);A=np.linalg.norm(N,axis=1)+1e-9;N/=A[:,None]
    d=sum(np.cross(N,(c,a,b)[i]-(b,c,a)[i])[:,:,None]*p[t[:,i]][:,None,:] for i in range(3))/A[:,None,None]     # gradient de p
    w,U=np.linalg.eigh(np.einsum('tik,tjk->tij',d,d)+1e3*np.einsum('ti,tj->tij',N,N));f3=U[:,:,0];g=(a+b+c)/3;s=max(1,len(g)//6000);Q=np.einsum('ti,tj->tij',f3,f3)[::s];QN=np.einsum('ti,tj->tij',N,N)[::s];TT=T[t].mean(1)[::s]
    lo=np.floor((v.min(0)-LO)/S).astype(int);hi=np.ceil((v.max(0)-LO)/S).astype(int)+1;q=np.stack(np.meshgrid(*[np.arange(x,y) for x,y in zip(lo,hi)],indexing='ij'),-1).reshape(-1,3);q=q[((q>=0)&(q<np.ceil((HI-LO)/S))).all(1)]
    oc=scene([(v,t)]).compute_occupancy(o3d.core.Tensor((q*S+LO).astype('f4')),nsamples=3).numpy()>.5;q=q[oc]
    if not len(q):return n,q,None,None,vol(v,t),None
    i=K(g[::s]).query(q*S+LO,k=24)[1];nap=re.search(NAP,n) is not None;M=(QN if nap else Q)[i].mean(1);w,U=np.linalg.eigh(M);e=U[:,:,2];P=np.einsum('ti,tj->tij',e,e);P=P if nap else np.eye(3)-P
    return n,q,P.astype('f4'),TT[i].mean(1).astype('f4'),vol(v,t),(bandes(v,T) if 'rectus_abd' in n else None)
def deplacer_blanche(v,bord,sg_=None):
    """rapproche les bords médiaux de la gaine et des droits de la ligne médiane, sans toucher au profond"""
    v=v.copy();z=v[:,2];xc,hw=ligne(z);r=v[:,0]-xc;sg=np.sign(r);s=np.abs(r);e=np.where(sg<0,np.interp(z,bord['z'],bord['dx']),np.interp(z,bord['z'],bord['sn']));e=np.maximum(e,hw);L=85.
    q=np.clip((s-e)/L,0,1);n=np.where(s<e,s*hw/e,s-(e-hw)*(1-q)**2*(1+2*q));w=np.clip((-v[:,1]-45)/20,0,1)*np.clip((z+960)/30,0,1)*np.clip((-455-z)/20,0,1);v[:,0]=xc+sg*(s+(n-s)*w)
    # paroi antérieure ramenée vers la corde xiphoïde-pubis : le ventre du sujet couché fait saillie, choix de forme
    c=np.interp(z,[-905,-495],[-72.,-84.]);sa=np.interp(z,bord['z'],bord['y']);dy=.4*np.clip(c-sa,0,None);dy=np.minimum(dy,nd.map_coordinates(bord['libre'],[(v[:,0]+200)/4,(z+960)/4],order=1,mode='nearest'));v[:,1]+=dy*np.clip((-v[:,1]-15)/60,0,1)**1.;return v
def bords(E_):
    bord=dict(z=np.arange(-910,-470,5.))
    for cs,sg in(('dx',-1),('sn',1)):
        B=[]
        for z in bord['z']:
            xc,_=ligne(z);m=[]
            for n in('rectus_abdominis','obliquus_externus_abdominis'):
                v=np.load(f'{E_}/musculus_{n}_{cs}.npz')['v'];a=v[(np.abs(v[:,2]-z)<3)&(v[:,1]<-50)]
                if len(a):m.append(np.percentile(sg*(a[:,0]-xc),1))
            B.append(np.max(m) if m else np.nan)
        B=np.array(B);o=np.isfinite(B);bord[cs]=nd.gaussian_filter1d(np.interp(bord['z'],bord['z'][o],B[o]),2)
    B=[]
    a=np.concatenate([np.load(f'{E_}/musculus_obliquus_externus_abdominis_{c}.npz')['v'] for c in('dx','sn')])
    for z in bord['z']:
        k=a[(np.abs(a[:,2]-z)<4)&(np.abs(a[:,0])<70)];B.append(np.percentile(k[:,1],3) if len(k) else np.nan)
    B=np.array(B);o=np.isfinite(B);bord['y']=nd.gaussian_filter1d(np.interp(bord['z'],bord['z'][o],B[o]),6)
    print('écart du bord médial à la ligne médiane',{k:bord[k][::12].round() for k in('dx','sn')})
    return bord
if __name__=='__main__':
    E_,S_,AU,AS=sys.argv[1:5];F=sorted(glob.glob(E_+'/*.npz'));os.makedirs(S_,exist_ok=True)
    with ProcessPoolExecutor(4) as X:L=list(X.map(lire,F))
    N=np.ceil((HI-LO)/S).astype(int);print('grille',N);lab=np.full(N,-1,'i2')
    for i,(n,q,*_) in enumerate(L):lab[tuple(q.T)]=i
    fixe=np.zeros(N,bool);DT='/mnt/project-files/squelette/donnees-de-travail/'
    for f in('/tmp/ep/lisse.npz',DT+'ligaments-772-texture.npz',DT+'capsules-16-texture.npz',DT+'petites-capsules-167-texture.npz',DT+'larynx-32-texture.npz'):
        z=np.load(f)
        for k in z.files:
            if k.endswith('/v'):
                if 'inguinale' in k:continue
                q=np.round((z[k]-LO)/S).astype(int);q=q[((q>=0)&(q<N)).all(1)];fixe[tuple(q.T)]=1
    a=np.load(AU)
    for k in a.files:
        if k.endswith('/v') and re.search('transversalis|lamina_posterior|diaphragma|intercostalis',k):q=np.round((a[k]-LO)/S).astype(int);q=q[((q>=0)&(q<N)).all(1)];fixe[tuple(q.T)]=1
    act=nd.binary_dilation(lab>=0,iterations=4)|fixe;idx=np.full(N,-1,'i4');lib=act&~fixe;ij=np.argwhere(lib);idx[lib]=np.arange(len(ij));print('inconnues',len(ij))
    w=np.where(lab>=0,1.,.04).astype('f4');P=np.zeros((*N,3,3),'f4');Tn=np.ones(N,'f4');gmod=np.ones(N,'f4')
    for n,q,p,T,v_,bd in L:
        if p is None:continue
        P[tuple(q.T)]=p;Tn[tuple(q.T)]=T
        if bd:
            print(n,'intersections',bd);z=q[:,2]*S+LO[2];b=np.sort(np.array(bd+[-500.]));d=np.min(np.abs(z[:,None]-b),1);gmod[tuple(q.T)]=1.7*np.clip(d/16,0,1)**.8-.45*np.exp(-(d/5.)**2);Tn[tuple(q.T)]=np.where(d<14,0,T)
    Vd={court(x[0]):x[4] for x in L if x[0].endswith('_dx')};R=table(Vd);nap=[re.search(NAP,x[0]) is not None for x in L]
    cible=np.array([R.get(court(x[0]),1.) for x in L]);G=np.array([(c-1 if m else np.sqrt(c)-1) for c,m in zip(cible,nap)])
    MA={os.path.basename(f)[:-4]:np.load(f) for f in F}
    # système : somme sur les faces de w (u_b-u_a - h Gf)^2
    faces=[];sh=np.array(N)
    from scipy.sparse import coo_matrix,diags
    from scipy.sparse.linalg import cg
    dg=np.zeros(len(ij));rows=[];cols=[];vals=[];FC=[]
    for ax in range(3):
        sa=[slice(None)]*3;sb=[slice(None)]*3;sa[ax]=slice(0,-1);sb[ax]=slice(1,None);sa,sb=tuple(sa),tuple(sb);wf=2*w[sa]*w[sb]/(w[sa]+w[sb]);m=act[sa]&act[sb]&(lib[sa]|lib[sb]);A=np.argwhere(m);Bq=A.copy();Bq[:,ax]+=1;ia,ib=idx[tuple(A.T)],idx[tuple(Bq.T)];wv=wf[m].astype(float)
        for x in(ia,ib):o=x>=0;dg+=np.bincount(x[o],wv[o],len(ij))
        o=(ia>=0)&(ib>=0);rows+=[ia[o],ib[o]];cols+=[ib[o],ia[o]];vals+=[-wv[o],-wv[o]];FC.append((A,Bq,ia,ib,wv,ax))
    A_=(coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(ij),)*2)+diags(dg+1e-4)).tocsr().astype('f8');M_=diags(1/(dg+1e-4));U=np.zeros((len(ij),3))
    def resoudre(G,x0,tol):
        gv=np.where(lab>=0,G[np.maximum(lab,0)],0)*np.clip(1.15*(1-Tn),0,1)*gmod;gv=nd.gaussian_filter(gv.astype('f4'),.8)
        b=np.zeros((len(ij),3))
        for A,Bq,ia,ib,wv,ax in FC:
            for c in range(3):
                h=S*wv*.5*(gv[tuple(A.T)]*P[(*A.T,ax,c)]+gv[tuple(Bq.T)]*P[(*Bq.T,ax,c)]);o=ib>=0;b[:,c]+=np.bincount(ib[o],h[o],len(ij));o=ia>=0;b[:,c]-=np.bincount(ia[o],h[o],len(ij))
        with ThreadPoolExecutor(3) as Y:return np.stack(list(Y.map(lambda c:cg(A_,b[:,c],x0=x0[:,c],M=M_,rtol=tol,maxiter=700)[0],range(3))),1)
    from concurrent.futures import ThreadPoolExecutor
    def champ_u(U):
        u=np.zeros((*N,3),'f4');u[lib]=U;ii=nd.distance_transform_edt(~act,return_distances=False,return_indices=True);return np.stack([nd.gaussian_filter(u[...,c][tuple(ii)],.7) for c in range(3)],-1)
    def app(u,v):c=((v-LO)/S).T;return v+np.stack([nd.map_coordinates(u[...,k],c,order=1,mode='nearest') for k in range(3)],1)
    for it in range(4):
        U=resoudre(G,U,3e-3 if it<3 else 1e-3);u=champ_u(U);r=np.array([vol(app(u,MA[x[0]]['v'].astype(float)),MA[x[0]]['t'])/x[4] for x in L])
        k=np.clip((cible-1)/np.maximum(r-1,.05),.6,1.7);print(it,'rapport de volume obtenu / visé, médiane des muscles agrandis',np.median((r/cible)[cible>1]).round(3),'extrêmes',(r/cible)[cible>1].min().round(2),(r/cible)[cible>1].max().round(2),'déplacement max',np.abs(u).max().round(1),flush=True)
        if it<3:G=np.where(cible>1,np.clip(G*k,0,1.6 if 1 else 9),G)
    BIL={}
    for x,ra,c in zip(L,r,cible):
        z=dict(MA[x[0]]);v=app(u,z['v'].astype(float));z['v']=v.astype('f4');np.savez(f'{S_}/{x[0]}.npz',**z);BIL[x[0]]=[round(x[4],1),round(float(c),2),round(float(ra),2)]
    json.dump(BIL,open('masse.json','w'),indent=0);OU={}
    for k in a.files:
        OU[k]=a[k]
        if k.endswith('/v') and not re.search('intercostalis',k):
            v=app(u,a[k].astype(float));OU[k]=v.astype('f4')
    np.savez(AS,**OU);OU={}
    b_=np.load('autres_page.npz')
    for k in b_.files:OU[k]=app(u,b_[k].astype(float)).astype('f4') if k.endswith('/v') and not re.search('intercostalis',k) else b_[k]
    np.savez('autres_page_m.npz',**OU);np.savez('champ_u.npz',u=u.astype('f2'),lo=LO,s=S)
