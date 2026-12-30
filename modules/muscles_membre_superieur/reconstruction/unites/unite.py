"""Muscle et tendons en une seule pièce : volume réuni, fibres calculées de l'origine à la terminaison, lissage le long des fibres,
teinte tendineuse par point et coordonnée de fibre. Les valeurs positives sont à l'intérieur."""
import numpy as np,json,numba as nb,edt
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
from skimage.measure import marching_cubes
B_=np.load('/tmp/ep/lisse.npz');BN=[k[:-2] for k in B_.files if k.endswith('/v')];BV={n:B_[n+'/v'].astype(float) for n in BN};BT={n:B_[n+'/t'].astype(np.int64) for n in BN}
R=json.load(open('/home/user/Mod-le-anatomie-3D/visionneuse/reliefs/reliefs.json'))
H=.8
@nb.njit(cache=True)
def _par(P,T,n0,n1,n2,G):
    for i in range(len(T)):
        a,b,c=P[T[i,0]],P[T[i,1]],P[T[i,2]]
        D=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
        if D==0:continue
        for x in range(max(0,int(np.ceil(min(a[0],b[0],c[0])))),min(n0-1,int(np.floor(max(a[0],b[0],c[0]))))+1):
            for y in range(max(0,int(np.ceil(min(a[1],b[1],c[1])))),min(n1-1,int(np.floor(max(a[1],b[1],c[1]))))+1):
                u=((x-a[0])*(c[1]-a[1])-(y-a[1])*(c[0]-a[0]))/D;v=((b[0]-a[0])*(y-a[1])-(b[1]-a[1])*(x-a[0]))/D
                if u<0 or v<0 or u+v>1:continue
                z=int(np.ceil(a[2]+u*(b[2]-a[2])+v*(c[2]-a[2])))
                if z<n2:G[x,y,max(z,0)]^=1
def remplir(v,t,lo,n,h=H):
    """intérieur d'une surface fermée, par parité le long de z"""
    G=np.zeros(n,np.uint8);_par((v-lo)/h+np.array([1.3e-4,2.1e-4,0]),t.astype(np.int64),*n,G);return (np.cumsum(G,2)&1).astype(bool)
def dist(m,h=H):
    """distance signée, positive dedans"""
    m=np.ascontiguousarray(m);return edt.edt(m,anisotropy=(h,)*3,black_border=False)-edt.edt(~m,anisotropy=(h,)*3,black_border=False)
def normales(v,t):
    n=np.zeros_like(v);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    for i in range(3):np.add.at(n,t[:,i],f)
    s=np.sign(np.einsum('ij,ij->',v[t[:,0]]-v.mean(0),f));return s*n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-9)
_n={}
def norm_(b):
    if b not in _n:_n[b]=normales(BV[b],BT[b])
    return _n[b]
def zone(b,*la,r=0,garde=None):
    """sommets de l'os b situés dans les reliefs nommés ; r : marge ; garde : filtre (v,n)"""
    q=np.concatenate([np.array(x['p'],float).reshape(-1,4) for x in R[b] if x['la'] in la]);v=BV[b];m=np.zeros(len(v),bool);T=cKDTree(v)
    for p in q:m[T.query_ball_point(p[:3],p[3]+r)]=1
    if garde is not None:m&=garde(v,norm_(b))
    assert m.any(),(b,la);return v[m]
def contact(b,ventre,d=3.,garde=None):
    v=BV[b];m=cKDTree(ventre).query(v,distance_upper_bound=d)[0]<d
    if garde is not None:m&=garde(v,norm_(b))
    return v[m]
def clair(p,pas):
    """sous-échantillonne un nuage au pas donné"""
    return p[np.unique(np.floor(p/pas).astype(int),axis=0,return_index=True)[1]]
def poser(G,p,lo,h=H):
    k=np.round((p-lo)/h).astype(int);k=k[((k>=0)&(k<G.shape)).all(1)];G[tuple(k.T)]=1
def ech(F,p,lo,h=H,o=1,cval=0.):
    return nd.map_coordinates(F,((p-lo)/h).T,order=o,mode='nearest')
def boule(m,r,h=H):
    if not m.any():return np.zeros(m.shape,bool)
    return edt.edt(np.ascontiguousarray(~m),anisotropy=(h,)*3)<=r
def fermer_(m,r):
    k=int(r/H)+3;return fermer(np.pad(m,k),r)[k:-k,k:-k,k:-k]
def fermer(m,r,h=H):
    d=boule(m,r,h);return edt.edt(np.ascontiguousarray(d),anisotropy=(h,)*3)>r
def principal(m,frac=.03):
    L,k=nd.label(m,np.ones((3,3,3)));n=np.bincount(L.ravel());n[0]=0;return np.isin(L,np.where(n>=frac*n.max())[0])
def os_grille(lo,n,marge=0):
    hi=lo+np.array(n)*H;m=np.zeros(n,bool);noms=[]
    for b in BN:
        v=BV[b]
        if (v.max(0)<lo).any() or (v.min(0)>hi).any():continue
        m|=remplir(v,BT[b],lo,n);noms.append(b)
    return dist(m) if m.any() else np.full(n,-99.,'f4')
def laplace(om,z0,z1,h,c=None):
    """u=0 à l'origine, 1 à la terminaison, harmonique dans om"""
    idx=-np.ones(om.shape,int);k=om&~z0&~z1;idx[k]=np.arange(k.sum());N=k.sum();I=[];J=[];D=np.zeros(N);rhs=np.zeros(N)
    P=np.argwhere(k);im=idx[k];G=[];c=np.ones(om.shape) if c is None else c
    for d in((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
        q=P+d;ok=((q>=0)&(q<om.shape)).all(1);q,i=q[ok],im[ok];o=om[tuple(q.T)];q,i=q[o],i[o];a=c[tuple(P[i].T)];b=c[tuple(q.T)];g=2*a*b/(a+b);D+=np.bincount(i,g,N);j=idx[tuple(q.T)];s=j>=0;I.append(i[s]);J.append(j[s]);G.append(g[s]);rhs+=np.bincount(i[~s],g[~s]*z1[tuple(q[~s].T)],N)
    I=np.concatenate(I);J=np.concatenate(J);G=np.concatenate(G);D=np.maximum(D,1)*1.00001;A=coo_matrix((np.r_[-G,D],(np.r_[I,np.arange(N)],np.r_[J,np.arange(N)])),shape=(N,N)).tocsr()
    from scipy.sparse import diags
    x,_=cg(A,rhs+.000005*D,M=diags(1/D),rtol=1e-6,maxiter=4000);u=np.full(om.shape,.5);u[k]=x;u[z0]=0;u[z1]=1;return u
def norme_g(F,m,s):
    """moyenne gaussienne de F restreinte au masque m, prolongée au dehors"""
    w=nd.gaussian_filter(m.astype('f4'),s)+1e-6;return nd.gaussian_filter(np.where(m,F,0).astype('f4'),s)/w
class Muscle:
    """ventre : (v,t) ; attaches : liste de dict(bout='o'|'i', os=[...], pied=points, tendon=(v,t)|None, teinte=longueur blanche en mm)"""
    def relier(s,om,attaches,TT,blanc):
        """rattache au corps du muscle les morceaux de tendon et les insertions qui en sont séparés, par le plus court chemin dans le tendon"""
        from skimage.graph import MCP_Geometric
        q=np.ones((3,3,3));L,k=nd.label(om,q);n=np.bincount(L.ravel());n[0]=0;m=int(n.argmax());cibles=[];coarse=lambda x:tuple(np.minimum(np.asarray(x)//2,np.array(c.shape)-1).T)
        aT=[a for a in attaches if a.get('_t') is not None];s.lien=np.zeros(om.shape,bool)
        for j in np.where(n>400)[0]:                                    # faisceaux de chair séparés au relevé : gardés, reliés au corps
            if j!=m and ((L==j)&s.V).sum()>300:x=np.argwhere(L==j);cibles.append((x[::max(1,len(x)//4000)],0))
        for a in aT:
            l,c_=np.unique(L[a['_t']],return_counts=True)
            for j,z in zip(l,c_):
                if j not in(0,m) and z>25:x=np.argwhere((L==j)&a['_t']);cibles.append((x[::max(1,len(x)//4000)],1))
            p=a['_p'];i=np.clip(np.round((p-s.lo)/H).astype(int),0,np.array(s.n)-1)
            if len(p) and not boule(om&(nd.binary_dilation(L>0)),1.)[tuple(i.T)].any() or a.get('part') and len(p) and not boule(a['_t'],1.6)[tuple(i.T)].any():cibles.append((i,0))
        if not cibles:return om
        Tf=np.zeros_like(om)
        for a in aT:Tf|=a['_f']
        pad=[(0,x%2) for x in om.shape];red=lambda x:np.pad(x,pad).reshape((om.shape[0]+1)//2,2,(om.shape[1]+1)//2,2,(om.shape[2]+1)//2,2).any((1,3,5))
        c=np.where(red(Tf),1.,np.where(red(om),1.,12.));c[red(s.os>.8)&~red(Tf)]=200.
        # chaque cible est reliée au corps, puis en fait partie
        for x,ty in sorted(cibles,key=lambda y:-len(y[0])):
            dep=np.unique(np.argwhere(red(L==m)),axis=0) if 'cor' not in locals() else cor;cor=dep;M=MCP_Geometric(c);d,_t=M.find_costs([tuple(y) for y in dep],[tuple(y) for y in np.unique(np.stack(coarse(x),1),axis=0)],find_all_ends=False);e=np.unique(np.stack(coarse(x),1),axis=0);e=e[np.argmin(d[tuple(e.T)])];w=np.array(M.traceback(tuple(e)),float)*2+.5;w=nd.gaussian_filter1d(w,1.5,axis=0,mode='nearest');u=np.linspace(0,len(w)-1,len(w)*4);w=np.stack([np.interp(u,np.arange(len(w)),w[:,g]) for g in range(3)],1);Y=np.zeros_like(om);poser(Y,w*H+s.lo,s.lo);Y=boule(Y,1.7 if ty else 2.6)&(s.os<.8);s.lien|=Y;blanc|=Y&~s.V&~om;om=om|Y;TT|=Y&~s.V;cor=np.unique(np.concatenate([cor,np.stack(coarse(x),1),(w/2).astype(int)]),axis=0)
        print('  relié',s.nom,len(cibles));return om
    def __init__(s,nom,ventres,attaches,L=8.,l=1.,portee=30.,pont=1.8,ferme=2.,bord=.35,evite=None,bandes=None,frac=.03,fventre=None,commun=30.,garde=5.):
        s.frac=frac;s.commun=commun;s.bandes=bandes
        P=[v for v,_ in ventres]+[a['tendon'][0] for a in attaches if a.get('tendon')]+[a['pied'] for a in attaches];P=np.concatenate(P);s.lo=P.min(0)-7;s.n=tuple(np.ceil((P.max(0)+7-s.lo)/H).astype(int));s.nom=nom;lo,n=s.lo,s.n
        s.os=os_grille(lo,n)                                   # >0 dans l'os
        V=np.zeros(n,bool)
        for v,t in ventres:V|=remplir(v.astype(float),t,lo,n)
        if fventre:V=fermer_(V,fventre)&(s.os<.8)
        s.V=V;coeur=edt.edt(np.ascontiguousarray(V),anisotropy=(H,)*3);om=V.copy();blanc=np.zeros(n,bool);za=[np.zeros(n,bool),np.zeros(n,bool)];rouge=np.zeros(n,bool);s.pied=np.zeros(n,bool);cou=np.zeros(n,bool)
        TT=np.zeros(n,bool)
        for a in attaches:
            f=a['pied'];b=a['bout']=='i';p=clair(f,1.2)
            if a.get('libre'):
                Y=np.zeros(n,bool);poser(Y,p,lo);za[b]|=boule(Y,3.)&V|Y;continue
            if a.get('tendon'):
                T=remplir(a['tendon'][0].astype(float),a['tendon'][1],lo,n)
                if a.get('nappe'):
                    v,t=a['tendon'];q=v[t].astype(float);k=np.random.default_rng(0).dirichlet((1,1,1),(len(t),12));Y=np.zeros(n,bool);poser(Y,np.einsum('ijk,ilj->ilk',q,k).reshape(-1,3),lo);T|=boule(Y,.85)
                a['_f']=T.copy();a['_p']=p
                if a.get('part'):                              # tendon commun à plusieurs muscles : chacun garde les points dont il est le plus proche
                    D=[nd.gaussian_filter(edt.edt(np.ascontiguousarray(~remplir(v.astype(float),t,lo,n)),anisotropy=(H,)*3).astype('f4'),2.5) for v,t in a['part'][1]];i=a['part'][0];T&=D[i]<=np.min([x for j,x in enumerate(D) if j!=i],0)+.4;k=np.round((p-lo)/H).astype(int);k=np.clip(k,0,np.array(n)-1);g=boule(T,2.4)[tuple(k.T)];p=p[g] if g.any() else p;a['pied']=p
                TT|=T;om|=T;blanc|=T&~V;a['_t']=T
            if a.get('pont',a.get('tendon') is None):
                # faisceaux du pied d'insertion vers l'intérieur du ventre
                prof=min(a.get('prof',2.5),coeur.max()*.7);c=np.argwhere(coeur>prof)*H+lo;d,i=cKDTree(c).query(p);k=d<a.get('portee',portee);q,e=p[k],c[i[k]]
                if a.get('sens') is not None:                 # vise plus loin dans le ventre, dans la direction donnée
                    e=c[cKDTree(c).query(q+np.array(a['sens'],float))[1]]
                w=np.linspace(0,1,40)[None,:,None];S=(q[:,None]*(1-w)+e[:,None]*w).reshape(-1,3);G=np.zeros(n,bool);poser(G,S,lo);G=boule(G,a.get('ep',pont));om|=G;(blanc if a.get('blanc') else rouge).__ior__(G&~V)
                pied=q
            else:pied=p
            Z=np.zeros(n,bool);poser(Z,pied,lo);an=a.get('ancre');an=pied if an is None else an;Y=np.zeros(n,bool);poser(Y,an,lo);za[b]|=boule(Y,a.get('ra',2.4));s.pied|=boule(Z,a.get('large',3.5))
        s.blanc=blanc;om=fermer_(om,ferme)&(s.os<.8);om=s.relier(om,attaches,TT,blanc);om=principal(om,s.frac);s.om=om;ft=np.clip(dist(TT),-6,6).astype('f4') if TT.any() else None
        # fibres, sur une grille deux fois plus lâche
        k=2;m=[x//k*k for x in n];g=lambda M:M[:m[0],:m[1],:m[2]].reshape(m[0]//k,k,m[1]//k,k,m[2]//k,k).any((1,3,5))
        O=g(om);z0,z1=g(za[0]&om),g(za[1]&om);z1&=~z0;O=principal(O);u=laplace(O,z0&O,z1&O,H*k,1.+24.*g(TT&~nd.binary_erosion(V,iterations=2)));s.lo2=lo+H*(k-1)/2;s.h2=H*k;s.u=norme_g(u,O,1.);in_=nd.binary_dilation(O,iterations=2)
        gr=np.stack(np.gradient(s.u),-1);gr/=np.linalg.norm(gr,axis=-1,keepdims=True)+1e-9;w=O.astype('f4');D=np.stack([norme_g(gr[...,i],O,1.6) for i in range(3)],-1);D/=np.linalg.norm(D,axis=-1,keepdims=True)+1e-9;s.D=D.astype('f4')
        s.O=O
        # lissage le long des fibres
        f=np.clip(dist(om),-6,6).astype('f4');f=nd.gaussian_filter(f,l/H);bande=np.argwhere(np.abs(f)<3.2);p=bande*H+lo;d=np.stack([ech(s.D[...,i],p,s.lo2,s.h2) for i in range(3)],1);d/=np.linalg.norm(d,axis=1,keepdims=True)+1e-9
        ok=np.clip(1-(s.os-.2)/1.5,0,1).astype('f4');T=(blanc&~V).astype('f4');pf=ech(edt.edt(np.ascontiguousarray(~s.pied),anisotropy=(H,)*3),p,lo) if s.pied.any() else np.full(len(p),99.);w=np.clip((pf-1)/10,0,1);pas=min(3.,L/2);s.glisse=lambda g,N,lim=1.,w=w:s._glisse(g,bande,p,d,ok,w,pas,N,lim)
        f=s.glisse(f,int(round(2*L*L/pas**2/1)))
        if ft is not None:                                         # tendons fins : le lissage ne doit pas les effacer
            ft=s.glisse(nd.gaussian_filter(ft,.7),12);k=1.5;e=np.clip(k-np.abs(f-ft),0,None)/k;f=np.maximum(f,ft)+e*e*k*.25
        # chair en lame ou en pointe mince (moins de 2 mm de demi-épaisseur) : le lissage ne doit pas l'effacer non plus
        ep=nd.maximum_filter(coeur,7)*V;ep=nd.maximum_filter(ep,5);fv=s.glisse(nd.gaussian_filter(np.clip(dist(V),-6,6).astype('f4'),.7),8)+.35-garde*np.clip((ep-1.7)/1.3,0,1);k=1.5;e=np.clip(k-np.abs(f-fv),0,None)/k;f=np.maximum(f,fv)+e*e*k*.25*(ep<3)*(ep>0)
        g1=nd.gaussian_filter(T,1.2);W=g1/(g1+nd.gaussian_filter(V.astype('f4'),1.2)+1e-3);W=s.glisse(W.astype('f4'),6,99.,1.);W[W>1]=1
        s.W=W;v0=om.sum();iso=np.partition(f.ravel(),-v0)[-v0];s.iso=float(np.clip(iso,-.6,.6));f-=s.iso
        lib=nd.gaussian_filter(np.where(s.pied,.5,-bord).astype('f4'),1.5);f=np.minimum(f,-s.os+lib)
        # âme des tendons fins : un cordon de 1 mm de rayon le long de leur axe, que ni le lissage ni les voisins ne peuvent couper
        from skimage.morphology import skeletonize
        cd=np.zeros(n,bool)
        for a in attaches:
            if a.get('_t') is not None and not a.get('nappe'):cd|=a['_t']
        cd=(cd|s.lien)&om;s.ame=np.zeros((0,3),'f4')
        if cd.any():
            b=[slice(max(0,x.min()-1),x.max()+2) for x in np.where(cd)];sk=np.zeros(n,bool);sk[tuple(b)]=skeletonize(cd[tuple(b)])>0;sk&=s.os<1.
            if sk.any():s.ame=(np.argwhere(sk)*H+lo).astype('f4');f=np.maximum(f,1.05-edt.edt(np.ascontiguousarray(~sk),anisotropy=(H,)*3).clip(0,7))
        # faisceau de chair détaché par le lissage : cordon de 1 mm le long de son axe
        L_,_=nd.label(f>0);c_=np.bincount(L_.ravel());c_[0]=0
        if (c_>.008*c_.max()).sum()>1:
            sk=skeletonize(om&nd.binary_dilation((ep<2)&(ep>0),iterations=2)|s.lien)>0;sk&=s.os<1.;f=np.maximum(f,1.05-edt.edt(np.ascontiguousarray(~sk),anisotropy=(H,)*3).clip(0,7));s.ame=np.concatenate([s.ame,(np.argwhere(sk)*H+lo).astype('f4')])
        s.f=f.astype('f4');s.attaches=attaches
    def _glisse(s,f,bande,p,d,ok,w,pas,N,lim):
        """moyenne répétée avec les deux voisins sur la fibre ; w : 0 près des insertions ; lim : baisse maximale admise par pas, pour ne pas raccourcir la pièce"""
        ix=tuple(bande.T);C=[((q-s.lo)/H).T for q in(p+d*pas,p-d*pas)];A=[w*.25*nd.map_coordinates(ok,c,order=1,mode='nearest') for c in C]
        for k in range(N):
            f0=f[ix];g=0
            for c,a in zip(C,A):g=g+a*(np.maximum(nd.map_coordinates(f,c,order=1,mode='nearest'),f0-lim)-f0)
            f[ix]=f0+g
        return f
    def maillage(s,f=None):
        f=s.f if f is None else f;f=nd.gaussian_filter(f,.6);f[[0,-1]]=-3;f[:,[0,-1]]=-3;f[:,:,[0,-1]]=-3;L,k=nd.label(f>0);c=np.bincount(L.ravel());c[0]=0;f=np.where((L>0)&(c<.008*c.max())[L],-.3,f);v,t,_,_=marching_cubes(f,0);v=v*H+s.lo;q=v[t]
        if np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))<0:t=t[:,::-1]
        return v,t.astype('i4')
    def chefs(s,ventres,noms,jeu=.5):
        """partage la pièce entre ses chefs ; le jeu disparaît dans le tendon commun"""
        F=[nd.gaussian_filter(np.clip(dist(remplir(v.astype(float),t,s.lo,s.n)),-40,40).astype('f4'),2.5) for v,t in ventres];g=jeu-(jeu+1.2)*np.clip(1.6*s.W,0,1);R=[]
        # près de l'os, chaque chef garde tout le tendon commun (couches décalées de 0,12 mm) : chacun va d'un seul tenant jusqu'à l'os
        pi=np.concatenate([x['pied'] for x in s.attaches if x['bout']=='i']);Z=np.zeros(s.n,bool);poser(Z,pi,s.lo);di=edt.edt(np.ascontiguousarray(~Z),anisotropy=(H,)*3)
        g=g-90*np.clip((s.commun-di)/15,0,1)*np.clip(2.5*s.W-.9,0,1)
        for i,n in enumerate(noms):
            D=s.glisse(((F[i]-np.max([F[j] for j in range(len(F)) if j!=i],0))/2).astype('f4'),50,99.,1.);R.append((n,np.minimum(s.f-.12*i,D-g/2).astype('f4')))
        return R
    def suivre(s,v,sg,arret,maxi,pas=1.5):
        """longueur parcourue le long de la fibre, dans le sens sg, jusqu'à ce que arret(p) soit vrai"""
        p=v.copy();L=np.full(len(v),np.inf);act=np.ones(len(v),bool)
        for k in range(int(maxi/pas)+1):
            i=np.where(act)[0]
            if not len(i):break
            q=arret(p[i]);L[i[q]]=k*pas;act[i[q]]=0;i=i[~q];d=np.stack([ech(s.D[...,j],p[i],s.lo2,s.h2) for j in range(3)],1);p[i]+=d*sg*pas
        return L
    def attributs(s,v,n):
        """teinte (0 chair, 1 tendon) et coordonnée de fibre : point où la fibre passe à mi-chemin"""
        T=np.clip(ech(s.W,v,s.lo),0,1);p=v.copy();u0=ech(s.u,p,s.lo2,s.h2);sg=np.where(u0<.5,1.,-1.);act=np.ones(len(v),bool)
        for _ in range(400):
            i=np.where(act)[0]
            if not len(i):break
            d=np.stack([ech(s.D[...,j],p[i],s.lo2,s.h2) for j in range(3)],1);p[i]+=d*(sg[i]*1.)[:,None];u=ech(s.u,p[i],s.lo2,s.h2);act[i]=(u-.5)*sg[i]<0
        if s.bandes is not None:T=np.maximum(T,np.clip(2.2-cKDTree(s.bandes*[1,.12,1]).query(v*[1,.12,1])[0]/1.2,0,1))
        for a in s.attaches:
            K=cKDTree(a['pied']);r=a.get('teinte',2.2);d=K.query(v,distance_upper_bound=20)[0];T=np.maximum(T,.75*np.clip(1.25-d/r,0,1))
            if a.get('apo'):                                          # lame tendineuse étalée sur le ventre
                L=a['apo'];blanc=lambda q:(ech(s.W,q,s.lo)>.6)|(K.query(q)[0]<3)
                l=s.suivre(v,1. if a['bout']=='i' else -1.,blanc,L*1.3);w=.5+.5*(n@(np.array(a['cote'],float)/np.linalg.norm(a['cote']))) if a.get('cote') is not None else 1.
                b=np.sin(p@np.array([.31,.23,.11]))*.5+np.sin(p@np.array([-.17,.41,.29]))*.5;T=np.maximum(T,np.clip((L*(w**1.5)*(1+.18*b)-l)/(.35*L)+.0,0,1)*np.isfinite(l))
        return T,p
def alleger(v,t,ecart=1.7):
    """garde environ un triangle pour ecart² mm²"""
    import fast_simplification as fs
    q=v[t];A=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2;n=int(min(len(t),max(4000,A/ecart**2)))
    if n<len(t)*.95:v,t=fs.simplify(np.ascontiguousarray(v,'f4'),np.ascontiguousarray(t,'i4'),target_count=n,agg=2)
    return np.asarray(v,float),np.asarray(t,'i4')
def separer(L,jeu=.5):
    """écarte les pièces voisines : chacune recule de la moitié du recouvrement, plus la moitié du jeu"""
    F={m.nom:m.f.copy() for m in L}
    for i,a in enumerate(L):
        for b in L[i+1:]:
            o=np.round((b.lo-a.lo)/H).astype(int);lo=np.maximum(0,o);hi=np.minimum(a.n,o+np.array(b.n))
            if (hi<=lo).any():continue
            A=tuple(slice(x,y) for x,y in zip(lo,hi));B=tuple(slice(x-k,y-k) for x,y,k in zip(lo,hi,o));fa,fb=a.f[A],b.f[B];c=(fa>-1.5)&(fb>-1.5)
            if not c.any():continue
            d=(fa-fb)/2-jeu/2;F[a.nom][A]=np.where(c,np.minimum(F[a.nom][A],d),F[a.nom][A]);F[b.nom][B]=np.where(c,np.minimum(F[b.nom][B],-(fa-fb)/2-jeu/2),F[b.nom][B])
    return F
