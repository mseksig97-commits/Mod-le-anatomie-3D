"""Capsules des petites articulations ; usage : MAILLAGES=os.npz petites.py sortie.pkl [filtre]
Règle commune : les facettes en regard des deux os donnent un contour ; chaque insertion est ce contour élargi puis reporté sur l'os."""
import sys,pickle;sys.path.insert(0,'/tmp/cp')
from capsules import *
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
_d=np.load('/tmp/m6/maillages.npz');D={k:_d[k] for k in _d.files}
_s={}
def su(n):
    """sommets densifiés et normales sortantes"""
    if n not in _s:
        v,t=os_(n);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);
        if np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]]))<0:f=-f
        _s[n]=(v[t].mean(1),f/(np.linalg.norm(f,axis=1,keepdims=True)+1e-9))
    return _s[n]
def union(L):
    a=[su(n) for n in L];return np.concatenate([x[0] for x in a]),np.concatenate([x[1] for x in a])
def dens(p,N,lo,hi):k=((p>lo)&(p<hi)).all(1);return p[k],N[k]
def facette(a,b,dm,choix=None,cosi=-.5,plat=0):
    """points de a en regard de b"""
    (p,n),(q,m)=union(a),union(b);lo=np.maximum(p.min(0),q.min(0))-dm-1;hi=np.minimum(p.max(0),q.max(0))+dm+1;p,n=dens(p,n,lo,hi);q,m=dens(q,m,lo,hi)
    if len(p)<3 or len(q)<3:return None
    d,j=cKDTree(q).query(p);w=q[j]-p;k=(d<dm)&((n*m[j]).sum(1)<cosi)&(((w*n).sum(1)/d.clip(1e-6)>.4)|(d<.7));p,n=p[k],n[k]
    if choix is not None:k=choix(p,n);p,n=p[k],n[k]
    if len(p)<8:return None
    T=cKDTree(p);r=1.5;G=T.sparse_distance_matrix(T,r);l=connected_components(G,False)[1];s=np.bincount(l);k=l==s.argmax();p,n=p[k],n[k]
    if plat:
        M=u1(np.median(n,0))
        for _ in range(4):
            z=(n@M)>plat;M=u1(n[z].mean(0))
        p,n=p[z],n[z];l=connected_components(cKDTree(p).sparse_distance_matrix(cKDTree(p),r),False)[1];k=l==np.bincount(l).argmax();p,n=p[k],n[k]
    return (p,n) if len(p)>7 else None
def anneau(p,n,ax,O,el,rec,L,mx=4):
    """contour polaire de la facette dans le plan normal à ax, élargi de el, reculé de rec le long de -ax, collé sur les os L"""
    a,b,d=base(ax);w=p-O;x,y=w@b,w@d;r=np.hypot(x,y);t=np.arctan2(y,x)%(2*np.pi);R=np.full(NC,np.nan);H=np.full(NC,np.nan)
    for i in range(NC):
        k=np.where((abs((t-PH[i]+np.pi)%(2*np.pi)-np.pi)<.16)|(r<.4))[0]
        if len(k)>1:j=k[np.argsort(r[k])[-3:]];R[i]=np.percentile(r[k],97);H[i]=np.median(w[j]@a)
    k=~np.isnan(R);R=np.interp(np.arange(3*NC),np.where(np.r_[k,k,k])[0],np.r_[R[k],R[k],R[k]])[NC:2*NC];H=np.interp(np.arange(3*NC),np.where(np.r_[k,k,k])[0],np.r_[H[k],H[k],H[k]])[NC:2*NC]
    R=np.minimum(R,1.45*np.median(R));R=nd.gaussian_filter1d(nd.median_filter(R,9,mode='wrap'),5,mode='wrap');H=nd.gaussian_filter1d(nd.median_filter(H,9,mode='wrap'),5,mode='wrap')
    e=el if np.isscalar(el) else np.asarray(el)
    P=O+a*(H-rec)[:,None]+(R+e)[:,None]*(np.cos(PH)[:,None]*b+np.sin(PH)[:,None]*d)
    P=colle(L,P,mx);return nd.gaussian_filter1d(nd.median_filter(P,(9,1),mode='wrap'),4,axis=0,mode='wrap')
def raccourcit(P,a,b,e,f=1.7,plus=2.5):
    """Là où la nappe contourne un rebord osseux, l'insertion était en dedans du rebord : chaque méridien trop long est réduit
    à sa partie la plus courte qui touche encore les deux os, puis ses bouts sont recollés sur l'os."""
    m,n=P.shape[:2];d=lambda o:np.min([np.linalg.norm(snap(x,P.reshape(-1,3))[0]-P.reshape(-1,3),axis=1) for x in o],0).reshape(m,n)
    da,db=d(a),d(b);S=np.concatenate([np.zeros((1,n)),np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=2),0)]);L=S[-1];lim=f*np.linalg.norm(P[-1]-P[0],axis=1)+plus;mal=L>lim
    if not mal.any():return P
    mal=nd.maximum_filter1d(mal,9,mode='wrap');u,v=np.zeros(n),L.copy();seuil=e/2+.6
    for j in np.where(mal)[0]:
        A=S[da[:,j]<seuil,j];B=S[db[:,j]<seuil,j];g=B[None]-A[:,None];g=np.where(g<2.5,99,g)
        if g.size and g.min()<L[j]:i,k=np.unravel_index(g.argmin(),g.shape);u[j],v[j]=A[i],B[k]
    lis=lambda x:nd.gaussian_filter1d(nd.median_filter(x,7,mode='wrap'),3,mode='wrap')
    u,v=lis(u/L)*L,lis(v/L)*L;v=np.maximum(v,np.minimum(u+2.5,L));u=np.minimum(u,np.maximum(v-2.5,0));Q=np.empty_like(P)
    for j in range(n):
        x=np.linspace(u[j],v[j],m)
        for c in range(3):Q[:,j,c]=np.interp(x,S[:,j],P[:,j,c])
    for o,i,s in((a,0,1),(b,-1,-1)):
        c=colle(o,Q[i],2.5);c=nd.gaussian_filter1d(c,1.5,axis=0,mode='wrap');D=(c-Q[i])*((u>.05*L)|(v<.95*L))[:,None];w=np.clip(1-np.arange(m)/6,0,1)[::s,None,None];Q=Q+w*nd.gaussian_filter1d(D,2,axis=0,mode='wrap')[None]
    R=nd.gaussian_filter(Q,(1,1.5,0),mode=('nearest','wrap','nearest'));k=nd.gaussian_filter1d(mal.astype(float),3,mode='wrap')[None,:,None];return Q+(R-Q)*k
def joint(nom,a,b,dm,e,el=1.5,ra=2.,rb=2.,choix=None,extra=(),cosi=-.5,plat=0):
    a=[a] if isinstance(a,str) else a;b=[b] if isinstance(b,str) else b;fa,fb=facette(a,b,dm,choix,cosi,plat),facette(b,a,dm,choix,cosi,plat)
    if fa is None or fb is None:print('SANS FACETTE',nom);return []
    ax=u1(fa[1].mean(0)-fb[1].mean(0));O=(fa[0].mean(0)+fb[0].mean(0))/2;A=anneau(*fa,ax,O,el,ra,a,max(4,ra+3));B=anneau(*fb,ax,O,el,-rb,b,max(4,rb+2))
    # au moins 1,5 mm entre les deux insertions, le long de l'axe
    h=((B-A)*ax).sum(1);L=np.linalg.norm(B-A,axis=1);P,C=nappe(A,B,[*a,*b,*extra],e,marge=.15,it=40);P=raccourcit(P,a,b,e) if any(x in nom for x in('zygapo','cost','atlanto')) else P;r=fin(nom,P,C,e,[*a,*b])
    r[1].update(axe=ax,centre=O,aire=float(np.pi*np.mean(np.linalg.norm(A-O-((A-O)@ax)[:,None]*ax,axis=1)**2)),inv=float((h<0).mean()),nf=(len(fa[0]),len(fb[0])));return [r]
def atm(c):
    M='mandibula';T_='os_temporale_'+c
    a,b={'dx':([(M,'N',-60,-35,-182),(M,'N',-55,-32,-184),(M,'N',-49.5,-25,-185),(M,'N',-54,-20,-187),(M,'N',-60,-22,-187),(M,'N',-64,-28,-184)],[(-64,-36),(-58,-35),(-50,-32),(-46,-27),(-49,-22),(-57,-21),(-63,-22),(-66.5,-28)]),
     'sn':([(M,'N',45,-29,-184),(M,'N',38,-29,-184),(M,'N',33,-21,-184),(M,'N',37,-15,-188),(M,'N',44,-15,-188),(M,'N',50,-22,-184)],[(50,-33),(44,-32),(36,-29),(31,-25),(33,-20.5),(40,-17.5),(47,-17.5),(51,-24)])}[c]
    a=np.array([releve(p)[1] for p in a]);b=np.array([releve((T_,'I',*p))[1] for p in b]);ax=np.array([0,0,1.]);A=per(azimut(a,a.mean(0),ax),a,3);B=per(azimut(b,b.mean(0),ax),b,3);A=colle([M],A,3);B=colle([T_],B,3)
    P,C=nappe(A,B,[M,T_],1.,marge=.2,bombe=5 if c=='dx' else 9);return [fin('capsula_temporomandibularis_'+c,P,C,1.,[M,T_])]
v_=lambda r,i:f'vertebra_{r}_{i}'
RA=[v_('cervicalis',i) for i in range(1,8)]+[v_('thoracica',f'{i:02d}') for i in range(1,13)]+[v_('lumbalis',i) for i in range(1,7)]+['os_sacrum']
def court(n):return n.replace('vertebra_cervicalis_','c').replace('vertebra_thoracica_','t').replace('vertebra_lumbalis_','l').replace('os_sacrum','s1')
def taches():
    T=[]
    for c in('dx','sn'):
        s=-1 if c=='dx' else 1
        T.append((f'capsula_atlantooccipitalis_{c}',[OCC],'vertebra_cervicalis_1',5,1.,dict(el=1.5,ra=1.5,rb=1.5,choix=('x',s,5))))
        T.append((f'capsula_atlantoaxialis_lateralis_{c}',RA[0],RA[1],5,1.,dict(el=1.5,ra=1.5,rb=1.5,choix=('x',s,6))))
        for a,b in zip(RA[1:-1],RA[2:]):T.append((f'capsula_zygapophysialis_{court(a)}_{court(b)}_{c}',a,b,4,1.,dict(el=1.,ra=1.5,rb=1.5,choix=('z',s,a,b),plat=.75)))
        k=lambda *n:[x+'_'+c for x in n]
        T.append((f'capsula_temporomandibularis_{c}','atm',c,0,0,{}))
        T.append((f'capsula_sternoclavicularis_{c}',k('clavicula'),'manubrium_sterni',9,1.5,dict(el=1.5,ra=3,rb=2,cosi=-.2)))
        T.append((f'capsula_acromioclavicularis_{c}',k('scapula'),k('clavicula'),6,1.5,dict(el=1.,ra=2.8,rb=3.5)))
        T.append((f'capsula_radiocarpea_{c}',k('radius'),k('os_scaphoideum','os_lunatum'),6,1.,dict(el=1.5,ra=1.5,rb=3)))
        T.append((f'capsula_carpometacarpea_pollicis_{c}',k('os_trapezium'),k('os_metacarpi_1'),5,1.2,dict(el=1.5,ra=2,rb=2)))
        T.append((f'capsula_ossis_pisiformis_{c}',k('os_triquetrum'),k('os_pisiforme'),4,.8,dict(el=.8,ra=1,rb=1)))
        T.append((f'capsula_tibiofibularis_{c}',k('tibia'),k('fibula'),5,1.2,dict(el=1.,ra=1.5,rb=1.5,choix=('haut',))))
        T.append((f'capsula_subtalaris_{c}',k('talus'),k('calcaneus'),5,1.,dict(el=1.,ra=1.5,rb=1.5,choix=('post',))))
        for m,mt in(('manus','metacarpi'),('pedis','metatarsi')):
            for i in range(1,6):
                p=lambda x:f'phalanx_{x}_{m}_{i}_{c}';g=dict(el=1.,ra=5 if m=='manus' else 5,rb=2.)
                T.append((f'capsula_metacarpophalangea_{i}_{c}' if m=='manus' else f'capsula_metatarsophalangea_{i}_{c}',f'os_{mt}_{i}_{c}',p('proximalis'),5,1.,g));h=dict(el=.8,ra=3.,rb=1.8)
                if i==1:T.append((f'capsula_interphalangea_{m}_1_{c}',p('proximalis'),p('distalis'),4,.8,h))
                elif p('media_distalis') in NOMS:T.append((f'capsula_interphalangea_{m}_{i}_{c}',p('proximalis'),p('media_distalis'),4,.8,h))
                else:T+=[(f'capsula_interphalangea_proximalis_{m}_{i}_{c}',p('proximalis'),p('media'),4,.8,h),(f'capsula_interphalangea_distalis_{m}_{i}_{c}',p('media'),p('distalis'),4,.8,dict(el=.7,ra=2.,rb=1.5))]
        for i in range(1,13):
            r=f'costa_{i:02d}_{c}'
            if r not in NOMS:r=f'costa_{i}_{c}'
            if r not in NOMS:print('cote absente',i);continue
            vt=v_('thoracica',f'{i:02d}');W=[vt] if i in(1,10,11,12) else [v_('thoracica',f'{i-1:02d}'),vt]
            T.append((f'capsula_capitis_costae_{i:02d}_{c}',W,r,4,1.,dict(el=1.,ra=1.5,rb=2,choix=('tete',s,vt))))
            if i<11:T.append((f'capsula_costotransversaria_{i:02d}_{c}',vt,r,6 if i<3 else 5,.8,dict(el=1.,ra=1.5,rb=1.5,choix=('transv',s,vt),plat=.7)))
    return T
OCC=next((n for n in NOMS if 'occipit' in n),None)
def arr(n):
    """bord postérieur du corps vertébral, pris sur le disque sous-jacent ou sus-jacent"""
    K=[k[:-2] for k in D if k.startswith('discus') and k.endswith('/v') and court(n) in k[:-2].split('_')];q=np.concatenate([D[k+'/v'] for k in K]);m=abs(q[:,0]-np.median(q[:,0]))<4;return np.percentile(q[m,1],99),np.median(q[:,0])
def choix_(c):
    if c is None:return None
    k=c[0]
    if k=='x':
        x=arr('vertebra_cervicalis_3')[1];return lambda p,n:((p[:,0]-x)*c[1]>c[2])&(abs(n[:,2])>.45)
    if k=='z':
        y,x=arr(c[2]);y2,x2=arr(c[3]) if c[3]!='os_sacrum' else (y,x);y=(y+y2)/2;cv='cervicalis' in c[2];return lambda p,n:((p[:,0]-(x+x2)/2)*c[1]>4.5)&(p[:,1]>y+(0 if cv else 3 if 'thoracica_0' in c[2] else 6))
    if k=='tm':return lambda p,n:abs(p[:,0])>35
    if k=='haut':return lambda p,n:p[:,2]>p[:,2].max()-22
    if k=='post':return lambda p,n:p[:,1]>np.percentile(p[:,1],30)
    y,x=arr(c[2])
    if k=='tete':return lambda p,n:(p[:,1]<y+5)&(abs(p[:,0]-x)<(22 if c[2][-2:] in('01','02') else 28))
    if k=='transv' and c[2][-2:]=='01':return lambda p,n:(p[:,1]>y-13)&(abs(p[:,0]-x)>24)
    if k=='transv' and c[2][-2:] in('01','02'):return lambda p,n:(p[:,1]>y+1)&(abs(p[:,0]-x)>19)
    if k=='transv':return lambda p,n:p[:,1]>y+9
def _t(t):
    n,a,b,dm,e,k=t;k=dict(k);k['choix']=choix_(k.get('choix'))
    try:
        if a=='atm':return atm(b)
        return joint(n,a,b,dm,e,**k)
    except Exception as x:print('ERREUR',n,repr(x)[:200]);return []
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp,os
    T=[t for t in taches() if len(sys.argv)<3 or any(f in t[0] for f in sys.argv[2].split(','))];O=pickle.load(open(sys.argv[1],'rb')) if os.path.exists(sys.argv[1]) else {}
    with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as x:
        for r in x.map(_t,T):O.update(dict(r))
    pickle.dump(O,open(sys.argv[1],'wb'));print(len(T),'demandees',len(O),'faites')
