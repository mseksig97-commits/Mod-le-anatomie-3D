"""Fascias de l'épaule et du bras : nappes calculées sur l'enveloppe des muscles relevés."""
import sys,numpy as np
sys.path.insert(0,'/tmp/mus')
from scipy import ndimage as nd
from skimage.measure import marching_cubes,label
from concurrent.futures import ProcessPoolExecutor
from mailler import modele,lisse_t
E=(1,.66,.66);D=lambda m:nd.distance_transform_edt(~m,sampling=E).astype('f4')
CO={'dx':(1352,1545,1385,1532),'sn':(1340,1530,1372,1518)}   # niveaux : fascia brachial, cloisons
EP=.6   # épaisseur choisie, mm
def lisse_o(v,t,n):
    """lissage de Taubin d'une nappe ouverte ; le bord ne se lisse que le long du bord"""
    from scipy.sparse import coo_matrix
    e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);u,k=np.unique(e,axis=0,return_counts=True);B=np.zeros(len(v),bool);B[u[k==1]]=1;q=(k==1)|(~B[u[:,0]]|~B[u[:,1]]);u=u[q];kb=k[q]==1
    i=np.r_[u[:,0],u[:,1]];j=np.r_[u[:,1],u[:,0]];kb=np.r_[kb,kb];q=~B[i]|kb;A=coo_matrix((np.ones(q.sum()),(i[q],j[q])),(len(v),)*2).tocsr();d=np.maximum(np.asarray(A.sum(1)).ravel(),1)[:,None];x=v.astype(float).copy()
    for z in range(n):
        for l in(.55,-.5):x+=l*(A@x/d-x)
    return x,B
def maille(m,o,c,phi,niv,n=25,mini=300):
    """surface de niveau phi=niv dans le masque m : une seule nappe, lissée puis allégée ; -> repère du modèle"""
    import fast_simplification as fs
    from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc
    m=nd.binary_dilation(m,iterations=1);s=nd.find_objects(m.astype('i1'))[0];s=tuple(slice(max(0,q.start-2),q.stop+2) for q in s);v,t,_,_=marching_cubes(phi[s].astype('f4'),niv,mask=m[s]);v=v+[q.start for q in s]+o
    k=cc(coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2))[1];z=np.bincount(k);t=t[(z>max(mini,.12*z.max()))[k[t[:,0]]]];u,i=np.unique(t,return_inverse=True);v=v[u];t=i.reshape(-1,3)
    p=np.stack([(2*(v[:,2]+.25)-1024)*.33,(568-2*(v[:,1]+.25))*.33,963-v[:,0]],1);p,_=lisse_o(modele(p,c),t,n)
    p,t=fs.simplify(np.ascontiguousarray(p,np.float32),np.ascontiguousarray(t,np.int32),target_reduction=.8,agg=3);p,_=lisse_o(p,t,4);return p.astype('f4'),t.astype('i4')
def epaissir(v,t,e=EP):
    """solide fermé d'épaisseur e autour de la nappe"""
    v=v.astype(float);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);n=np.zeros_like(v)
    for i in range(3):np.add.at(n,t[:,i],f)
    n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9;E=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);K={tuple(x) for x in E.tolist()};b=np.array([x for x in E.tolist() if (x[1],x[0]) not in K]);N=len(v)
    return np.concatenate([v+n*e/2,v-n*e/2]).astype('f4'),np.concatenate([t,t[:,::-1]+N,np.stack([b[:,1],b[:,0],b[:,0]+N],1),np.stack([b[:,1],b[:,0]+N,b[:,1]+N],1)]).astype('i4')
def boite(m,g=14):
    s=nd.find_objects(m.astype('i1'))[0];return tuple(slice(max(0,q.start-g),min(d,q.stop+g)) for q,d in zip(s,m.shape))
def lisse_m(m,r):   # ouverture puis lissage d'un masque
    m=np.pad(m,3);g=nd.distance_transform_edt(m,sampling=E)>r;m=nd.distance_transform_edt(~g,sampling=E)<r+.3;return m[3:-3,3:-3,3:-3]
def un(a):
    c,k=a;A=np.load(f'/tmp/mus/l_eb{c}.npz');N=list(A['noms']);W=A['W'];O=A['O'];x0,x1,y0,y1,z0,z1=map(int,A['zone']);ix=lambda *n:np.isin(W,[N.index(q)+1 for q in n])
    if z0<1487:
        W=W.copy()
        for q in range(1488,1500):W[q-z0]=W[(1487 if q<1494 else 1500)-z0]
    o=np.array([z0,y0,x0],float)
    if k=='brachii' or k.startswith('septum'):
        za,zb,sa,sb=CO[c];xl=slice(0,330-x0) if c=='dx' else slice(770-x0,None);s=(slice(za-z0,zb-z0),slice(0,None),xl);w=W[s];H=O[s];o=o+[za-z0,0,(xl.start or 0)]
        i=lambda *n:np.isin(w,[N.index(q)+1 for q in n]);ant=i('BB','BRA','CB','BR','ECRL','PT','SUP','EXT');post=i('TLo','TLa','TMe','ANC');ant,post=lisse_m(ant,1.8),lisse_m(post,1.8);u=ant|post|i('D')&lisse_m(i('D'),2.2)|H
        r=9;e=np.pad(u,((0,0),(16,16),(16,16)),);b=np.stack([nd.distance_transform_edt(~q,sampling=.66)<r for q in e]);b=np.stack([nd.distance_transform_edt(q,sampling=.66)>r for q in b])|e
        g=np.stack([nd.distance_transform_edt(~q,sampling=.66)-nd.distance_transform_edt(q,sampling=.66) for q in b]).astype('f4');g=nd.gaussian_filter(g,(7,4,4),mode='nearest')-.7;g=g[:,16:-16,16:-16];b=g<0
        if k=='brachii':
            b2=(g<1.5)&(g>.2);return f'fascia_brachii_{c}',*maille(b2,o,c,g,.85)
        d1,d2=D(ant),D(post);m=(np.abs(d1-d2)<.75)&(d1<5.5)&b&(D(H)>.2);m[:max(0,sa-za)]=0;m[sb-za:]=0;cx=np.array([np.argwhere(q)[:,1].mean() if q.any() else np.nan for q in H]);X=np.arange(m.shape[2])[None,None];lat=X<cx[:,None,None] if c=='dx' else X>cx[:,None,None]
        m&=lat if 'laterale' in k else ~lat;return f'{k}_{c}',*maille(m,o,c,nd.gaussian_filter(d1-d2,1.5),0,mini=200)
    q={'deltoidea':'D','infraspinata':'IS','supraspinata':'SS'}[k];m=ix(q);s=boite(m);m=lisse_m(m[s],2.2);w=W[s];ref=(w>0)&~ix(q)[s]|O[s]
    h=np.pad(m,10).astype('f4');h=nd.gaussian_filter(h,(3.5,4,4) if k=='deltoidea' else 3)[10:-10,10:-10,10:-10]>(.36 if k=='deltoidea' else .4);f=D(h);sh=(f>.2)&(f<1.5);bone=D(O[s])
    if k=='infraspinata':sh&=np.cumsum(h,axis=1)==0
    elif k=='supraspinata':sh&=np.cumsum(h,axis=0)==0
    else:
        oy,ox=s[1].start,s[2].start;H=O[s];zc=np.arange(len(H));cy=np.zeros(len(H));cx=np.zeros(len(H));ref=O.copy()
        # centre : diaphyse humérale vers la coupe 1345, tenu constant au-dessus
        X=np.arange(O.shape[2]);side=(X+x0<330) if c=='dx' else (X+x0>760);C=[]
        for z in range(1300-z0,1380-z0):
            q=np.argwhere(O[z]&side[None]);C.append(q.mean(0))
        C=np.array(C);p=np.polyfit(np.arange(1300,1380),C,1);zz=np.clip(np.arange(len(H))+s[0].start+z0,1290,1400);cy=p[0,0]*zz+p[1,0]-oy;cx=p[0,1]*zz+p[1,1]-ox
        yy,xx=np.mgrid[:H.shape[1],:H.shape[2]]
        for z in range(len(H)):
            th=((np.arctan2(yy-cy[z],xx-cx[z])+np.pi)/(2*np.pi)*240).astype(int)%240;R=np.hypot(yy-cy[z],xx-cx[z]);mx=np.zeros(240);np.maximum.at(mx,th[h[z]],R[h[z]]);mx=nd.maximum_filter1d(mx,3,mode='wrap');sh[z]&=R>mx[th]-1.5
    sh&=bone>1.0
    return f'fascia_{k}_{c}',*maille(sh,o+[q.start for q in s],c,nd.gaussian_filter(f-D(~h),1),.85,mini=800,n=30)
if __name__=='__main__':
    J=[(c,k) for k in('brachii','septum_intermusculare_laterale_brachii','septum_intermusculare_mediale_brachii','deltoidea','infraspinata','supraspinata') for c in('dx','sn')]
    with ProcessPoolExecutor(3) as P:r=list(P.map(un,J))
    O={};Q={}
    for n,v,t in r:Q[n+'/v'],Q[n+'/t']=v,t;v,t=epaissir(v,t,1.0 if 'laterale' in n else EP);O[n+'/v']=v;O[n+'/t']=t;print(n,len(v),v.min(0).round(),v.max(0).round())
    np.savez('/tmp/mus/nappes.npz',**Q);np.savez('/tmp/mus/fascias.npz',**O)
