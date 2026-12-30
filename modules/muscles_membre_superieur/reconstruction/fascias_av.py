"""Fascia de l'avant-bras, rétinaculum des extenseurs, aponévroses bicipitale et palmaire : nappes calculées sur l'enveloppe des pièces voisines. Étendues et épaisseurs choisies."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from fascias import maille,epaissir,lisse_m,lisse_o,nd
from tendons_ma import Doigt,os_,Z,RELIEFS
from skimage.measure import marching_cubes
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
import fast_simplification as fs
CO={'dx':(1542,1712),'sn':(1527,1684)}
ZL={}
for f in('l_avdx','l_avsn','l_ebdx','l_ebsn'):
    q=np.load(f'/tmp/mus/{f}.npz');ZL[f]={k:q[k] for k in('W','O','zone','noms')}
M={}
for f in('tendons_ma','ventres_ma','ventres_av','tout'):
    q=np.load(f'/tmp/mus/{f}.npz');M.update({k:q[k] for k in q.files})
FR=dict(np.load('/tmp/fb/a5/maillages.npz').items()) if 0 else None
_a=np.load('/tmp/fb/a5/maillages.npz');RF={c:_a[f'retinaculum_flexorium_carpi_{c}/v'].astype(float) for c in('dx','sn')}
def antebrachii(c):
    A=ZL['l_av'+c];x0,x1,y0,y1,z0,z1=map(int,A['zone']);a,b=CO[c];W=A['W'][a-z0:b-z0];O=A['O'][a-z0:b-z0]
    u=lisse_m(W>0,1.6)|O;r=9;e=np.pad(u,((0,0),(16,16),(16,16)));q=np.stack([nd.distance_transform_edt(~k,sampling=.66)<r for k in e]);q=np.stack([nd.distance_transform_edt(k,sampling=.66)>r for k in q])|e
    g=np.stack([nd.distance_transform_edt(~k,sampling=.66)-nd.distance_transform_edt(k,sampling=.66) for k in q]).astype('f4');g=nd.gaussian_filter(g,(6,4,4),mode='nearest')-.6
    return maille((g<1.5)&(g>.2),np.array([a,y0-16,x0-16],float),c,g,.85)
def enveloppe(P,lo,hi,r,sig,niv,garde,pas=.7,n=25):
    lo=np.array(lo)-r-4;k=np.ceil((np.array(hi)+r+4-lo)/pas).astype(int);G=np.zeros(k,bool);i=np.round((P-lo)/pas).astype(int);i=i[((i>=0)&(i<k)).all(1)];G[tuple(i.T)]=1;G=nd.binary_dilation(G,iterations=1)
    q=nd.distance_transform_edt(~G)*pas<r;q=nd.distance_transform_edt(q)*pas>r-.7;f=(nd.distance_transform_edt(~q)-nd.distance_transform_edt(q))*pas;f=nd.gaussian_filter(f.astype('f4'),sig/pas);v,t,_,_=marching_cubes(f,niv);v=v*pas+lo
    w=lisse_o(v,t,30)[0];g=np.cross(w[t[:,1]]-w[t[:,0]],w[t[:,2]]-w[t[:,0]]);N_=np.zeros_like(w)
    for i_ in range(3):np.add.at(N_,t[:,i_],g)
    N_/=np.linalg.norm(N_,axis=1,keepdims=True)+1e-9;s_=np.sign(((v-P.mean(0))*N_).sum(1).mean());garde.N=N_*s_;m=garde(v);t=t[m[t].all(1)];u,i=np.unique(t,return_inverse=True);v=v[u];t=i.reshape(-1,3)
    from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc
    l=cc(coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2))[1];b=np.bincount(l).argmax();t=t[l[t[:,0]]==b];u,i=np.unique(t,return_inverse=True);v=v[u];t=i.reshape(-1,3)
    v,_=lisse_o(v,t,n);v,t=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(t,np.int32),target_reduction=.6,agg=3);v,_=lisse_o(v,t,6);return v.astype('f4'),t.astype('i4')
def extenseurs(c):
    q=[x for x in RELIEFS['radius_'+c] if x['la']=='Tuberculum dorsale radii'][0];z=np.array(q['p']).reshape(-1,4)[:,:3].mean(0);R=os_('radius_'+c)[0];U=os_('ulna_'+c)[0]
    d=R[R[:,2]<R[:,2].min()+25].mean(0);h=R[(R[:,2]>R[:,2].min()+70)&(R[:,2]<R[:,2].min()+85)].mean(0);a=(d-h)/np.linalg.norm(d-h);u=U[U[:,2]<U[:,2].min()+15].mean(0)-d;u-=(u@a)*a;u/=np.linalg.norm(u);n=np.cross(a,u);n*=np.sign((z-d)@n)
    P=[R,U]+[M[f'tendo_{k}_{c}/v'].astype(float) for k in('extensor_digitorum_2','extensor_digitorum_3','extensor_digitorum_4','extensor_digitorum_5','extensor_indicis','extensor_digiti_minimi','extensor_carpi_ulnaris','extensor_carpi_radialis_longus','extensor_carpi_radialis_brevis','extensor_pollicis_longus','extensor_pollicis_brevis','abductor_pollicis_longus')]
    P=np.concatenate(P);s=(P-z)@a;P=P[np.abs(s)<34];Du=U[U[:,2]<U[:,2].min()+15].mean(0)
    def garde(v):
        s=(v-z)@a-.28*((v-d)@u);w=v-(d+Du)/2;w=w-(w@a)[:,None]*a;t=np.arctan2(w@n,w@u);return (np.abs(s-1)<7)&(t>-.25)&(t<np.pi+.25)
    return enveloppe(P,P.min(0),P.max(0),7,1.6,1.1,garde)
def palmaris(c):
    D={i:Doigt(c,i) for i in(2,3,4,5)};n=D[3].n[0]+D[4].n[0];n/=np.linalg.norm(n);f=RF[c].mean(0);T={i:D[i].J[1] for i in D};b=(T[3]+T[4])/2;a=b-f;a-=(a@n)*n;L=np.linalg.norm(a);a/=L;u=np.cross(a,n);u*=np.sign((T[2]-T[5])@u)
    P=np.concatenate([M[f'tendo_flexor_digitorum_{k}_{i}_{c}/v'] for k in('profundus','superficialis') for i in D]+[RF[c]]+[M[f'{k}_{c}/v'] for k in('adductor_pollicis','lumbricalis_manus_1','lumbricalis_manus_2','lumbricalis_manus_3','lumbricalis_manus_4')]+[os_(f'os_metacarpi_{i}_{c}')[0] for i in D]).astype(float)
    TH=cKDTree(np.concatenate([M[f'{k}_{c}/v'].astype(float)[:,:]-0 for k in('abductor_pollicis_brevis','flexor_pollicis_brevis','opponens_pollicis','flexor_digiti_minimi_brevis_manus','abductor_digiti_minimi_manus')]))
    s=(P-f)@a;P=P[(s>-14)&(s<L+22)];r2,r5=(T[2]-f)@u+3,(T[5]-f)@u-3
    def garde(v):
        q=v-f;s=(q@a)/L;l=q@u;k=np.clip(s,0,1)**1.15;hi=7+(r2-7)*k;lo=-7+(r5+7)*k
        x=np.array([(T[i]-f)@u for i in(5,4,3,2)]);fente=(s>.86)&(np.abs(l[:,None]-(x[1:]+x[:-1])/2).min(1)<(s-.86)*14)   # languettes vers les doigts
        d,i=TN.query(v);nn=(k0.N@n)>.25
        return (s>-.02)&(s<1.02)&(l<hi)&(l>lo)&nn&~fente&(TH.query(v)[0]>.8)
    TN=cKDTree(P);H=np.array([(T[i]-f)@a for i in T])
    def k0(v):return garde(v)
    return enveloppe(P,P.min(0),P.max(0),9,1.8,1.0,k0,n=35)
def normales(v,t):
    g=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);n=np.zeros_like(v)
    for k in range(3):np.add.at(n,t[:,k],g)
    n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9;return n*np.sign(((v-v.mean(0))*n).sum(1).mean())
def couvrir(c,v,t,marge=.8):
    """écarte la nappe pour qu'elle passe par-dessus les tendons et ventres superficiels"""
    from scipy.sparse import coo_matrix
    v=v.astype(float);P=np.concatenate([x.astype(float) for k,x in M.items() if k.endswith(c+'/v') and k.split('_')[-2]!='x' and not k.startswith(('biceps','brachialis','triceps','deltoid'))]);P=P[(P>v.min(0)-6).all(1)&(P<v.max(0)+6).all(1)];K=cKDTree(P)
    i=np.r_[t[:,0],t[:,1],t[:,2]];j=np.r_[t[:,1],t[:,2],t[:,0]];A=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),(len(v),)*2).tocsr();A.data[:]=1;d=np.asarray(A.sum(1)).ravel()
    for _ in range(4):
        n=normales(lisse_o(v,t,20)[0],t);h=np.zeros(len(v))
        for a,q in enumerate(K.query_ball_point(v,4)):
            if q:
                w=P[q]-v[a];z=w@n[a];l=np.linalg.norm(w-z[:,None]*n[a],axis=1);z=z[(l<1.6)&(z<3.6)]
                if len(z):h[a]=max(z.max()+marge,0)
        if h.max()<.3:break
        g=h.copy()
        for _ in range(14):g=np.maximum(A@g/d,h*.95)
        for _ in range(8):g=(g+A@g/d)/2
        v+=n*g[:,None]
    print('fascia',c,'tours',_,'écart max',h.max().round(2),'écarté de',g.max().round(2));return lisse_o(v,t,14)[0].astype('f4'),t
def bicipitalis(c,F):
    """bande du bord médial du tendon distal du biceps au fascia, en bas et en dedans, sur les fléchisseurs"""
    v,t=F[0].astype(float),F[1];n=normales(v,t);T=cKDTree(v);s=1 if c=='dx' else -1;R=os_('radius_'+c)[0].astype(float);a=R[R[:,2]<R[:,2].min()+20].mean(0)-R[R[:,2]>R[:,2].max()-20].mean(0);a/=np.linalg.norm(a)
    m=np.array([s,0,0.]);m-=(m@a)*a;m/=np.linalg.norm(m);p=np.cross(a,m);p*=-np.sign(p[1])
    b=M[f'biceps_brachii_{c}/v'].astype(float);tn=M[f'tendo_biceps_brachii_distalis_{c}/v'].astype(float);zt=b[:,2].min();q=np.concatenate([b,tn]);A=[]
    for h in np.linspace(5,-5,6):
        r=q[np.abs(q[:,2]-(zt+h))<2];A.append(r[(r@(m*.8+p*.6)).argmax()])
    A0=np.mean(A,0);u=v[np.abs((v-A0)@a-40)<2.5];ce=u.mean(0);B0=u[((u-ce)@(m*.8+p*.6)).argmax()];nb=n[T.query(B0)[1]]
    L=60;W=24;x=np.linspace(0,1,L)[:,None,None];y=np.linspace(-1,1,W)[None,:,None];d=B0-A0;d/=np.linalg.norm(d);na=(m*.6+p*.8);na/=np.linalg.norm(na);ta=np.cross(na,d);ta/=np.linalg.norm(ta);tb=np.cross(nb,d);tb/=np.linalg.norm(tb)
    G=(A0*(1-x)+B0*x)+y*(4.5+5.*x)*((1-x)*ta+x*tb)
    for _ in range(3):
        e,i=T.query(G.reshape(-1,3),k=6);w=1/(e+.3);w/=w.sum(1,keepdims=True);S=((v[i]-n[i]*.9)*w[...,None]).sum(1).reshape(L,W,3);k=np.clip((x-.08)/.3,0,1);k=k*k*(3-2*k);dz=((S-G)*(n[i[:,0]].reshape(L,W,3))).sum(2,keepdims=True)*n[i[:,0]].reshape(L,W,3);G=G+k*dz;G=nd.gaussian_filter(G,(2,1.5,0),mode='nearest')
    i=np.arange(L*W).reshape(L,W);t=np.concatenate([np.stack([i[:-1,:-1],i[1:,:-1],i[:-1,1:]],-1).reshape(-1,3),np.stack([i[1:,:-1],i[1:,1:],i[:-1,1:]],-1).reshape(-1,3)]);g=np.linalg.norm
    print('bicipitale',c,'largeur',g(np.diff(G,axis=1),axis=2).sum(1)[::12].round(1),'moyenne',g(np.diff(G,axis=1),axis=2).sum(1).mean().round(1),'longueur',g(np.diff(G,axis=0),axis=2).sum(0).mean().round(1));return G.reshape(-1,3).astype('f4'),t.astype('i4')
def un(a):
    c,k=a
    if k=='av':
        F=couvrir(c,*antebrachii(c)[:2]);return [(f'fascia_antebrachii_{c}',*F),(f'aponeurosis_bicipitalis_{c}',*bicipitalis(c,F))]
    return [(f'retinaculum_extensorium_manus_{c}',*extenseurs(c))] if k=='ext' else [(f'aponeurosis_palmaris_{c}',*palmaris(c))]
EPA={'fascia':.6,'aponeurosis_b':.85,'aponeurosis_p':1.0,'retinaculum':1.7}
if __name__=='__main__':
    with ProcessPoolExecutor(3) as Q:R=[x for r in Q.map(un,[(c,k) for k in('av','ext','pal') for c in('dx','sn')]) for x in r]
    O={};E={}
    for n,v,t in R:
        O[n+'/v'],O[n+'/t']=v,t;e=[EPA[k] for k in EPA if n.startswith(k)][0];E[n+'/v'],E[n+'/t']=epaissir(v,t,e);print(n,len(v),v.min(0).round(),v.max(0).round())
    np.savez('/tmp/mus/nappes_av.npz',**O);np.savez('/tmp/mus/fascias_av.npz',**E)
