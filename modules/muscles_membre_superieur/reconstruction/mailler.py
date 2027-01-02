"""Maillage de chaque muscle puis passage dans le repère du modèle (transformation os par os, pondérée par la distance)."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as Ro
from skimage.measure import marching_cubes,label
from concurrent.futures import ProcessPoolExecutor
from ovl import transf
NOMS=dict(D='deltoideus',SS='supraspinatus',IS='infraspinatus',TMi='teres_minor',TMa='teres_major',SSc='subscapularis',CB='coracobrachialis',BB='biceps_brachii',BRA='brachialis',TLo='triceps_brachii_caput_longum',TLa='triceps_brachii_caput_laterale',TMe='triceps_brachii_caput_mediale',ANC='anconeus')
LIM={'dx':dict(TMa=(1315,1390),ANC=(1528,1590),SS=(1240,1286),SSc=(1268,1375)),'sn':dict(TMa=(1300,1381),ANC=(1516,1575),SS=(1232,1276),SSc=(1258,1366),BRA=(1335,1560),BB=(1285,1530))}
OSM={'D':('scapula','clavicula','humerus'),'ANC':('ulna','humerus')}
_zf=np.load('/tmp/ep/lisse.npz');Z={k:_zf[k] for k in _zf.files if k[-5:] in('_dx/v','_sn/v')}
def inverse(n,p):
    r=json.load(open(f'/tmp/mus/rec_{n}.json'));c=np.array(r['c']);return (p-c-r['t'])@Ro.from_rotvec(r['r']).as_matrix()+c
def modele(p,c,os=('scapula','clavicula','humerus','ulna','radius')):
    D=[];Q=[]
    for o in os:
        n=f'{o}_{c}';v=transf(n,Z[n+'/v'].astype(float));D.append(cKDTree(v).query(p)[0]);Q.append(inverse(n,p))
    w=1/(np.stack(D,1)+2)**3;w/=w.sum(1,keepdims=True);return sum(w[:,i:i+1]*q for i,q in enumerate(Q))
def lisse_t(v,t,n=12):
    from scipy.sparse import coo_matrix
    e=np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(len(v),)*2).tocsr();A=((A+A.T)>0).astype(float);d=np.asarray(A.sum(1)).ravel()[:,None]
    for i in range(n):
        for l in(.5,-.53):v=v+l*(A@v/d-v)
    return v
def un(a):
    c,k=a;A=np.load(f'/tmp/mus/l_eb{c}.npz');N=list(A['noms']);x0,x1,y0,y1,z0,z1=A['zone'];m=A['W']==N.index(k)+1
    a0,b0=LIM[c].get(k,(z0,z1));m[:max(0,a0-z0)]=0;m[b0-z0:]=0
    if z0<1487 and z1>1500:   # coupes abîmées : étiquettes voisines, avant interpolation
        for q in range(1488,1500):m[q-z0]=m[(1487 if q<1494 else 1500)-z0]
    e=(1,.66,.66);ro={'D':2.2,'BRA':2.0}.get(k,1.6);bb=nd.find_objects(m.astype('i1'))[0];h=np.pad(m[bb],3);g=nd.distance_transform_edt(h,sampling=e)>ro;h&=nd.distance_transform_edt(~g,sampling=e)<ro+.4;m[bb]=h[3:-3,3:-3,3:-3]
    L=label(m);n=np.bincount(L.ravel());n[0]=0;m=np.isin(L,np.where(n>max(400 if k!='D' else 4000,.04*n.max()))[0])
    s=nd.find_objects(m.astype("i1"))[0];s=tuple(slice(max(0,q.start-8),min(d,q.stop+8)) for q,d in zip(s,m.shape));m=np.pad(m[s],2);O=np.pad(A['O'][s],2);o=np.array([s[0].start-2+z0,s[1].start-2+y0,s[2].start-2+x0])
    b=nd.distance_transform_edt(~m,sampling=(1,.66,.66))<2;m=(nd.distance_transform_edt(b,sampling=(1,.66,.66))>2)|m   # fermeture 2 mm : cloisons graisseuses internes
    f=np.where(m,nd.distance_transform_edt(m,sampling=(1,.66,.66)),-nd.distance_transform_edt(~m,sampling=(1,.66,.66))).astype('f4')
    if o[0]<1487 and o[0]+len(f)>1500:   # coupes 1488 à 1499 abîmées : interpolation
        i,j=1487-o[0],1500-o[0]
        for q in range(i+1,j):f[q]=f[i]*(j-q)/(j-i)+f[j]*(q-i)/(j-i)
    vol=(f>0).sum();f=np.clip(f,-6,6);f=nd.gaussian_filter(f,(1.2,1.8,1.8));iso=np.partition(f.ravel(),-vol)[-vol]
    v,t,_,_=marching_cubes(f,iso,step_size=1);v=v+o;p=np.stack([(2*(v[:,2]+.25)-1024)*.33,(568-2*(v[:,1]+.25))*.33,963-v[:,0]],1)
    p=modele(p,c);p=lisse_t(p,t)
    q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    if V<0:t=t[:,::-1]
    return f'{NOMS[k]}_{c}',p.astype('f4'),t.astype('i4'),abs(V)/1000
if __name__=='__main__':
    with ProcessPoolExecutor(4) as P:R=list(P.map(un,[(c,k) for k in NOMS for c in('dx','sn')]))
    np.savez('/tmp/mus/ventres.npz',**{n+s:x for n,p,t,V in R for s,x in(('/v',p),('/t',t))})
    for n,p,t,V in R:print(n,len(p),'%.1f cm3'%V)
