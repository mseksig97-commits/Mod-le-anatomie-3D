"""Fascias et lames d'insertion du tronc. Nappes mesurées sur les coupes (fascia thoracolombaire, fascia pectoral) ou tendues entre deux bords (trapèze, clavipectoral)."""
import sys,os,numpy as np
sys.path.insert(0,'/tmp/mus')
from tendons_tr import *
from tendons_tr import _L
import fascias as F0
from fascias import lisse_o,epaissir,maille,lisse_m,boite,D as DI
from mailler_tr import modele2,R as RIB,T as TH,L_ as LU
from scipy.interpolate import interp1d
EPT=dict(thoracolumbalis=1.0,pectoralis=.6,clavipectoralis=.6,aponeurosis=.9,descendens=1.0)
for k in _L.files:
    if k.startswith(('os_sacrum','os_coxae')):Z[k]=_L[k]
def grille(G,ok=None):
    """nappe à partir d'une grille n×m×3 ; ok : cellules gardées"""
    n,m=G.shape[:2];i=np.arange(n*m).reshape(n,m);q=np.stack([i[:-1,:-1],i[:-1,1:],i[1:,1:],i[1:,:-1]],-1).reshape(-1,4)
    if ok is not None:q=q[ok.ravel()[q].all(1)]
    t=np.concatenate([q[:,[0,1,2]],q[:,[0,2,3]]]);u,j=np.unique(t,return_inverse=True);return G.reshape(-1,3)[u],j.reshape(-1,3)
def ecarter(v,t,oss,h,n=12):
    for _ in range(3):v=pousser(v.copy(),oss,h);v=lisse_o(v,t,n)[0]
    return pousser(v,oss,h*.8)
def thoracolumbalis(c):
    z0,z1=1440,1800;from PIL import Image
    from concurrent.futures import ThreadPoolExecutor as TP
    y0,y1,x0,x1=60,190,330,740
    with TP(4) as e:I=np.stack(list(e.map(lambda k:np.asarray(Image.open(f'/tmp/mus/c/{k}.png'))[y0:y1,x0:x1],range(z0,z1)))).astype('f4')
    for q in range(1488,1500):I[q-z0]=I[(1487 if q<1494 else 1500)-z0]
    A=nd.gaussian_filter(I,(.6,.8,.8,0));m=(A[...,1]<82)&(A[...,0]>A[...,2]*1.2)&(A[...,0]>24);m=nd.binary_opening(m,np.ones((1,3,3)))
    # premier muscle d'au moins 9 pixels d'épaisseur en venant de la peau
    r=np.cumsum(m,1);ep=np.zeros_like(r);ep[:,:-9]=r[:,9:]-r[:,:-9];first=np.argmax(ep>=8,1).astype(float);has=(ep>=8).any(1);first[~has]=np.nan
    # crête des processus épineux et du sacrum : points les plus postérieurs des os recalés
    from ovl import transf
    S=[]
    for n in TH(9,12)+LU(1,5)+['os_sacrum']:
        v=transf(n,Z[n+'/v'].astype(float));p=np.stack([963-v[:,2],(568-v[:,1]/.33)/2-.25,(1024+v[:,0]/.33)/2-.25],1);S.append(p)
    S=np.concatenate(S);K=np.arange(z0,z1);my=np.full(len(K),np.nan);mx=my.copy()
    for i,k in enumerate(K):
        a=S[np.abs(S[:,0]-k)<2.5];a=a[a[:,1]<150]
        if len(a):j=np.argsort(a[:,1])[:12];my[i],mx[i]=a[j,1].mean(),a[j,2].mean()
    ok=np.isfinite(my);l=np.array([np.nanmin(my[max(0,i-22):i+23]) for i in range(len(K))]);tip=ok&(my<l+7);my=np.interp(K,K[tip],my[tip]);mx=nd.gaussian_filter1d(np.interp(K,K[tip],mx[tip]),6);my=nd.gaussian_filter1d(my,5)
    f=first+y0;w=np.isfinite(f);j=nd.distance_transform_edt(~w,return_distances=False,return_indices=True);f=f[tuple(j)];f=nd.median_filter(f,(11,9))
    X=np.arange(x0,x1);lim=np.interp(K,[1440,1500,1552,1600,1645,1700,1715,1735,1760,1785,1799],[95,102,128,138,130,114,104,90,72,42,24])
    for i in range(len(K)):
        d=np.abs(X-mx[i]);q=np.clip((d-3)/9,0,1);f[i]=np.where(d<12,my[i]*(1-q)+np.minimum(f[i],my[i]+16)*q,f[i])
    f=nd.gaussian_filter(np.minimum(f,nd.grey_opening(f,(15,15))+3),(3,3))-1.2
    sg=-1 if c=='dx' else 1;s=np.linspace(0,1,64);G=np.zeros((len(K[::3]),64,3))
    for a,i in enumerate(range(0,len(K),3)):
        x=mx[i]+sg*s*lim[i];y=np.interp(x,X,f[i]);G[a]=np.stack([(2*(x+.25)-1024)*.33,(568-2*(y+.25))*.33,np.full(64,963.-K[i])],1)
    v,t=grille(G);v=modele2(v,c,RIB(7,12)+TH(8,12)+LU(1,5)+['os_sacrum',f'os_coxae'])
    return ecarter(lisse_o(v,t,20)[0],t,[f'vertebra_lumbalis_{i}' for i in range(1,6)]+['os_sacrum',f'os_coxae_{c}']+[f'vertebra_thoracica_{i:02d}' for i in(9,10,11,12)],.6),t
def ligne_mediane():
    P_=np.concatenate([Z[f'vertebra_{n}/v'].astype(float) for n in ['cervicalis_%d'%i for i in range(2,8)]+['thoracica_%02d'%i for i in range(1,13)]]);z=np.arange(-505,-205,1.5);y=[];x=[]
    for a in z:
        q=P_[np.abs(P_[:,2]-a)<1.5];q=q[np.argsort(-q[:,1])[:8]];y.append(q[:,1].mean());x.append(q[:,0].mean())
    y=np.array(y);l=nd.maximum_filter1d(y,17);k=y>l-6;y=np.interp(z,z[k],y[k])
    # au cou, bord postérieur du ligament nuchal : droite de l'épine de C7 à la protubérance occipitale externe
    e=zone('os_occipitale','Protuberantia occipitalis externa').mean(0);c7=Z['vertebra_cervicalis_7/v'].astype(float);c7=c7[c7[:,1].argmax()];g=z>c7[2];y[g]=c7[1]+(e[1]-c7[1])*(z[g]-c7[2])/(e[2]-c7[2]);y=nd.gaussian_filter1d(y,4);x=nd.gaussian_filter1d(np.interp(z,z[k],np.array(x)[k]),6);return z,np.stack([x,y+.6,z],1)
def aponeurosis(c):
    z,Mi=ligne_mediane();m=ve('trapezius',c);sg=-1 if c=='dx' else 1;A=[];k=[]
    for i,a in enumerate(z):
        q=m[np.abs(m[:,2]-a)<1.6]
        if len(q)>20:q=q[np.argsort(sg*q[:,0])[:25]];A.append(q.mean(0));k.append(i)
    A=np.array(A);A[:,0]+=sg*2.5;A=nd.gaussian_filter1d(A,3,axis=0);B=Mi[k];n=14;s=np.linspace(0,1,n)[None,:,None];G=A[:,None]*(1-s)+B[:,None]*s
    v,t=grille(G);return ecarter(v,t,['vertebra_cervicalis_%d'%i for i in range(3,8)]+['vertebra_thoracica_%02d'%i for i in range(1,13)],.6,8),t
def descendens(c):
    m=ve('trapezius',c);sg=-1 if c=='dx' else 1;hi=m[m[:,2]>m[:,2].max()-16];hi=hi[sg*hi[:,0]<46];B=[]
    xs=np.linspace(np.quantile(sg*hi[:,0],.02),np.quantile(sg*hi[:,0],.96),30)
    for x in xs:
        q=hi[np.abs(sg*hi[:,0]-x)<2];q=q[q[:,2]>q[:,2].max()-5];B.append(q.mean(0)-[0,0,3])
    B=nd.gaussian_filter1d(np.array(B),2.5,axis=0);l=np.concatenate([zone('os_occipitale','Linea nuchalis superior'),zone('os_occipitale','Protuberantia occipitalis externa')]);l=l[sg*l[:,0]>-1];o=np.argsort(sg*l[:,0]);l=l[o];X=sg*l[:,0]
    xt=np.linspace(1,min(38,X.max()),30);C=[]
    for x in xt:
        q=l[np.argsort(np.abs(X-x))[:6]].mean(0);C.append(os_('os_occipitale')[0][os_('os_occipitale')[2].query(q)[1]])
    C=nd.gaussian_filter1d(np.array(C),2,axis=0);s=np.linspace(0,1,50)[:,None,None];G=B[None]*(1-s)+C[None]*s;G[...,1]+=4*np.sin(np.pi*s[...,0])*0
    v,t=grille(G);return ecarter(v,t,['os_occipitale']+['vertebra_cervicalis_%d'%i for i in range(1,8)],.7,8),t
def pectoralis(c):
    A=np.load(f'/tmp/mus/n_co{c}.npz');N=list(A['noms']);x0,x1,y0,y1,z0,z1=map(int,A['zone']);m=A['W']==N.index('PMA')+1;s=boite(m);m=lisse_m(m[s],1.4);o=np.array([z0,y0,x0],float)+[q.start for q in s]
    h=nd.gaussian_filter(np.pad(m,8).astype('f4'),(3,3,3))[8:-8,8:-8,8:-8]>.38;f=DI(h);sh=(f>.2)&(f<1.6)&(np.cumsum(h[:,::-1],axis=1)[:,::-1]==0)
    F0.modele=lambda p,c:modele2(p,c,['humerus','clavicula','manubrium_sterni','corpus_sterni']+RIB(2,7));v,t=maille(sh,o,c,nd.gaussian_filter(f-DI(~h),1),.85,mini=1500,n=30);return v.astype(float),t
def clavipectoralis(c):
    sg=-1 if c=='dx' else 1;b='clavicula_'+c;u=os_(b)[0];m=ve('pectoralis_minor',c);X=sg*m[:,0];A=[];B=[]
    xs=np.linspace(np.quantile(X,.06),np.quantile(X,.93),34);cx=np.linspace(np.quantile(sg*u[:,0],.22),np.quantile(sg*u[:,0],.80),34)
    for x,y in zip(xs,cx):
        q=m[np.abs(X-x)<2];q=q[q[:,2]>q[:,2].max()-2.5];B.append(q.mean(0));w=u[np.abs(sg*u[:,0]-y)<2];w=w[w[:,2]<w[:,2].min()+1.5];A.append(w.mean(0))
    A,B=[nd.gaussian_filter1d(np.array(q),2,axis=0) for q in(A,B)];s=np.linspace(0,1,30)[:,None,None];v,t=grille(A[None]*(1-s)+B[None]*s)
    return ecarter(v,t,[b,f'scapula_{c}',f'costa_01_{c}',f'costa_02_{c}',obst('subclavius',c)],.7,8),t
NM=dict(thoracolumbalis='fascia_thoracolumbalis_{}',aponeurosis='aponeurosis_musculi_trapezii_{}',descendens='tendo_trapezii_pars_descendens_{}',pectoralis='fascia_pectoralis_{}',clavipectoralis='fascia_clavipectoralis_{}')
def fun(a):
    c,k=a;v,t=globals()[k](c);return NM[k].format(c),np.asarray(v,'f4'),np.asarray(t,'i4'),EPT[k]
if __name__=='__main__':
    with ProcessPoolExecutor(4) as P:r=list(P.map(fun,[(c,k) for k in('aponeurosis','descendens') for c in('dx','sn')]))
    Q={};O={}
    for n,v,t,e in r:Q[n+'/v'],Q[n+'/t']=v,t;w,u=epaissir(v,t,e);O[n+'/v'],O[n+'/t']=w,u;print(n,len(v),v.min(0).round(),v.max(0).round())
    np.savez('/tmp/mus/nappes_tr2.npz',**Q);np.savez('/tmp/mus/fascias_tr2.npz',**O)
