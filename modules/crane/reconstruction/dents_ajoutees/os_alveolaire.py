"""Os alvéolaire reconstitué autour des racines, en pièces séparées des os d'origine.

Dossier de travail : variable TRAVAIL (par défaut le dossier courant).
"""
import os
B_ = os.environ.get("TRAVAIL", ".")
import numpy as np,sys,json
from scipy import ndimage as nd
from scipy.spatial import cKDTree as KT
from skimage.measure import marching_cubes
from concurrent.futures import ProcessPoolExecutor
Z=np.load(B_+'/lisse.npz');P=.3
FDI={'incisivus_medialis':1,'incisivus_lateralis':2,'caninus':3,'premolaris_primus':4,'premolaris_secundus':5,'molaris_primus':6,'molaris_secundus':7}
HC={'superior':{1:10,2:9,3:10,4:8,5:7.5,6:7.2,7:7},'inferior':{1:9,2:9.3,3:10.5,4:8.5,5:8,6:7.5,7:7}}   # hauteur de couronne, a priori ajusté au collet mesuré
COL={'dens_molaris_primus_inferior_dx':6.5,'dens_premolaris_secundus_inferior_dx':7.2}   # relus sur les vues : furcation visible avec la valeur automatique
JEU=1.5                                                                    # crête à 1,5 mm sous le collet
def voxel(v,t,o,n):
    """intérieur d'un maillage fermé, par parité le long de z"""
    q=(v-o)/P+np.array([.0137,.0071,0]);a,b,c=q[t[:,0]],q[t[:,1]],q[t[:,2]];lo=np.ceil(np.minimum(np.minimum(a,b),c)[:,:2]).astype(int);hi=np.floor(np.maximum(np.maximum(a,b),c)[:,:2]).astype(int)
    D=np.zeros((n[0],n[1],n[2]+1),np.int32);w=(hi-lo+1).clip(0);K=w.max(0);d=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0])
    for i in range(K[0]):
        for j in range(K[1]):
            k=np.where((w[:,0]>i)&(w[:,1]>j)&(abs(d)>1e-12))[0]
            if not len(k):continue
            x,y=lo[k,0]+i,lo[k,1]+j;A,B,C,dd=a[k],b[k],c[k],d[k]
            u=((x-A[:,0])*(C[:,1]-A[:,1])-(y-A[:,1])*(C[:,0]-A[:,0]))/dd;s=((B[:,0]-A[:,0])*(y-A[:,1])-(B[:,1]-A[:,1])*(x-A[:,0]))/dd
            g=(u>=0)&(s>=0)&(u+s<=1)&(x>=0)&(y>=0)&(x<n[0])&(y<n[1]);z=A[:,2]+u*(B[:,2]-A[:,2])+s*(C[:,2]-A[:,2]);z=np.ceil(z[g]).clip(0,n[2]).astype(int)
            np.add.at(D,(x[g],y[g],z),1)
    return np.cumsum(D,2)[:,:,:-1]%2==1
def collet(v,ax,tip,h0):
    """collet : là où la section diminue le plus vite, à moins de 0,8 mm de l'a priori"""
    h=(v-tip)@ax;H=np.arange(2,h.max()-2,.25);r=[]
    for x in H:
        q=v[abs(h-x)<.3];q=q-((q-tip)@ax)[:,None]*ax;r.append(np.linalg.norm(q-q.mean(0),axis=1).mean() if len(q)>5 else np.nan)
    g=-np.gradient(nd.gaussian_filter1d(np.array(r),2),.25);g=g-.06*abs(H-h0);k=abs(H-h0)<=.8;return float(H[k][np.nanargmax(g[k])])
def arcade(a):
    noms=[k[:-2] for k in Z.files if k.endswith('/v') and k.startswith('dens') and a in k];haut=a=='superior'
    os_=['maxilla_dx','maxilla_sn','os_palatinum_dx','os_palatinum_sn'] if haut else ['mandibula']
    T=np.concatenate([Z[n+'/v'] for n in noms]);o=T.min(0)-14;n=np.ceil((np.ptp(T,axis=0)+28)/P).astype(int)
    B=np.zeros(n,bool)
    for q in os_:B|=voxel(Z[q+'/v'].astype(float),Z[q+'/t'],o,n)
    dents=np.zeros(n,bool);rac=np.zeros(n,bool);best=np.full(n,1e9,np.float32);cote=np.full(n,-9.,np.float32);R={}
    for m in noms:
        v=Z[m+'/v'].astype(float);z=v[:,2];e=z.min() if haut else z.max();h=(z-e) if haut else (e-z);hc=HC[a][next(FDI[k] for k in FDI if k in m)]
        c0,c1=v[h<hc*.7].mean(0),v[h>hc+2].mean(0);ax=(c1-c0)/np.linalg.norm(c1-c0);p=(v-c0)@ax;tip=c0+ax*np.percentile(p,.5);cj=COL.get(m) or collet(v,ax,tip,hc);R[m]=round(cj,1)
        lo=np.floor((v.min(0)-o)/P).astype(int)-45;hi=np.ceil((v.max(0)-o)/P).astype(int)+46;lo=lo.clip(0);hi=np.minimum(hi,n);s=tuple(slice(x,y) for x,y in zip(lo,hi))
        V=voxel(v,Z[m+'/t'],o+lo*P,hi-lo);d=nd.distance_transform_edt(~V,sampling=P);G=np.stack(np.meshgrid(*[np.arange(x,y) for x,y in zip(lo,hi)],indexing='ij'),-1)*P+o
        H=((G-tip)@ax)-cj;dents[s]|=V;rac[s]|=V&(H>JEU-.3)
        k=d<best[s];best[s]=np.where(k,d,best[s])
        # hauteur sous le collet, moyenne pondérée par la proximité
        w=np.exp(-d/1.2).astype(np.float32)
        num[a][s]+=w*H;den[a][s]+=w
    H=num[a]/np.maximum(den[a],1e-9)
    # enveloppe : 1,3 mm autour des racines, puis fermeture entre dents et avec l'os d'origine
    dr=nd.distance_transform_edt(~rac,sampling=P);A=(dr<1.5)|B
    F=nd.distance_transform_edt(~(nd.distance_transform_edt(~A,sampling=P)<11.),sampling=P)>11.
    zone=(H>JEU)&(dr<9);F=(F|(dr<1.5))&zone
    f=nd.gaussian_filter((F|B).astype('f4'),2.6)-.5
    f=np.minimum(f,nd.gaussian_filter(np.where(zone|B,.5,-.5).astype('f4'),1.))
    f=np.where(dr<.9,np.maximum(f,np.clip((H-JEU)*.5,-.5,.5)),f)               # au moins 0,9 mm d'os devant chaque racine
    db=nd.distance_transform_edt(B,sampling=P);f=np.where(db>.5,-.5,f)         # os d'origine conservé, recouvrement de 0,5 mm
    f=np.where(dr>10,-.5,f)
    if haut:                                                                   # fosses nasales et sinus : rien au-delà de 0,9 mm des racines
        xm=int((-4.35-o[0])/P);lat=np.zeros_like(B);lat[:xm]=np.cumsum(B[:xm],0)>2;lat[xm:]=(np.cumsum(B[xm:][::-1],0)>2)[::-1]   # paroi osseuse plus en dehors
        ep=np.cumsum(B,2)*P;cav=~B&(ep>.3)&(lat|(ep>4.));cav=nd.binary_opening(cav,iterations=3)
        print('cavités, mm3 retirés',round(((f>0)&cav&(dr>.9)).sum()*P**3,1),'gardés',round(((f>0)&cav&(dr<=.9)).sum()*P**3,1))
        f=np.minimum(f,.5-1.*nd.gaussian_filter((cav&(dr>.9)).astype('f4'),1.2))
    sd=nd.distance_transform_edt(~dents,sampling=P)-nd.distance_transform_edt(dents,sampling=P);f=np.minimum(f,np.clip(nd.gaussian_filter(sd,.5),-.5,.5)+.0)
    l,_=nd.label(f>0);c=np.bincount(l.ravel());c[0]=0;keep=c>3000;f=np.where((f>0)&~keep[l],-.01,f)
    print(a,R,'morceaux',np.sort(c)[::-1][:5]);return f,o,noms
num,den={},{}
def main(a):
    global Z
    Z=np.load(B_+'/lisse.npz')
    noms=[k for k in Z.files if k.endswith('/v') and k.startswith('dens') and a in k];T=np.concatenate([Z[n] for n in noms]);n=np.ceil((np.ptp(T,axis=0)+28)/P).astype(int)
    num[a]=np.zeros(n,np.float32);den[a]=np.zeros(n,np.float32);f,o,_=arcade(a);out={}
    pieces={'processus_alveolaris_mandibulae':f} if a=='inferior' else {}
    if a=='superior':
        xm=(Z['maxilla_dx/v'][:,0].max()+Z['maxilla_sn/v'][:,0].min())/2;xm=-4.35;x=(np.arange(f.shape[0])*P+o[0])[:,None,None]
        pieces={'processus_alveolaris_maxillae_dx':np.minimum(f,np.clip((xm-x)/.6,-.5,.5)),'processus_alveolaris_maxillae_sn':np.minimum(f,np.clip((x-xm)/.6,-.5,.5))}
    for k,g in pieces.items():
        v,t,_,_=marching_cubes(np.pad(g,1,constant_values=-.5),0);v=(v-1)*P+o
        x=v[t]
        if np.einsum('ij,ij->',x[:,0],np.cross(x[:,1],x[:,2]))<0:t=t[:,::-1]
        import scipy.sparse as sp
        ed=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);A=sp.coo_matrix((np.ones(len(ed)),(ed[:,0],ed[:,1])),(len(v),)*2).tocsr();A=((A+A.T)>0).astype(float);A=sp.diags(1/np.asarray(A.sum(1)).ravel())@A
        for _ in range(15):v=v+.5*(A@v-v);v=v-.52*(A@v-v)
        out[k]=(v.astype('f4'),t.astype('i4'))
    return out
if __name__=='__main__':
    o={k:Z[k] for k in Z.files if 'processus_alveolaris' not in k}
    with ProcessPoolExecutor(2) as e:
        for r in e.map(main,('superior','inferior')):
            for k,(v,t) in r.items():o[k+'/v'],o[k+'/t'],o[k+'/comble']=v,t,np.zeros(len(v),bool);print(k,len(t))
    np.savez(B_+'/alv.npz',**o)
