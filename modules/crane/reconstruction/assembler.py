import sys;pass
import numpy as np,json
from scipy import ndimage as nd
from skimage.measure import marching_cubes
import dents
V=np.load('iso2.npy').astype(np.float32);L=np.load('L.npy');G=nd.gaussian_filter(V,.5);noms={int(k):v for k,v in json.load(open('prov.json'))['noms'].items()}
Zs,Ys,Xs=V.shape;Z,Y,X=np.ogrid[:Zs,:Ys,:Xs]
# hyoide : seuil plus bas dans sa region (cornes peu denses), corne superieure du cartilage thyroide exclue
h=np.zeros(V.shape,bool);b=(slice(416,444),slice(118,186),slice(100,202));h[b]=G[b]>150
h&=~((X<120)&(Y>173)&(Z>424))&~((Z>440)&(Y>143))&~((X<118)&(Y>177))&~((Z>437)&(Y>138));q,_=nd.label(h);k=q[430,125:142,150:160];k=np.bincount(k[k>0]).argmax();c=nd.binary_dilation(q==k,iterations=4);t=np.bincount(q[c]);h=np.isin(q,[i for i in range(1,len(t)) if t[i]>60]);L[(L==32)]=0;L[h&(L!=30)]=32
F=dents.etiqueter(V.shape);d=(F>0)&(L==30)&(G>np.where(Z<384,700,230));L[d]=40+F[d]
L[(F>0)&(L==30)&(Z<383)]=0
L[L==31]=33
# seuil a mi-hauteur local
mx=nd.maximum_filter(G,7);thr=np.clip(.5*nd.gaussian_filter(mx,2),230,800)
thr=np.where(nd.binary_dilation(h,iterations=3),130,thr);T=(G-thr)/400
fz=(slice(180,335),slice(15,152),slice(70,255));f=G[fz];th=f-nd.grey_opening(f,size=(7,7,7));ma=np.isin(L[fz],[30,31,32]);fin=np.minimum(f-115,th-75)/150;bo=np.minimum(1,np.minimum.reduce([np.minimum(np.arange(n_),np.arange(n_)[::-1]).reshape([-1 if i_==j_ else 1 for j_ in range(3)])*np.ones(f.shape) for i_,n_ in enumerate(f.shape)])/10);bo[:,:12]=1 if 0 else bo[:,:12];T[fz]=np.where(ma,T[fz],np.maximum(T[fz],np.where((fin>0)&(bo>=.9)&((Z>190)[fz[0]]|((G[fz]>thr[fz]*.6)&(Z>186)[fz[0]])),fin,-9)))
# os spongieux clos : rempli ; cavites aeriennes : conservees
S=(L>0);vide=~(T>0);lab,n=nd.label(vide);cn=np.bincount(lab.ravel());mn=nd.minimum(G[::1],lab,np.arange(n+1));cl=(np.arange(n+1)>0)&(cn<cn[1:].max())&(mn>-150);W=cl[lab];
W|=S&(G>-50)&nd.binary_erosion(nd.binary_closing(S,iterations=2),iterations=2)&(mx>500)
T[W]=np.maximum(T[W],.6);del lab
# parois de sinus trouees : fermeture limitee aux tissus bordant l'air
o=T[fz]>0;fe=nd.binary_closing(np.pad(o,8),nd.generate_binary_structure(3,2),iterations=5)[8:-8,8:-8,8:-8];air=nd.binary_dilation(G[fz]<-400,iterations=3);cb=np.zeros(V.shape,bool);cb[fz]=fe&~o&(G[fz]>0)&air
for (xa,xb),gx,ym in(((75,134),(115,90,285),111),((184,250),(210,100,285),123)):   # paroi anterieure, laterale et toit du sinus maxillaire
    b_=(slice(232,336),slice(45,135),slice(xa,xb));ai,_=nd.label(G[b_]<-400);ai=ai==ai[gx[2]-232,gx[1]-45,gx[0]-xa]
    sh=nd.binary_dilation(ai,nd.generate_binary_structure(3,2),iterations=2)&~ai&(T[b_]<=0)&(G[b_]>-450)&(np.arange(45,135)<ym)[None,:,None]&(np.arange(232,336)<328)[:,None,None];cb[b_]|=sh
b_=(slice(205,246),slice(92,126),slice(72,102));cb[b_]|=nd.binary_closing(np.pad(T[b_]>0,8),nd.generate_binary_structure(3,2),iterations=4)[8:-8,8:-8,8:-8]&(T[b_]<=0)
T[cb]=np.maximum(T[cb],.35);T=np.where(nd.binary_dilation(cb),nd.gaussian_filter(T,.7),T)
# etiquette des voxels sans etiquette par le plus proche voisin
i=nd.distance_transform_edt(L==0,return_distances=False,return_indices=True);LL=L[tuple(i)];del i
np.save('LL.npy',LL);np.save('T.npy',T.astype(np.float32))
G0=np.load('tete.npz');print({k:G0[k].shape if G0[k].ndim else G0[k] for k in G0.files})
noms.update({30:'mandibula',32:'os_hyoideum',**{41+i:n for i,n in enumerate(dents.D)}});out={};hh=.48828125
for k,n in noms.items():
    m=LL==k;bb=nd.find_objects((m&(L==k)).astype(int))[0];bb=tuple(slice(max(s.start-4,0),min(s.stop+4,z)) for s,z in zip(bb,V.shape))
    own=nd.gaussian_filter(m[bb].astype(np.float32),.9)*2-1;fi=np.minimum(T[bb],own*1.2);fi=np.pad(fi,1,constant_values=-1)
    q,_=nd.label(fi>0,np.ones((3,3,3)));t=np.bincount(q.ravel());t[0]=0;fi[(q>0)&~(t[q]>=max(40,.004*t.max()))]=-.2
    v,tr,_,_=marching_cubes(fi,0);v+=np.array([s.start-1 for s in bb]);w=nd.map_coordinates(cb.astype(np.float32),v.T,order=1)>.3
    p=np.stack([(v[:,2]+85-255.5)*hh,(v[:,1]+10-255.5)*hh,-38-v[:,0]*hh],1);out[n+'/v']=p.astype(np.float32);a=p[tr];sg=np.einsum("ij,ij->i",a[:,0],np.cross(a[:,1],a[:,2])).sum();tr=tr if sg>0 else tr[:,::-1];out[n+"/t"]=tr.astype(np.int32);out[n+'/comble']=w
    a=p[tr];vol=abs(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6000);print(f'{n:20s} {len(v):7d} som {vol:6.1f} cm3 comble {w.mean():.2f}')
np.savez('mailles.npz',**out)
