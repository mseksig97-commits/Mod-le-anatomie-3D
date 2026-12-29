"""Maillages du larynx, de l'os hyoïde et des corps triticés dans le repère du modèle (mm)."""
import sys;sys.path.insert(0,'/tmp/lx')
import numpy as np,pickle
from scipy import ndimage as nd
from skimage.measure import marching_cubes
from recal import M,C,monde,transf
R=pickle.load(open('/tmp/lx/recal.pkl','rb'))['tout'];O={}
def oriente(v,t):return t if np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]]))>0 else t[:,::-1]
for n in C:
    if n.startswith('cartilago_triticea'):continue
    v,t=M[n];v=transf(monde(v),*R);O[n]=(v,oriente(v,t))
Z=np.load('/tmp/lx/ct_h.npz');V,x,y,z=(Z[k] for k in'Vxyz')
a=V[::-1].astype(float);zz=z[::-1] # z croissant
p=.4;zi=np.arange(-257,-222,p);k=np.interp(zi,zz,np.arange(len(zz)));G=nd.map_coordinates(a,np.stack(np.meshgrid(k,np.arange(len(y)),np.arange(len(x)),indexing='ij')),order=3,mode='nearest')
Y,X=np.meshgrid(y,x,indexing='ij');G=nd.gaussian_filter(G,.8)
def graines(s,pts,exclu=None):
    B=G>s
    if exclu is not None:B&=~exclu
    L,n=nd.label(B);o=np.zeros_like(B)
    for q in pts:
        i=(int(round((q[2]-zi[0])/p)),int(round((q[1]-y[0])/p)),int(round((q[0]-x[0])/p)));w=L[tuple(slice(j-3,j+4) for j in i)];w=w[w>0]
        if len(w):o|=L==np.bincount(w).argmax()
    return o
zz3,yy3,xx3=np.meshgrid(zi,y,x,indexing='ij')
bt=(yy3>-28.2)&(yy3<-22.5)&(zz3<-232.8)&(zz3>-246)&(xx3>9)
tn=bt&(G>210);td=graines(200,[(-29.8,-28.4,-236)]);cs=graines(210,[(-29,-30,-249)])
zone=(yy3<-24)&(zz3<-228.6)&(zz3>-255)&(xx3>-37)&(xx3<19)&~bt&~td&~cs
L,n=nd.label((G>210)&(yy3<-24)&~bt);c=np.bincount(L.ravel());c[0]=0;print('mandibule',c.max()*p**3);mand=L==c.argmax()
hs=(G>210)&zone&~mand;L,n=nd.label(hs);c=np.bincount(L.ravel());c[0]=0;hy=np.zeros_like(hs)
for i in np.argsort(-c)[:9]:
    if c[i]<5:continue
    m=[xx3[L==i].mean(),yy3[L==i].mean(),zz3[L==i].mean()];ok=not(abs(m[0]+9)<9 and m[2]>-240);print(i,round(c[i]*p**3,1),np.round(m,1),ok);hy|=(L==i)&ok
print('noyaux',[round(q.sum()*p**3) for q in(hy,tn,td,cs)])
# partage du demi-ton entre pièces voisines : chaque voxel >130 UH revient au noyau le plus proche
D=[nd.distance_transform_edt(~q) for q in(hy,tn,td,cs,mand)];pl=np.argmin(D,0)
for i,n,s in((0,'os_hyoideum',130),(1,'cartilago_triticea_sn',170),(2,'cartilago_triticea_dx',130)):
    B=(G>s)&(pl==i)&(D[i]*p<2.2);L,_=nd.label(B)
    if i==0:
        c=np.bincount(L.ravel());c[0]=0;print('hyoide composantes',[(int(k),round(c[k]*p**3)) for k in np.argsort(-c)[:6] if c[k]]);B=L==c.argmax()
        B=nd.binary_closing(B,iterations=2)
    else:c=np.bincount(L.ravel());c[0]=0;B=L==c.argmax()
    F=nd.binary_fill_holes(B)
    for ax in range(3):
        F|=np.moveaxis(np.stack([nd.binary_fill_holes(u) for u in np.moveaxis(F,ax,0)]),0,ax)
    dd=np.where(F,nd.distance_transform_edt(F),-nd.distance_transform_edt(~F));g=np.where(nd.binary_erosion(F),np.maximum(1,dd),np.clip((G-s)/80,-3,3));g=np.where(nd.binary_dilation(F,iterations=1),g,-1.);g=nd.gaussian_filter(g,.7)
    v,t,_,_=marching_cubes(g,0);v=np.stack([x[0]+v[:,2]*p,y[0]+v[:,1]*p,zi[0]+v[:,0]*p],1)
    from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc
    _,l=cc(coo_matrix((np.ones(len(t)),(t[:,0],t[:,1])),(len(v),len(v)))+coo_matrix((np.ones(len(t)),(t[:,1],t[:,2])),(len(v),len(v))),False);b=np.bincount(l).argmax();r=np.cumsum(l==b)-1;t=r[t[l[t[:,0]]==b]];v=v[l==b];O[n]=(v,oriente(v,t))
for n,(v,t) in O.items():print(n,len(t),'vol',round(np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]]))/6),v.min(0).round(1),v.max(0).round(1))
np.savez('/tmp/lx/brut.npz',**{f'{n}/{c}':a.astype('f4' if c=='v' else 'i4') for n,(v,t) in O.items() for c,a in(('v',v),('t',t))})
