import sys;pass
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree as K
from skimage.measure import marching_cubes
from skimage.segmentation import watershed
from lissage import adj,taubin
s=open('/tmp/entier.py').read();exec(s[s.index('def normales'):s.index('def adj')])
h=.48828125;b=np.load('/tmp/sq/maillages.npz');V=np.load('iso2.npy').astype(np.float32);LL=np.load('LL.npy');L=np.load('L.npy')
v1=b['vertebra_cervicalis_1/v'];ix=lambda v:np.stack([(-38-v[:,2])/h,v[:,1]/h+245.5,v[:,0]/h+170.5],1)
i1=ix(v1);lo=np.maximum(np.floor(i1.min(0)-22).astype(int),0);i2=ix(b['vertebra_cervicalis_2/v']);lo=np.minimum(lo,np.floor(i2.min(0)-6).astype(int));hi=np.minimum(np.ceil(np.maximum(i1.max(0),i2.max(0))+8).astype(int),V.shape);bx=tuple(slice(a,c) for a,c in zip(lo,hi));G=nd.gaussian_filter(V[bx],.5);T=np.load('T.npy',mmap_mode='r')[bx]
I=np.stack(np.meshgrid(*[np.arange(a,c) for a,c in zip(lo,hi)],indexing='ij'),-1).reshape(-1,3);X=np.stack([(I[:,2]-170.5)*h,(I[:,1]-245.5)*h,-38-I[:,0]*h],1)
def sd(n):
    v,t=b[n+'/v'].astype(float),b[n+'/t'];N=normales(v,t);d,i=K(v).query(X,k=3,workers=4);return np.einsum('ijk,ijk->ij',X[:,None]-v[i],N[i]).mean(1).reshape(G.shape)
s1,s2,s3=(sd(f'vertebra_cervicalis_{k}') for k in(1,2,3));os_=(LL[bx]==33)&(G>170);M=np.zeros(G.shape,np.int32);M[os_&(s1<-1.2)]=1;M[os_&(s2<-1.2)]=2;M[os_&(s3<-1.2)]=4;M[(LL[bx]==4)&(G>170)&(T>0)]=3
W=watershed(-np.clip(G,0,1600).astype(np.int16),M,mask=(LL[bx]==33)&(G>170)|(M>0),connectivity=2);res,P={},{}
for cible in(1,2):
    m=W==cible
    own=nd.gaussian_filter((nd.binary_dilation(m,iterations=1)&~((W>0)&~m)).astype(np.float32),.8)*2-1
    f=np.minimum((nd.gaussian_filter(G,.4)-215)/300,own*1.5);S=(f>0);l,_=nd.label(~S);c=np.bincount(l.ravel());f=np.where((l>0)&(c[l]<c[1:].max()),.6,f)
    S=np.pad(f>0,6);C=nd.binary_closing(S,iterations=3);l,_=nd.label(~C);C=l!=l[0,0,0];C=nd.binary_erosion(C,iterations=1)[6:-6,6:-6,6:-6];f=np.where(C&(f<=0),.6,f)
    q,_=nd.label(f>0);c=np.bincount(q.ravel());c[0]=0;f=np.where(q==c.argmax(),f,np.minimum(f,-.2));f=np.pad(f,1,constant_values=-1)
    v,t,_,_=marching_cubes(f,0);v=taubin(v.astype(float),adj(len(v),t),8)+lo-1;p=np.stack([(v[:,2]-170.5)*h,(v[:,1]-245.5)*h,-38-v[:,0]*h],1);a=p[t];sg=np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum();t=t if sg>0 else t[:,::-1]
    print('vol',abs(sg)/6000,'hauteur',np.ptp(p[:,2]),'avant',np.ptp(v1[:,2]),len(p));n=f'vertebra_cervicalis_{cible}';res.update({n+'/v':p.astype(np.float32),n+'/t':t.astype(np.int32),n+'/comble':np.zeros(len(p),bool)});P[cible]=(p,t)
np.savez('/tmp/cryo/atlas_axis.npz',**res)
C=np.load('mailles.npz');p,_=P[1];q2=P[2][0]
for n,x,(w,u) in(('occiput sur atlas',p,(C['os_occipitale/v'],C['os_occipitale/t'])),('axis sur atlas',p,P[2]),('C3 sur axis',q2,(b['vertebra_cervicalis_3/v'],b['vertebra_cervicalis_3/t']))):
    w=w.astype(float);d,i=K(w).query(x);q=np.einsum('ij,ij->i',x-w[i],normales(w,u)[i])[d<3];print(n,'min %.2f'%q.min(),'<-0,5 : %.4f'%(q<-.5).mean())
