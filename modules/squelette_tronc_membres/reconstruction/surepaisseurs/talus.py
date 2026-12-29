import sys;sys.path.insert(0,'/tmp/men')
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
from retablir import remplir,lisseur
from recal import normales
u=np.load('/tmp/sq/volume.npz')['uh'];M=np.load('/tmp/ep/lisse.npz');C=np.load('/tmp/men/corr.npz')
def refaire(n,voisins,h=.4):
    v,t=M[n+'/v'].astype(float),M[n+'/t'];lo=v.min(0)-4;S=np.ceil((v.max(0)+4-lo)/h).astype(int);ax=[lo[i]+h*np.arange(S[i]) for i in range(3)]
    Zg,Yg,Xg=np.meshgrid(-138-ax[2],(ax[1]+239.53)/.9375,(ax[0]+239.53)/.9375,indexing='ij');A=nd.map_coordinates(u,[Zg,Yg,Xg],order=1,output='f4').transpose(2,1,0)
    B=A>140;ij=np.argwhere(B);q=ij*h+lo
    def dedans(w,s,q,m):
        T=cKDTree(w);d,j=T.query(q,workers=4);return ((q-w[j])*normales(w,s)[j]).sum(1)<m
    k=dedans(v,t,q,.3)
    for o in voisins:
        w=C[o+'/v'].astype(float);k&=~dedans(w,M[o+'/t'],q,.25)
    B[tuple(ij[~k].T)]=False;B=remplir(nd.binary_closing(B,iterations=3))
    o=nd.binary_opening(B,iterations=5);L,_=nd.label(o);c=np.bincount(L.ravel());c[0]=0;o=L==c.argmax();B=nd.binary_dilation(o,iterations=4,mask=B)
    sd=nd.gaussian_filter((nd.distance_transform_edt(~B)-nd.distance_transform_edt(B)).astype('f4')*h,1.2)
    p,f,_,_=marching_cubes(np.pad(sd,1,constant_values=5),0);p=(p-1)*h+lo;f=f.astype(int)
    W=lisseur(len(p),f)
    for _ in range(12):p=p+.5*(W@p-p);p=p-.52*(W@p-p)
    if np.einsum('ij,ij->i',p[f[:,0]],np.cross(p[f[:,1]],p[f[:,2]])).sum()>0:f=f[:,::-1]
    print(n,len(p),'vol',abs(np.einsum('ij,ij->i',p[f[:,0]],np.cross(p[f[:,1]],p[f[:,2]])).sum()/6000).round(1));d,_=cKDTree(p).query(v);print('ancien->nouveau mm',np.percentile(d,(50,95,100)).round(2))
    return p.astype('f4'),f.astype('i4')
R={}
for c in('dx','sn'):
    R[f'talus_{c}/v'],R[f'talus_{c}/t']=refaire(f'talus_{c}',[f'calcaneus_{c}',f'os_naviculare_{c}',f'tibia_{c}',f'fibula_{c}'])
np.savez('/tmp/men/talus.npz',**R)
