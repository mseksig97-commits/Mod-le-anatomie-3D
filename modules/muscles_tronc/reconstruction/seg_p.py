"""Paroi du ventre et dos : repères côté sortie. Mêmes règles que seg_j.py ; les muscles déjà relevés sont exclus."""
import sys;sys.path[:0]=['/tmp/mus/mi','/tmp/mus']
import numpy as np
from scipy import ndimage as nd
from skimage.segmentation import watershed
from concurrent.futures import ThreadPoolExecutor
from seg_j import trace,nom
from seg import lire,os_masque
CAP=dict(RA=6.,EO=4.6,IO=4.6,TA=3.6,QL=9,SPI=4.5,ICO=12,LOG=15,TSP=11,SPT=6.5,LD=12,PMA=9)
cap=lambda n,k:((4.2 if k<1455 else 5.6) if n=='ICO' and k<1512 else 9. if n=='LOG' and k<1505 else CAP[n])
def volume(zone):
    x0,x1,y0,y1,z0,z1=zone;A=np.load('/tmp/mus/vt.npy',mmap_mode='r');B=np.load('/tmp/mus/vj.npy',mmap_mode='r');I=np.zeros((z1-z0,y1-y0,x1-x0,3),'f4');m=min(z1,1761)
    I[:m-z0]=A[z0-1001:m-1001,y0-30:y1-30,x0-130:x1-130]
    if z1>1761:I[1761-z0:]=B[1761-1480:z1-1480,y0-30:y1-30,x0-200:x1-200]
    # coupes abîmées 1488 à 1499 : mélange des voisines
    if z0<1487 and z1>1500:
        for k in range(1488,1500):w=(k-1487)/13;I[k-z0]=I[1487-z0]*(1-w)+I[1500-z0]*w
    return I
def interdit(zone,c):
    x0,x1,y0,y1,z0,z1=zone;X=np.zeros((z1-z0,y1-y0,x1-x0),bool)
    for f,G in((f'/tmp/mus/l_tr{c}.npz',('SA','TRA','RH','LEV')),(f'/tmp/mus/n_cu{c}.npz',('PSO','ILI','GME','GMA','GMI','TFL','SAR','RF','PEC','AL','AB'))):
        A=np.load(f);W=A['W'];N=list(A['noms']);z=list(map(int,A['zone']));a=[max(z[0],x0),min(z[1],x1),max(z[2],y0),min(z[3],y1),max(z[4],z0),min(z[5],z1)]
        X[a[4]-z0:a[5]-z0,a[2]-y0:a[3]-y0,a[0]-x0:a[1]-x0]|=np.isin(W[a[4]-z[4]:a[5]-z[4],a[2]-z[2]:a[3]-z[2],a[0]-z[0]:a[1]-z[0]],[N.index(g)+1 for g in G if g in N])
    return X
import glob,os
def oss(c):return [n for n in(os.path.basename(p)[4:-5] for p in glob.glob('/tmp/mus/rec_*.json')) if n.startswith(('vertebra_t','vertebra_l','os_sac')) or (n.startswith(('costa','os_coxae')) and n.endswith(c))]
def segmente(zone,Q,L0,c,sortie):
    I=volume(zone);R,G,B=(nd.gaussian_filter(I[...,k],(.5,.7,.7)) for k in range(3));M=(G<92)&(R>B*1.15)&(R>24);co=nd.gaussian_filter(I[...,1],(.3,.6,.6));C=co-nd.grey_opening(co,(1,7,7))+.15*co;GG=nd.gaussian_filter(G,(.3,.8,.8));del I,R,G,B
    O=os_masque(oss(c),*zone);M&=~O;M&=~interdit(zone,c);mk=np.where(M,Q,0).astype('i4')
    # chaque muscle est borné avant l'inondation, pour que les organes voisins n'entrent pas
    P=np.zeros_like(M)
    for i,n in enumerate(L0):
        for k in np.where((Q==i+1).any((1,2)))[0]:P[k]|=nd.distance_transform_edt(Q[k]!=i+1)*.66<cap(n,k+zone[4])
    for i,n in enumerate(L0):
        if n in('ICO','LOG'):
            for k in np.where((Q==i+1).any((1,2)))[0]:M[k]&=~((nd.distance_transform_edt(Q[k]!=i+1)*.66<CAP[n])&(GG[k]>76)&(nd.distance_transform_edt((Q[k]==0)|np.isin(Q[k],[L0.index('ICO')+1,L0.index('LOG')+1]))*.66>4))
    M&=P;W=watershed(C,np.where(M,mk,0),mask=M);V=np.zeros_like(W);e=(1,.66,.66);bb=nd.find_objects(W)
    def un(i):
        n=L0[i-1];b=tuple(slice(max(0,q.start-1),q.stop+1) for q in bb[i-1]);m=W[b]==i;q=Q[b]==i;o=np.zeros(m.shape,bool)
        for k in range(len(m)):
            if q[k].any() and m[k].any():o[k]=m[k]&(nd.distance_transform_edt(~q[k])*.66<cap(n,k+b[0].start+zone[4]))
        o=np.pad(o,3);r=.9 if n in('ICO','LOG','TSP') else .55;g=nd.distance_transform_edt(o,sampling=e)>r;o&=nd.distance_transform_edt(~g,sampling=e)<r+.7;L,_=nd.label(o,np.ones((3,3,3)));t=np.bincount(L.ravel());t[0]=0;o=(t>max(300,.03*t.max()))[L][3:-3,3:-3,3:-3];return i,n,b,o,int((t>max(300,.03*t.max())).sum())
    with ThreadPoolExecutor(3) as E:
        for i,n,b,o,nb in E.map(un,range(1,len(L0)+1)):
            V[b][o]=i;k=np.where(o.any((1,2)))[0]+b[0].start+zone[4];print(n,'%.1f cm3'%(o.sum()*.4356/1000),'brut %.1f'%((W[b]==i).sum()*.4356/1000),nb,k[0],k[-1])
    V[V==L0.index('LD')+1]=0 if 0 else L0.index('LD')+1;np.savez_compressed(sortie,W=V.astype('u1'),W0=W.astype('u1'),Q=Q.astype('i1'),noms=L0,zone=zone,autres=[])
if __name__=='__main__':
    f,c,s=sys.argv[1:4];zone,G=lire(f);x0,x1,y0,y1,z0,z1=zone;L0=list(dict.fromkeys(nom(k) for k in G));Q=trace(G,L0,(z1-z0,y1-y0,x1-x0),x0,y0,z0,z1)
    if c=='sn':
        # grand dorsal : le relevé déjà livré sert de repère, loin de l'ilio-costal
        A=np.load('/tmp/mus/l_trsn.npz');z=list(map(int,A['zone']));l=list(A['noms']).index('LD')+1;W=A['W'];n=0
        for k in range(max(z0,z[4],1340),min(z1,z[5],1600)):
            e=nd.distance_transform_edt(W[k-z[4]]==l)>1.5;yy,xx=np.nonzero(e);xx=xx+z[0]-x0;yy=yy+z[2]-y0;o=(xx>(660 if k<1430 else 700)-x0)&(xx<x1-x0)&(yy>=0)&(yy<y1-y0);xx,yy=xx[o],yy[o];f=Q[k-z0,yy,xx]==0;Q[k-z0,yy[f],xx[f]]=L0.index('LD')+1;n+=f.sum()
        print('repères LD',n)
    segmente(zone,Q,L0,c,s)
