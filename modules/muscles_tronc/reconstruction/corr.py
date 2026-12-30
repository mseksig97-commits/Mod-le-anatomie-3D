"""Accorde les étiquettes : retire l'espace intercostal de l'oblique externe, l'oblique externe du grand pectoral, l'ilio-costal du grand dorsal. Sortie n_co{c}.npz (EO, PMA, LD)."""
import sys;sys.path[:0]=['/tmp/mus','/tmp/mus/tr2']
import numpy as np
from scipy import ndimage as nd
from ovl import transf
G=np.load('/tmp/mus/interc_g.npz')
def pix(p):return np.stack([963-p[...,2],(568-p[...,1]/.33)/2-.25,(1024+p[...,0]/.33)/2-.25],-1)
V=np.load('/tmp/mus/vt.npy',mmap_mode='r')
for c in('dx','sn'):
    A=np.load(f'/tmp/mus/n_pa{c}.npz');N=list(A['noms']);z=list(map(int,A['zone']));W=A['W'];B=np.load(f'/tmp/mus/l_tr{c}.npz');M=list(B['noms']);y=list(map(int,B['zone']));X=B['W']
    U=[min(y[0],z[0]),max(y[1],z[1]),min(y[2],z[2]),max(y[3],z[3]),min(y[4],z[4]),max(y[5],z[5])];sh=(U[5]-U[4],U[3]-U[2],U[1]-U[0])
    def pose(F,q,m):o=np.zeros(sh,bool);o[q[4]-U[4]:q[5]-U[4],q[2]-U[2]:q[3]-U[2],q[0]-U[0]:q[1]-U[0]]=m;return o
    EO=pose(W,z,W==N.index('EO')+1);P2=pose(W,z,W==N.index('PMA')+1);L2=pose(W,z,W==N.index('LD')+1);IC=pose(W,z,np.isin(W,[N.index('ICO')+1,N.index('LOG')+1,N.index('SPI')+1]));P1=pose(X,y,X==M.index('PMA')+1);L1=pose(X,y,X==M.index('LD')+1);SA=pose(X,y,X==M.index('SA')+1)
    K=np.zeros(sh,bool);som=[]
    for i in range(1,12):
        n=f'musculus_intercostalis_internus_{i:02d}_{c}';e=n.replace('internus','externus')
        for n_ in(n,e):
            if n_+'/g' not in G.files:continue
            g=G[n_+'/g'].astype(float);s=G[n_+'/s'][...,None] if G[n_+'/s'].ndim==1 else np.broadcast_to(G[n_+'/s'],g.shape[:2])[...,None]
            q=pix((1-s)*transf(f'costa_{i:02d}_{c}',g.reshape(-1,3)).reshape(g.shape)+s*transf(f'costa_{i+1:02d}_{c}',g.reshape(-1,3)).reshape(g.shape)).reshape(-1,3);j=np.round(q-[U[4],U[2],U[0]]).astype(int);k=((j>=0)&(j<sh)).all(1);K[tuple(j[k].T)]=1
            w=np.round(q).astype(int);w=w[(w[:,0]>1001)&(w[:,0]<1486)&(w[:,1]>31)&(w[:,1]<438)&(w[:,2]>131)&(w[:,2]<888)]
            if len(w)>50:r=V[w[:,0]-1001,w[:,1]-30,w[:,2]-130].astype(int);som.append((i,n_[24:27],len(w),int(100*((r[:,1]<105)&(r[:,0]>r[:,2]*1.1)).mean())))
    print(c,'part de muscle au milieu des nappes (%) :',[(a,b,d) for a,b,_,d in som])
    cage=nd.distance_transform_edt(~K,sampling=(1,.66,.66))<2.3
    a0=EO.sum();EO2=EO&~cage&~SA;E1=EO2.copy();EO2=nd.distance_transform_edt(~(nd.distance_transform_edt(EO2,sampling=(1,.66,.66))>1.1),sampling=(1,.66,.66))<1.1;EO2&=~cage&~SA;EO2[1500-U[4]:]=E1[1500-U[4]:];print(c,'EO retiré %.1f cm3'%((a0-EO2.sum())*.4356/1000))
    h=1378-U[4];b=1443-U[4];P=P1&~nd.binary_dilation(EO2,iterations=1)&~cage;P[b+1:]=0;print(c,'PMA avant %.1f après %.1f'%(P1.sum()*.4356/1000,P.sum()*.4356/1000))
    # le nouveau relevé remplace l'ancien entre 1378 et 1443, avec le bord interne de l'ancien
    P[h:b+1]|=P2[h:b+1]&~EO2[h:b+1]&~cage[h:b+1];print('  réuni %.1f'%(P.sum()*.4356/1000))
    kk=1400-U[4];L=L1.copy();L[kk:]=L2[kk:];L[kk-8:kk]|=L2[kk-8:kk];L&=~nd.binary_dilation(IC,iterations=1);print(c,'LD avant %.1f après %.1f'%(L1.sum()*.4356/1000,L.sum()*.4356/1000),'coupes',np.where(L1.any((1,2)))[0][[0,-1]]+U[4],np.where(L2.any((1,2)))[0][[0,-1]]+U[4])
    O=np.zeros(sh,'u1');O[L]=3;O[P]=2;O[EO2]=1;np.savez_compressed(f'/tmp/mus/n_co{c}.npz',W=O,noms=['EO','PMA','LD'],zone=U)
