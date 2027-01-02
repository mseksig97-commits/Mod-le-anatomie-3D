"""Ramène au bord osseux du scanner les surfaces articulaires qui débordaient dans le cartilage.
Le solide osseux est le scanner au-dessus de 140 UH (le cartilage est vers 80), cavités comblées ; seuls les sommets à plus de 0,4 mm au dehors bougent."""
import sys;sys.path.insert(0,'/tmp/men')
import numpy as np
from scipy import ndimage as nd,sparse
from recal import normales
def remplir(B):
    F=nd.binary_fill_holes(B);
    for ax in range(3):
        for i in range(B.shape[ax]):
            s=[slice(None)]*3;s[ax]=i;F[tuple(s)]|=nd.binary_fill_holes(B[tuple(s)])
    return F
def lisseur(n,t):
    e=np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]];A=sparse.coo_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(n,n)).tocsr();A.data[:]=1
    return sparse.diags(1/np.maximum(A.sum(1).A1 if hasattr(A.sum(1),'A1') else np.asarray(A.sum(1)).ravel(),1))@A
def retablir(u,v,t,boite,seuil=140,h=.5,mini=.5):
    v=v.astype(float).copy();k=np.all((v>boite[0])&(v<boite[1]),1);lo=v[k].min(0)-4;hi=v[k].max(0)+4;S=np.ceil((hi-lo)/h).astype(int)+1
    ax=[lo[i]+h*np.arange(S[i]) for i in range(3)];Zg,Yg,Xg=np.meshgrid(-138-ax[2],(ax[1]+239.53)/.9375,(ax[0]+239.53)/.9375,indexing='ij')
    C=nd.map_coordinates(u,[Zg,Yg,Xg],order=1,output='f4').transpose(2,1,0)
    B=C>seuil
    q=np.argwhere(B)*h+lo;from scipy.spatial import cKDTree;m=np.all((v>lo-6)&(v<hi+6),1);nn=normales(v,t)[m];T=cKDTree(v[m]);d,j=T.query(q,workers=4)
    dedans=((q-v[m][j])*nn[j]).sum(1)<.4;ij=np.argwhere(B)[~dedans];B[tuple(ij.T)]=False   # exclut l'os voisin
    B=remplir(nd.binary_closing(B,iterations=3));L,_=nd.label(nd.binary_opening(B,iterations=2));B=L==np.bincount(L[L>0]).argmax()
    sd=nd.distance_transform_edt(~B,sampling=h)-nd.distance_transform_edt(B,sampling=h)
    sd=nd.gaussian_filter(sd.astype('f4'),1);G=np.stack(np.gradient(sd,h));f=lambda A,p:nd.map_coordinates(A,((p-lo)/h).T,order=1,mode='nearest')
    s0=f(sd,v);act=k&(s0>mini)&(s0<15);W=lisseur(len(v),t);w=act.astype(float)
    for _ in range(12):w=np.maximum(w*.0+W@w,act)          # bord de zone progressif
    P=v.copy();idx=np.where(k&(w>.02))[0]
    for _ in range(15):
        s=f(sd,P[idx]);g=np.stack([f(G[i],P[idx]) for i in range(3)],1);g/=np.linalg.norm(g,axis=1,keepdims=True)+1e-6
        P[idx]-=(np.maximum(s,0)*w[idx]*.6)[:,None]*g
    d=(P-v);z=w[:,None]
    Q=P.copy()
    for _ in range(12):Q=Q+z*.5*(W@Q-Q);Q=Q-z*.52*(W@Q-Q)   # lissage sans retrait
    return Q,act,s0,np.linalg.norm(Q-v,axis=1)
if __name__=='__main__':
    u=np.load('/tmp/sq/volume.npz')['uh'];M=np.load('/tmp/ep/lisse.npz');R={}
    for c in('dx','sn'):
        for o in('femur','tibia'):
            n=f'{o}_{c}';v,t=M[n+'/v'],M[n+'/t'];lim=(-1e9,-1245+15) if 0 else None
            z=(v[:,2].min()-1,v[:,2].min()+48) if o=='femur' else (v[:,2].max()-30,v[:,2].max()+1)
            Q,a,s,d=retablir(u,v,t,(np.array([-1e4,-1e4,z[0]]),np.array([1e4,1e4,z[1]])));R[n]=Q
            print(n,'sommets corriges',a.sum(),'ecart median/max',np.median(s[a]).round(2),s[a].max().round(2),'deplacement max',d.max().round(2))
    np.savez('/tmp/men/os.npz',**{k:v.astype('f4') for k,v in R.items()})
