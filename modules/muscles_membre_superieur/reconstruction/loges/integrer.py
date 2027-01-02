"""Pose la coiffe neuve dans finis.npz, avec teinte du tendon et sens des fibres, puis écarte les voisins qui la traversent."""
import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np
from scipy.spatial import cKDTree as K
from scipy.ndimage import gaussian_filter,map_coordinates
from coiffe import sc,T,dehors,sg,O
from muscles import M
F=dict(np.load('/tmp/mu/finis_avant_coiffe.npz'));R=np.load('coiffe.npz');C=[]
for n,m in M.items():
    k=f'musculus_{n}_dx';v,t,X=R[k+'/v'],R[k+'/t'].astype('i4'),R[k+'/X'];nu,nv=X.shape[:2];C.append((v,t))
    u=np.repeat(np.linspace(0,1,nu)[:,None],nv,1)
    D,i=K(X.reshape(-1,3)).query(v,k=8);w=1/np.maximum(D,.5);w/=w.sum(1,keepdims=True);r=int(.35*nu);Nn=R[k+'/N'];hx=((v[:,None]-X.reshape(-1,3)[i])*Nn.reshape(-1,3)[i]).sum(2)
    p=((np.repeat(X[r][None],nu,0).reshape(-1,3)[i]+hx[...,None]*Nn[r].mean(0))*w[...,None]).sum(1)          # coordonnée constante le long d'une fibre : les stries suivent les fibres
    q=(u.ravel()[i]*w).sum(1);vv=np.repeat(np.linspace(-1,1,nv)[None],nu,0).ravel()[i[:,0]];deb={'teres_minor':.72}.get(n,.70)
    tt=sg(q+.05*(1-vv**2),deb,deb+.12)                                      # le tendon remonte un peu plus haut au milieu du ventre
    F[k+'/v'],F[k+'/t'],F[k+'/T'],F[k+'/p']=v.astype('f4'),t,tt.astype('f4'),p.astype('f4')
G2=np.load('groupe2.npz');n2={x.split('/')[0] for x in G2.files}
for x in G2.files:
    if not x.startswith('aponeurosis'):F[x]=G2[x].astype('i4' if x.endswith('/t') else 'f4')
for f in('autres_m','autres_page_m'):                                    # l'aponévrose commune du triceps est une pièce à part, comme la ligne blanche
    z=dict(np.load(f'/tmp/mu/{f}.npz'))
    for x in G2.files:
        if x.startswith('aponeurosis'):
            y=x.replace('_dx/','_sn/');v=G2[x];z[x]=v.astype('i4' if x.endswith('/t') else 'f4');z[y]=v[:,::-1].astype('i4').copy() if x.endswith('/t') else (v*[-1,1,1]).astype('f4')
    np.savez(f'/tmp/mu/{f}.npz',**z)
C+=[(G2[k+'/v'],G2[k+'/t'].astype('i4')) for k in sorted(n2)]
neufs={f'musculus_{n}_dx' for n in M}|n2
lo,hi=np.min([v.min(0) for v,_ in C],0)-20,np.max([v.max(0) for v,_ in C],0)+20;pas=2.
g=np.stack(np.meshgrid(*[np.arange(a,b,pas) for a,b in zip(lo,hi)],indexing='ij'),-1);S=np.minimum.reduce([dehors(v,t,g) for v,t in C]);S1=S.copy();OSS=np.minimum.reduce([dehors(O[f'{b}/v'],O[f'{b}/t'],g) for b in['scapula_dx','humerus_dx','clavicula_dx','radius_dx','ulna_dx']+[f'costa_0{i}_dx' for i in range(1,8)]]);S=np.minimum(S,OSS+.4);GS=np.stack(np.gradient(S,pas),-1)
L=lambda A,p:map_coordinates(A,((p-lo)/pas).T,order=1,mode='nearest')
for k in[k[:-2] for k in F if k.endswith('_dx/v') and k[:-2] not in neufs]:
    v=F[k+'/v'].astype(float);b=((v>lo+2)&(v<hi-2)).all(1)
    if b.sum()<20 or not (L(S1,v[b])<.5).any():continue            # un muscle qui ne touche pas la nouvelle couche ne bouge pas
    v0=v.copy();fait=0
    for _ in range(40):
        s=np.full(len(v),50.);s[b]=L(S,v[b]);m=s<.5
        if not m.any():break
        G=np.stack([L(GS[...,i],v[m]) for i in range(3)],1);G/=np.maximum(np.linalg.norm(G,axis=1,keepdims=True),1e-6);dep=(np.minimum(.5-s[m],1.5))[:,None]*G;fait+=1
        if m.sum()<4:break
        J=np.round((v[m]-lo)/pas).astype(int);j0=np.maximum(J.min(0)-9,0);j1=np.minimum(J.max(0)+10,g.shape[:3]);lb=lo+j0*pas;j=tuple((J-j0).T);bb=((v>lb+.1)&(v<lb+(j1-j0-1)*pas-.1)).all(1)
        N=np.zeros(j1-j0);Q=np.zeros((*(j1-j0),3));np.add.at(N,j,1);np.add.at(Q,j,dep)       # déplacement étalé autour : le voisin se décale sans se froisser
        N1=gaussian_filter(N,2.5);A=np.stack([gaussian_filter(Q[...,i],2.5) for i in range(3)],-1)/np.maximum(N1,1e-4)[...,None];A*=np.clip(N1/max(np.percentile(N1[N>0],30),1e-6),0,1)[...,None]
        v[bb]+=np.stack([map_coordinates(A[...,i],((v[bb]-lb)/pas).T,order=1,mode='constant') for i in range(3)],1)
    e=np.linalg.norm(v-v0,axis=1)
    if e.max()>.2:
        s[b]=L(S,v[b]);F[k+'/v']=v.astype('f4');print(k,'déplacé au plus',round(e.max(),1),'mm ;',fait,'passes ; reste',round(max(0,-L(S1,v[b]).min()),1),'; dans un os',round(max(0,-L(OSS,v[b]).min()),1))
AV=np.load('avantbras.npz')                                           # avant-bras : avantbras.py, après les muscles du bras
for x in AV.files:F[x]=AV[x].astype('i4' if x.endswith('/t') else 'f4')
np.savez('/tmp/mu/finis.npz',**F)
