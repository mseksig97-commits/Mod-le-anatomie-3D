"""Cou et tête : limites des muscles par inondation depuis les repères, les deux côtés et tous les muscles ensemble pour qu'ils se bornent entre eux."""
import sys;sys.path[:0]=['/tmp/mus']
import numpy as np,glob,os
from scipy import ndimage as nd
from skimage.segmentation import watershed
from skimage.draw import line as ligne
from concurrent.futures import ThreadPoolExecutor
from seg import reech,os_masque
Zo=(392,680,120,440,1048,1322);x0,x1,y0,y1,z0,z1=Zo
# distance maximale au repère, en mm, et seuil du vert
MINCE=dict(OMO=1.2,FRO=.9,ORO=.9,OOR=1.3,PLA=.8,LLS=1.,ZMA=.9,DAO=1.,MEN=1.1,BUC=.9)   # demi-épaisseur minimale le long du trait, mm
CAP=dict(FRO=1.6,ORO=1.7,OOR=3.2,PLA=1.4,LLS=2.4,ZMA=2.4,DAO=2.6,MEN=2.6,RS=3,RM=2.4,RL=2.4,RI=4,TRA=3.2,RH=5,SSC=7,SPL=5.5,LC=3.6,RMA=5,RMI=5,OS=5,OI=7,TSP=8,LEV=8,MAS=8,PTL=8,PTM=8,BUC=2.6,LIN=20,GH=9,HG=3,MH=4,DA=7,DP=4.5,LCA=3.6,LCO=4,SA=6,SM=6,SCM=7.5,THY=2.3,IH=4,OMO=3,PHA=3.4,TEM=8)
SEU=dict(TEM=100,LIN=135,PHA=108,GH=112,LCA=100,BUC=112,HG=110,MH=112,DA=112,PTM=104)
def lire(f):
    G={}
    for l in open(f):
        l=l.split('#')[0].strip()
        if not l or l.startswith('zone'):continue
        n,r=l.split(':');G[n.strip()]={int(b.split()[0]):[np.array([list(map(float,q.split(','))) for q in s.split()]) for s in b.split(None,1)[1].split(';')] for b in r.split('|')}
    return G
def trace(G,L0,sh):
    q=np.zeros(sh,'i4')
    for n,K in G.items():
        i=L0.index(n)+1;ks=sorted(K)
        for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
            a=max(r for r in ks if r<=k);b=min(r for r in ks if r>=k);w=0 if a==b else (k-a)/(b-a);A,B=K[a],K[b]
            if len(A)==len(B):P=[reech(u,15)*(1-w)+reech(v,15)*w for u,v in zip(A,B)]
            elif len(A)==1 or len(B)==1:   # une ligne qui se divise : on interpole entre lignes entières
                u,v=np.concatenate(A),np.concatenate(B);P=[reech(u,15)*(1-w)+reech(v,15)*w] if w not in(0,1) else (A if w==0 else B)
            else:P=A if w<.5 else B
            for p in P:
                for u,v in zip(p[:-1],p[1:]):
                    yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));ok=(yy>=0)&(xx>=0)&(yy<sh[1])&(xx<sh[2]);yy,xx=yy[ok],xx[ok];l=q[k-z0,yy,xx]==0;q[k-z0,yy[l],xx[l]]=i
    return q
def segmente():
    G={}
    for f in('nuque','cou','temporal','face'):G.update(lire(f'/tmp/mus/g/{f}.txt'))
    L0=list(G);I=np.array(np.load('/tmp/mus/vt.npy',mmap_mode='r')[z0-1001:z1-1001,y0-30:y1-30,x0-130:x1-130]).astype('f4');Q=trace(G,L0,I.shape[:3])
    R,Gr,B=(nd.gaussian_filter(I[...,k],(.5,.7,.7)) for k in range(3));co=nd.gaussian_filter(I[...,1],(.3,.6,.6));C=co-nd.grey_opening(co,(1,7,7))+.12*co
    OS=[n for n in(os.path.basename(p)[4:-5] for p in glob.glob('/tmp/mus/rec_*.json')) if n.startswith(('vertebra_cerv','vertebra_thoracica_0','costa_01','costa_02','os_front','os_pari','os_occ','os_temp','os_sph','os_zyg','maxilla','mandib','os_hyo','clavicula','manub','os_pal'))];O=os_masque(OS,*Zo)
    # seuil propre à chaque muscle : à mi-chemin entre sa teinte aux repères et la graisse
    med=lambda m:float(np.percentile(Gr[m&~O],45));SE={}
    for i,n in enumerate(L0):SE[n]=float(np.clip(.57*med(Q==i+1)+.43*118,62,SEU.get(n.split('_')[0],96)))+dict(LIN=22,GH=14).get(n.split('_')[0],0)
    print({k:round(v) for k,v in SE.items()})
    S=np.zeros(Q.shape,'f4')
    for i,n in enumerate(L0):
        b=n.split('_')[0];m=Q==i+1;s=nd.find_objects(m.astype('i1'))[0];c=CAP[b];s=tuple(slice(max(0,a.start-(0 if j==0 else 34)),a.stop+(0 if j==0 else 34)) for j,a in enumerate(s))
        for k in range(s[0].start,s[0].stop):
            d=nd.distance_transform_edt(~m[k][s[1:]])*.66<c if m[k].any() else np.zeros(m[k][s[1:]].shape,bool);t=S[k][s[1:]];t[d]=np.maximum(t[d],SE[n])
    sang=(R<34)&(Gr<30)          # lumière des vaisseaux et sang noir
    sc=np.isin(Q,[L0.index('SCM_d')+1,L0.index('SCM_s')+1]);sc=np.stack([nd.distance_transform_edt(~u)*.66<4.5 if u.any() else u for u in sc]);sang&=~sc
    M=(Gr<S)&(R>B*1.12)&~O&~sang;M=nd.binary_opening(M,np.ones((1,2,2)));mk=np.where(M,Q,0)
    # muscles voisins déjà faits : trapèze, rhomboïdes
    for c in('dx','sn'):
        A=np.load(f'/tmp/mus/l_tr{c}.npz');W=A['W'];N=list(A['noms']);z=list(map(int,A['zone']));a=[max(z[0],x0),min(z[1],x1),max(z[2],y0),min(z[3],y1),max(z[4],z0),min(z[5],z1)];sl=(slice(a[4]-z0,a[5]-z0),slice(a[2]-y0,a[3]-y0),slice(a[0]-x0,a[1]-x0));T=W[a[4]-z[4]:a[5]-z[4],a[2]-z[2]:a[3]-z[2],a[0]-z[0]:a[1]-z[0]]
        X=np.isin(T,[N.index(g)+1 for g in('TRA','RH') if g in N]);X&=(np.arange(a[4],a[5])>=1235)[:,None,None];M[sl]&=~(X&(Q[sl]==0));mk[sl][X&(Q[sl]==0)]=0
    W=watershed(C,mk,mask=M);V=np.zeros_like(W,'u1');e=(1,.66,.66);bb=nd.find_objects(W)
    def un(i):
        n=L0[i-1];b=n.split('_')[0];s=tuple(slice(max(0,q.start-1),q.stop+1) for q in bb[i-1]);m=W[s]==i;q=Q[s]==i;o=np.zeros(m.shape,bool)
        for k in range(len(m)):
            if q[k].any() and m[k].any():o[k]=m[k]&(nd.distance_transform_edt(~q[k])*.66<CAP[b])
            if b in MINCE and q[k].any():o[k]|=(nd.distance_transform_edt(~q[k])*.66<MINCE[b])&((W[s][k]==0)|m[k])
        o=np.pad(o,4);o=nd.binary_closing(o,iterations=1);r=.9 if CAP[b]>=5 else .3 if b in MINCE else .5;g=nd.distance_transform_edt(o,sampling=e)>r;o&=nd.distance_transform_edt(~g,sampling=e)<r+.35;L,_=nd.label(o,np.ones((3,3,3)));t=np.bincount(L.ravel());t[0]=0;o=(t>max(150,.08*t.max()))[L];f=np.stack([nd.binary_fill_holes(u) for u in o]);o=f[4:-4,4:-4,4:-4];return i,n,s,o
    with ThreadPoolExecutor(4) as E:
        for i,n,s,o in E.map(un,range(1,len(L0)+1)):
            V[s][o&(V[s]==0)&~O[s]]=i;k=np.where(o.any((1,2)))[0]+s[0].start+z0;print(n,'%.1f'%(o.sum()*.4356/1000),k[0],k[-1],end=' ; ')
    for n,(kk,a,b) in dict(OOR=((1186,1188),494,560),ORO_d=((1123,1127),466,500),ORO_s=((1123,1127),558,592)).items():
        for k in range(*kk):
            u=V[k-z0,:,a-x0:b-x0];u[u==L0.index(n)+1]=0
    np.savez_compressed('/tmp/mus/n_cou.npz',W=V,noms=L0,zone=Zo,Q=Q.astype('u1'))
if __name__=='__main__':segmente()
