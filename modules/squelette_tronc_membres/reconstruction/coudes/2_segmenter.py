import sys;sys.path.insert(0,'/tmp')
import numpy as np
from scipy import ndimage as nd
from skimage.segmentation import watershed
from skimage.morphology import disk
from seedc import S
c,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]);f={'g':'gauche','d':'droite'}[c];X0=50 if c=='g' else 165;Y0=190;Y1=570;W=195
V=np.load(f'/tmp/cryo/{f}_img.npy',mmap_mode='r')
A=np.asarray(V[a:b,Y0:Y1,X0:X0+W]).astype(np.float32);A=np.stack([nd.gaussian_filter(A[...,k],.8) for k in range(3)],-1);R,G,B=(A[...,k] for k in range(3))
def piste(p):
    k=sorted(p);r=range(k[0],k[-1]+1);return r,np.interp(r,k,[p[i][0] for i in k]),np.interp(r,k,[p[i][1] for i in k])
g=sum(nd.gaussian_gradient_magnitude(A[...,k],.7) for k in(1,2))
M=np.zeros(R.shape,np.int16);H=np.zeros(R.shape,np.int16);ger=np.zeros(R.shape,bool)
for n,o in((1,'H'),(2,'U'),(3,'R'),(9,'F')):
    for p in S[c][o]:
        for i,x,y in zip(*piste(p)):
            y_,x_=int(round(y))-Y0,int(round(x))-X0
            if a<=i<b and 3<=y_<Y1-Y0-3 and 3<=x_<W-3:
                H[i-a,y_-2:y_+3,x_-2:x_+3]=n
                if n<9:ger[i-a,y_,x_]=True
mou=(R<115)&(G<62)|(B<.38*R)&(G>.6*R)&(B<75)|(B>R+15)
mou=nd.binary_opening(mou)
d=np.stack([nd.distance_transform_edt(~s) if s.any() else np.full(s.shape,99.) for s in ger])
creme=(R>192)&(G>150)&(B>100)&(G<.93*R)&(d<48)
co=nd.binary_erosion(creme,iterations=4);l,k=nd.label(co)
vote=np.zeros((k+1,4),int)
for n in(1,2,3):vote[:,n]=np.bincount(l[H==n],minlength=k+1)
vote[0]=0;w=vote.argmax(1);w[vote.max(1)==0]=0
print(c,a,'noyaux partages',[(int(j),vote[j].tolist()) for j in np.flatnonzero((vote>0).sum(1)>1)])
M[:]=w[l]
D=disk(3)
lim={'g':{1:lambda i:i<340,2:lambda i:i>530,3:lambda i:i>466},'d':{1:lambda i:i<276,2:lambda i:i>480,3:lambda i:i>412}}[c]
for i in range(a,b):
    for n in(1,2,3):
        if not lim[n](i) or not (H[i-a]==n).any():continue
        for s_ in(115,130,145):
            cl=nd.binary_opening(G[i-a]>s_,D);l2,_=nd.label(nd.binary_fill_holes(cl));s=np.unique(l2[H[i-a]==n]);s=s[s>0]
            if not len(s):break
            m=np.isin(l2,s)
            if m.sum()<(6000 if n==1 else 3500) and not (H[i-a][m]%10*(H[i-a][m]!=n)).any():
                M[i-a][nd.binary_erosion(m,iterations=2)]=n;break
for i in range(b-a):
    l2,k2=nd.label(mou[i]);t2=np.bincount(l2.ravel());pet=t2<250;pet[0]=False;mou[i]&=~pet[l2]
M[H>0]=H[H>0];M[(mou|(d>62))&(M==0)&~nd.binary_dilation(M>0,iterations=2)]=9
L=watershed(g,M);L[L==9]=0;out=np.zeros(L.shape,np.uint8)
for n in(1,2,3):
    m=nd.gaussian_filter((L==n).astype(np.float32),1.2)>.5
    m=nd.binary_opening(m,iterations=3);m=np.stack([nd.binary_fill_holes(s) for s in m]);l,k=nd.label(m)
    if k>1:
        t=np.bincount(l.ravel());t[0]=0;m=np.isin(l,np.flatnonzero(t>.05*t.max()))
    out[m]=n
np.savez_compressed(f'/tmp/cryo/s_{c}_{a}.npz',s=out,o=(a,Y0,X0))
print(c,a,[int((out==n).sum()*.333**3) for n in(1,2,3)])
