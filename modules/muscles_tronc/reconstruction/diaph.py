"""Diaphragme : paroi mince autour du volume lu sous lui, coupée à la ligne d'insertion ; piliers ; orifices. Sortie n_dia.npz."""
import numpy as np
from scipy import ndimage as nd
from scipy.interpolate import PchipInterpolator
from skimage.draw import polygon
from skimage.draw import line
x0,x1,y0,y1,z0,z1=320,750,100,385,1425,1640;S=(z1-z0,y1-y0,x1-x0);U={};P={'PD':{},'PS':{}}
for l in open('/tmp/mus/g/diaphragme.txt'):
    if l[0]=='#':continue
    q=l.split();k=int(q[1]);v=q[2:]
    if q[0]=='U':U.setdefault(k,[]).append(np.array([[float(c) for c in a.split(',')] for a in v]))
    else:P[q[0]][k]=(np.array([[float(c) for c in a.split(',')] for a in v[:-1]]),float(v[-1]))
def lisse(p):
    # courbe fermée régulière par les points lus
    t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.vstack([p,p[:1]]),axis=0),axis=1))];from scipy.interpolate import CubicSpline
    c=CubicSpline(t,np.vstack([p,p[:1]]),bc_type='periodic');return c(np.linspace(0,t[-1],600))
def sd(m):return (nd.distance_transform_edt(m)-nd.distance_transform_edt(~m))*.66
K=sorted(U);D=[]
for k in K:
    m=np.zeros(S[1:],bool)
    for p in U[k]:q=lisse(p);r,c=polygon(q[:,1]-y0,q[:,0]-x0,S[1:]);m[r,c]=1
    D.append(sd(m))
# au-dessus de la première coupe : la coupole se ferme en 4 mm
K=[K[0]-4]+K;D=[D[0]-D[0].max()-.4]+D
F=PchipInterpolator(K,np.stack(D),axis=0)(np.arange(z0,z1)).astype('f4')
F=nd.gaussian_filter(F,(2.2,1.2,1.2))
e3=(1,.66,.66);DD=np.where(F>0,nd.distance_transform_edt(F>0,sampling=e3)-.4,.4-nd.distance_transform_edt(F<=0,sampling=e3))
zz=np.arange(z0,z1)[:,None,None];yy=np.arange(y0,y1)[None,:,None];xx=np.arange(x0,x1)[None,None,:]
# ligne d'insertion : point de la paroi vu du centre (540,240) -> coupe la plus basse
I=[(540,335,1482),(500,342,1500),(470,342,1522),(430,342,1545),(395,330,1560),(370,315,1575),(350,285,1592),(348,240,1610),(355,190,1612),(385,160,1605),(440,140,1596),(480,150,1592),(500,185,1600),(580,185,1600),(600,150,1592),(650,137,1596),(700,165,1605),(728,210,1605),(728,250,1595),(715,300,1578),(690,330,1560),(655,340,1545),(610,348,1525),(575,345,1500)]
a=np.array([np.arctan2(b-240,c-540) for c,b,_ in I]);z=np.array([q[2] for q in I],float);o=a.argsort();a,z=a[o],z[o];a=np.r_[a[-3:]-2*np.pi,a,a[:3]+2*np.pi];z=np.r_[z[-3:],z,z[:3]]
an=np.arctan2(yy[0]-240,xx[0]-540);zc=nd.gaussian_filter(PchipInterpolator(a,z)(an),1.)
# près des piliers la paroi s'arrête et les piliers prennent la suite
pil=(xx[0]>517)&(xx[0]<576)&(yy[0]>190)&(yy[0]<240)
zc=np.where(pil,1570,zc)
ep=1.4;m=(np.abs(DD)<ep)&(zz<zc[None])
for n,q in P.items():
    k=sorted(q);T=np.linspace(0,1,40)
    def ech(p):t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];return np.c_[np.interp(T*t[-1],t,p[:,0]),np.interp(T*t[-1],t,p[:,1])]
    L=PchipInterpolator(k,np.stack([ech(q[i][0]) for i in k]))(np.arange(k[0],k[-1]+1));R=PchipInterpolator(k,[q[i][1] for i in k])(np.arange(k[0],k[-1]+1))
    for j,kk in enumerate(range(k[0],k[-1]+1)):
        s=np.ones(S[1:],bool);i=np.round(L[j]).astype(int)
        for u,w in zip(i[:-1],i[1:]):r,c=line(u[1]-y0,u[0]-x0,w[1]-y0,w[0]-x0);s[r,c]=0
        m[kk-z0]|=nd.distance_transform_edt(s)*.66<R[j]
# orifices : veine cave (coupe ~1470), œsophage (~1493)
cave=((xx-526)/19)**2+((yy-211)/18)**2<1;m&=~(cave&(zz>1458)&(zz<1482))
oeso=((xx-566)/13)**2+((yy-213)/11)**2<1;m&=~(oeso&(zz>1478)&(zz<1512))
L,_=nd.label(m);t=np.bincount(L.ravel());t[0]=0;print('morceaux',np.sort(t)[::-1][:5]);m=L==t.argmax()
# centre tendineux : trois folioles choisies, au sommet
f=[(568,262,62,38),(462,226,52,46),(650,206,46,33)];ten=np.zeros(S[1:],bool)
for c,b,r,s in f:ten|=((xx[0]-c)/r)**2+((yy[0]-b)/s)**2<1
ten=nd.binary_closing(np.pad(ten,30),nd.generate_binary_structure(2,1),iterations=22)[30:-30,30:-30];haut=np.full(S[1:],9999);
for k in range(z1-1,z0-1,-1):haut[(F[k-z0]>-1)]=k
ct=m&ten[None]&(zz<haut[None]+22)&(zz<1500)
W=np.where(ct,2,np.where(m,1,0)).astype('u1')
for i,n in enumerate(('DIA','CT')):print(n,'%.1f cm3'%((W==i+1).sum()*.4356/1000))
np.savez_compressed('/tmp/mus/n_dia.npz',W=W,noms=['DIA','CT'],zone=[x0,x1,y0,y1,z0,z1])
