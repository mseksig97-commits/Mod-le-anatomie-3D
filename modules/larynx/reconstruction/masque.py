"""Distances signées des bandes, interpolées entre coupes -> maillage en pixels (x,y,k)."""
import sys;sys.path.insert(0,'/tmp/lx')
import numpy as np
from contours import C
from skimage.measure import marching_cubes
from scipy.ndimage import gaussian_filter,gaussian_filter1d
S=2 # points par pixel
def sd2(B,X,Y):
    D=np.full(X.shape,1e3)
    for b in B:
        for (x0,y0,w0),(x1,y1,w1) in zip(b,b[1:]):
            dx,dy=x1-x0,y1-y0;t=np.clip(((X-x0)*dx+(Y-y0)*dy)/max(dx*dx+dy*dy,1e-9),0,1);D=np.minimum(D,np.hypot(X-x0-t*dx,Y-y0-t*dy)-(w0+t*(w1-w0)))
    return D
LAMES={'cartilago_epiglottica':3.5,'cartilago_arytenoidea_dx':1.6,'cartilago_arytenoidea_sn':1.6,'cartilago_corniculata_dx':1.5,'cartilago_corniculata_sn':1.5,'cartilago_cuneiformis_dx':2.,'cartilago_cuneiformis_sn':2.}
def bandes(n,kk):
    """bande unique par coupe : 25 points par longueur d'arc, lissés d'une coupe à l'autre"""
    c=C[n];K=sorted(c);Q=[]
    for k in K:
        b=np.array(c[k][0],float);l=np.r_[0,np.cumsum(np.hypot(*np.diff(b[:,:2],axis=0).T)+1e-6)];u=np.linspace(0,l[-1],25);Q.append(np.stack([np.interp(u,l,b[:,j]) for j in range(3)],1))
    Q=np.array(Q).reshape(len(K),-1);R=np.stack([np.interp(kk,K,Q[:,j]) for j in range(Q.shape[1])],1);return gaussian_filter1d(R,LAMES[n]*S,axis=0,mode='nearest').reshape(-1,25,3)
def champ(n):
    c=C[n];K=sorted(c);P=np.array([p for k in K for b in c[k] for p in b]);x=np.arange(P[:,0].min()-10,P[:,0].max()+10,1/S);y=np.arange(P[:,1].min()-10,P[:,1].max()+10,1/S)
    Y,X=np.meshgrid(y,x,indexing='ij');Q=[sd2(c[k],X,Y) for k in K];kk=np.arange(K[0]-4,K[-1]+4.01,1/S);V=[]
    if n in LAMES:
        Bk=bandes(n,np.clip(kk,K[0],K[-1]));V=[np.sqrt(np.maximum(sd2([[tuple(p) for p in b]],X,Y)+2,0)**2+max(K[0]-k,k-K[-1],0)**2*2)-2 if not K[0]<=k<=K[-1] else sd2([[tuple(p) for p in b]],X,Y) for k,b in zip(kk,Bk)]
    for k in ([] if n in LAMES else kk):
        if k<=K[0]:V.append(np.sqrt(np.maximum(Q[0]+2,0)**2+(K[0]-k)**2*2)-2)
        elif k>=K[-1]:V.append(np.sqrt(np.maximum(Q[-1]+2,0)**2+(K[-1]-k)**2*2)-2)
        else:i=np.searchsorted(K,k)-1;t=(k-K[i])/(K[i+1]-K[i]);V.append(Q[i]*(1-t)+Q[i+1]*t)
    V=np.array(V)-(.8 if n.startswith(('cartilago_thyr','cartilago_cric')) else .4) # bord externe du cortex
    return gaussian_filter(V,(1.,.8,.8) if n in LAMES else (3.,1,1) if 'cric' in n else (2.4,.8,.8)),x,y,kk
def maille(n):
    V,x,y,k=champ(n);v,f,_,_=marching_cubes(V,0);return np.stack([x[0]+v[:,2]/S,y[0]+v[:,1]/S,k[0]+v[:,0]/S],1),f[:,::-1]
if __name__=='__main__':
    from PIL import Image,ImageDraw
    from skimage.measure import find_contours
    from scipy.ndimage import label
    W=np.load('/tmp/lx/w.npy',mmap_mode='r');F={n:champ(n) for n in C}
    for n in C:l,m=label(F[n][0]<0);print(n,'composantes',np.bincount(l.ravel())[1:],'vol mm3',round((F[n][0]<0).sum()/8*.33*.33/3*1))
    I=[];s=5
    for k in map(int,sys.argv[1].split(',')):
        m=Image.fromarray(W[k,95:215,115:250]).resize((135*s,120*s),3).point(lambda v:min(255,int(v*1.5)));d=ImageDraw.Draw(m);d.text((5,5),f'k{k}',fill='yellow')
        for j,(n,(V,x,y,kk)) in enumerate(F.items()):
            if not kk[0]<=k<=kk[-1]:continue
            for c in find_contours(V[int(round((k-kk[0])*S))],0):d.line([((x[0]+q/S-115+.5)*s,(y[0]+p/S-95+.5)*s) for p,q in c],fill=['#0f0','#0ff','#f0f','#08f','#08f','#ff0','#ff0','#fff','#fff','#f80'][j],width=2)
        I.append(m)
    w,h=I[0].size;R=Image.new('RGB',(3*w,-(-len(I)//3)*h))
    for i,m in enumerate(I):R.paste(m,(i%3*w,i//3*h))
    R.save(sys.argv[2])
