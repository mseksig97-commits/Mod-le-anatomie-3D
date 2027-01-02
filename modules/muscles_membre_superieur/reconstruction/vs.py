"""vs.py labels.npz x0 x1 y0 y1 coupes sortie ech col : contours des étiquettes"""
import sys,subprocess,numpy as np,colorsys
from PIL import Image,ImageDraw
from skimage.segmentation import find_boundaries
A=np.load(sys.argv[1]);W=A['W'];N=list(A['noms']);X0,X1,Y0,Y1,Z0,Z1=A['zone'];a=sys.argv[2:]
x0,x1,y0,y1=map(int,a[:4]);K=[int(k) for k in a[4].split(',')];e=float(a[6]);nc=int(a[7]);subprocess.run([sys.executable,'/tmp/mus/voir.py']+a[:8])
I=np.asarray(Image.open(a[5])).copy();w,h=int((x1-x0)*e),int((y1-y0)*e);C=[tuple(int(255*c) for c in colorsys.hsv_to_rgb(i*.381%1,1,1)) for i in range(len(N))];tx=[]
for i,k in enumerate(K):
    yy=((np.arange(h)+.5)/e+y0-Y0).astype(int);xx=((np.arange(w)+.5)/e+x0-X0).astype(int);ok=(yy>=0)&(yy<W.shape[1]);okx=(xx>=0)&(xx<W.shape[2])
    L=np.zeros((h,w),int);L[np.ix_(ok,okx)]=W[k-Z0][np.ix_(yy[ok],xx[okx])];B=find_boundaries(L,mode='inner');T=I[i//nc*h:i//nc*h+h,i%nc*w:i%nc*w+w]
    for j in np.unique(L):
        if j:
            T[B&(L==j)]=C[j-1];p=np.argwhere(L==j);c=p[np.argmin(((p-p.mean(0))**2).sum(1))];
            if len(p)>250:tx.append((i%nc*w+c[1]-8,i//nc*h+c[0]-5,N[j-1],C[j-1]))
im=Image.fromarray(I);D=ImageDraw.Draw(im)
for x,y,n,c in tx:D.text((x,y),n,fill='white')
im.save(a[5])
