"""lire.py sortie x0 x1 y0 y1 g colonnes coupes [labels.npz] : coupes, os recalés (vert), points de repère tous les 20 pixels, contours éventuels."""
import sys,os;sys.path.insert(1,'/tmp/mus')
import numpy as np
from PIL import Image,ImageDraw
from ovl import transf,segs
from skimage.measure import find_contours
a=sys.argv;x0,x1,y0,y1=map(int,a[2:6]);g=float(a[6]);nc=int(a[7]);K=[int(k) for k in a[8].split(',')]
V1=np.load('/tmp/mus/vt.npy',mmap_mode='r');V2=np.load('/tmp/mus/vj.npy',mmap_mode='r');
def cp(k):
    A=np.zeros((570,1024,3),'u1')
    if k<=1760:A[30:440,130:890]=V1[k-1001]
    else:A[30:430,200:840]=V2[k-1480]
    return A[y0:y1,x0:x1]
Z=np.load('/tmp/ep/lisse.npz');w,h=int((x1-x0)*g),int((y1-y0)*g);O=Image.new('RGB',(nc*w,-(-len(K)//nc)*h));D=ImageDraw.Draw(O)
B=[(transf(n,Z[n+'/v'].astype(float)),Z[n+'/t']) for n in (k[:-2] for k in Z.files if k.endswith('/v')) if n.startswith(('os_','vertebra','costa','corpus','manub','scapula')) and os.path.exists(f'/tmp/mus/rec_{n}.json')]
L=[np.load(p) for p in a[9:]];C=['#0f0','#ff0','#0ff','#f0f','#fff','#fa0','#08f','#8f8','#f88','#88f','#f00']
for i,k in enumerate(K):
    X,Y=i%nc*w,i//nc*h;im=np.clip((cp(k).astype(float)-12)/150,0,1)**.65*255;O.paste(Image.fromarray(im.astype('u1')).resize((w,h),3),(X,Y))
    for v,t in B:
        if v[:,2].min()<963-k<v[:,2].max():
            for q in segs(v,t,963-k):
                p=[(X+((1024+x/.33)/2-.25-x0)*g,Y+((568-y/.33)/2-.25-y0)*g) for x,y in q]
                if all(X<=c<X+w and Y<=d<Y+h for c,d in p):D.line(p,fill=(0,255,0))
    for A in L:
        z=A['zone'];W=A['W'] if 'W' in A else A['E']
        if not z[4]<=k<z[5]:continue
        S=np.zeros((y1-y0,x1-x0),'i4');ya,yb,xa,xb=max(y0,z[2]),min(y1,z[3]),max(x0,z[0]),min(x1,z[1]);S[ya-y0:yb-y0,xa-x0:xb-x0]=W[k-z[4],ya-z[2]:yb-z[2],xa-z[0]:xb-z[0]]
        for l in np.unique(S)[1:]:
            for c in find_contours(np.pad(S==l,1).astype(float),.5):
                if len(c)>8:D.line([(X+(q-.5)*g,Y+(p-.5)*g) for p,q in c],fill=C[l%11])
            yy,xx=np.nonzero(S==l);j=((yy-yy.mean())**2+(xx-xx.mean())**2).argmin();D.text((X+xx[j]*g-8,Y+yy[j]*g-5),str(A['noms'][l-1]),fill=C[l%11],stroke_width=1,stroke_fill='black')
    for x in range(-(-x0//20)*20,x1,20):
        D.text((X+(x-x0)*g-8,Y),str(x),fill='cyan')
        for y in range(-(-y0//20)*20,y1,20):
            p=(X+(x-x0)*g,Y+(y-y0)*g);D.rectangle([p[0]-1,p[1]-1,p[0],p[1]],fill='cyan')
    for y in range(-(-y0//20)*20,y1,20):D.text((X,Y+(y-y0)*g-5),str(y),fill='cyan')
    D.text((X+w-34,Y+h-13),str(k),fill='yellow')
O.save(a[1]);print(O.size)
