"""ovl_w.py sortie labels.npz x0 x1 y0 y1 g colonnes coupes : contours des étiquettes et initiales"""
import sys,numpy as np
from PIL import Image,ImageDraw
from skimage.measure import find_contours
a=sys.argv;A=np.load(a[2]);W=A['W'];z=A['zone'];N=A['noms'];x0,x1,y0,y1=map(int,a[3:7]);g=float(a[7]);nc=int(a[8]);K=[int(x) for x in a[9].split(',')]
V=np.load('/tmp/mus/vt.npy',mmap_mode='r');w,h=int((x1-x0)*g),int((y1-y0)*g);O=Image.new('RGB',(nc*w,-(-len(K)//nc)*h));D=ImageDraw.Draw(O);C=['#0f0','#ff0','#0ff','#f0f','#fff','#fa0','#08f','#8f8','#f88','#88f']
for i,k in enumerate(K):
    X,Y=i%nc*w,i//nc*h;im=np.clip((V[k-1001,y0-30:y1-30,x0-130:x1-130].astype(float)-15)/115,0,1)**.7*255;O.paste(Image.fromarray(im.astype('u1')).resize((w,h),3),(X,Y))
    if z[4]<=k<z[5]:
        S=np.zeros((y1-y0,x1-x0),'i4');ya,yb,xa,xb=max(y0,z[2]),min(y1,z[3]),max(x0,z[0]),min(x1,z[1]);S[ya-y0:yb-y0,xa-x0:xb-x0]=W[k-z[4],ya-z[2]:yb-z[2],xa-z[0]:xb-z[0]]
        for l in np.unique(S)[1:]:
            m=np.pad(S==l,1)
            for c in find_contours(m.astype(float),.5):
                if len(c)>8:D.line([(X+(q-1+.5)*g,Y+(p-1+.5)*g) for p,q in c],fill=C[l%10])
            yy,xx=np.nonzero(S==l);j=((yy-yy.mean())**2+(xx-xx.mean())**2).argmin();D.text((X+xx[j]*g-8,Y+yy[j]*g-5),str(N[l-1]),fill=C[l%10])
    for x in range(-(-x0//20)*20,x1,20):D.text((X+(x-x0)*g,Y),str(x),fill='cyan')
    for y in range(-(-y0//20)*20,y1,20):D.text((X,Y+(y-y0)*g-5),str(y),fill='cyan')
    D.text((X+w-34,Y+h-13),str(k),fill='yellow')
O.save(a[1])
