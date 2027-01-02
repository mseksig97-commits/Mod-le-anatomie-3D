# coupes radiales : angle 0 = +x (gauche du sujet), 90 = +y image (avant)
import numpy as np,sys
from PIL import Image,ImageDraw
from scipy.ndimage import map_coordinates as mc
V=np.load('/tmp/men/v.npy');C={'dl':(163,190),'dm':(275,242),'sm':(573,295),'sl':(692,240)}
R=80;Z0,Z1=40,95
def coupe(c,a,s=6):
    cx,cy=C[c];r=np.arange(0,R,1/s);z=np.arange(Z0,Z1,1/s);a=np.radians(a)
    zz,rr=np.meshgrid(z,r,indexing='ij');return np.stack([mc(V[...,k],[zz,cy+rr*np.sin(a),cx+rr*np.cos(a)],order=1) for k in range(3)],-1).astype('uint8')
def cell(c,a,s=6,traits=()):
    im=Image.fromarray(coupe(c,a,s));D=ImageDraw.Draw(im);D.text((3,3),f'{c} {a}',fill='yellow')
    for t in range(0,R,10):D.line([t*s,0,t*s,6 if t%50 else 12],fill='cyan');D.text((t*s+2,8),str(t),fill='cyan')
    for t in range(Z0,Z1,5):D.line([0,(t-Z0)*s,6,(t-Z0)*s],fill='cyan');D.text((8,(t-Z0)*s-5),str(t),fill='cyan')
    for P in traits:D.line([((p[0])*s,(p[1]-Z0)*s) for p in P],fill=(0,255,0),width=1)
    return im
if __name__=='__main__':
    c=sys.argv[1];A=list(map(int,sys.argv[2].split(',')));I=[cell(c,a) for a in A];w,h=I[0].size
    W=Image.new('RGB',(4*w,-(-len(I)//4)*h))
    for i,x in enumerate(I):W.paste(x,(i%4*w,i//4*h))
    W.save(sys.argv[3])
