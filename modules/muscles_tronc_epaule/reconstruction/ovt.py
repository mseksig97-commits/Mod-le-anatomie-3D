"""ovt.py sortie x0 x1 y0 y1 grossissement colonnes coupes(,) [dx,dy,dz] : coupes contrastées et os recalés (rec_*.json) ou décalés (rouge)"""
import sys,os,numpy as np
from PIL import Image,ImageDraw
from ovl import transf,segs
def main(o,x0,x1,y0,y1,g,nc,K,t0=None,G=None,pas=20):
    V=np.load('/tmp/mus/vt.npy',mmap_mode='r');Z=np.load('/tmp/ep/lisse.npz');w,h=int((x1-x0)*g),int((y1-y0)*g);W=Image.new('RGB',(nc*w,-(-len(K)//nc)*h));D=ImageDraw.Draw(W)
    for i,k in enumerate(K):
        a=np.clip((V[k-1001,y0-30:y1-30,x0-130:x1-130].astype(float)-15)/115,0,1)**.7*255;W.paste(Image.fromarray(a.astype('u1')).resize((w,h),3),(i%nc*w,i//nc*h))
    B=[] 
    for n in (k[:-2] for k in Z.files if k.endswith('/v')):
        if n.startswith(('dens','phal','os_meta','femur','tibia','fib')):continue
        v=Z[n+'/v'].astype(float);r=os.path.exists(f'/tmp/mus/rec_{n}.json')
        if r:v=transf(n,v)
        elif t0 is not None:v=v+t0
        else:continue
        B.append((v,Z[n+'/t'],(0,255,0) if r else (255,60,60)))
    for i,k in enumerate(K):
        X,Y=i%nc*w,i//nc*h;f=lambda x,y:(X+((1024+x/.33)/2-.25-x0)*g,Y+((568-y/.33)/2-.25-y0)*g)
        for v,t,c in B:
            if v[:,2].min()<963-k<v[:,2].max():
                for q in segs(v,t,963-k):
                    p=[f(*u) for u in q]
                    if all(X<=a<X+w and Y<=b<Y+h for a,b in p):D.line(p,fill=c)
        for x in range(-(-x0//pas)*pas,x1,pas):D.text((X+(x-x0)*g,Y),str(x),fill='cyan');D.line([(X+(x-x0)*g,Y),(X+(x-x0)*g,Y+5)],fill='cyan')
        for y in range(-(-y0//pas)*pas,y1,pas):D.text((X,Y+(y-y0)*g-5),str(y),fill='cyan')
        D.text((X+w-34,Y+h-13),str(k),fill='yellow')
        for n,L in (G or {}).items():
            pass
    W.save(o);print(W.size)
if __name__=='__main__':
    a=sys.argv;main(a[1],*map(int,a[2:6]),float(a[6]),int(a[7]),[int(x) for x in a[8].split(',')],np.array([float(x) for x in a[9].split(',')]) if len(a)>9 else None)
