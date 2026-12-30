"""voir.py x0 x1 y0 y1 coupes sortie echelle colonnes [labels.npz] : agrandissements gradués (pixels de 0,66 mm)"""
import sys,numpy as np
from PIL import Image,ImageDraw
x0,x1,y0,y1=map(int,sys.argv[1:5]);K=[int(k) for k in sys.argv[5].split(',')];e=float(sys.argv[7]);nc=int(sys.argv[8])
w,h=int((x1-x0)*e),int((y1-y0)*e);W=Image.new('RGB',(nc*w,-(-len(K)//nc)*h))
for i,k in enumerate(K):
    a=Image.open(f'/tmp/mus/c/{k}.png').crop((x0,y0,x1,y1));a=Image.fromarray((np.clip(np.asarray(a)/255.,0,1)**.7*255).astype('uint8'))
    a=a.resize((w,h),3);d=ImageDraw.Draw(a)
    for x in range(-(-x0//20)*20,x1,20):
        d.line([(x-x0)*e,0,(x-x0)*e,5],fill='cyan');d.text(((x-x0)*e+1,4),str(x),fill='cyan')
    for y in range(-(-y0//20)*20,y1,20):
        d.line([0,(y-y0)*e,5,(y-y0)*e],fill='cyan');d.text((6,(y-y0)*e-5),str(y),fill='cyan')
    for x in range(-(-x0//20)*20,x1,20):
        for y in range(-(-y0//20)*20,y1,20):d.point([(x-x0)*e,(y-y0)*e],fill='cyan')
    d.text((w-40,h-14),str(k),fill='yellow');W.paste(a,(i%nc*w,i//nc*h))
W.save(sys.argv[6]);print(W.size)
