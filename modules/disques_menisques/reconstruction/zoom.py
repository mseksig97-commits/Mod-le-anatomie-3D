"""Agrandissements sans tracé : zoom.py x0 x1 y0 y1 z,z,... sortie échelle colonnes"""
import sys,numpy as np;sys.path.insert(0,'/tmp/men');import rad
from PIL import Image,ImageDraw,ImageEnhance
x0,x1,y0,y1=map(int,sys.argv[1:5]);Z=list(map(int,sys.argv[5].split(',')));s=int(sys.argv[7]);C=int(sys.argv[8]);w,h=(x1-x0)*s,(y1-y0)*s
W=Image.new('RGB',(C*w,-(-len(Z)//C)*h))
for i,z in enumerate(Z):
    m=ImageEnhance.Contrast(Image.fromarray(rad.V[z,y0:y1,x0:x1]).resize((w,h),3)).enhance(1.5);d=ImageDraw.Draw(m);d.text((20,14),f'z{z}',fill='red')
    for t in range(-(-x0//10)*10,x1,10):d.line([(t-x0)*s,0,(t-x0)*s,5],fill='blue');t%20 or d.text(((t-x0)*s+2,4),str(t),fill='blue')
    for t in range(-(-y0//10)*10,y1,10):d.line([0,(t-y0)*s,5,(t-y0)*s],fill='blue');t%20 or d.text((7,(t-y0)*s-5),str(t),fill='blue')
    W.paste(m,(i%C*w,i//C*h))
W.save(sys.argv[6]);print(W.size)
