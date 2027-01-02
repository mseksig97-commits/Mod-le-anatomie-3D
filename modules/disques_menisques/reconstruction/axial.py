"""Coupes axiales agrandies d'un genou, avec l'emprise actuelle des ménisques ; usage : axial.py d|s z,z,... sortie"""
import sys;sys.path.insert(0,'/tmp/men')
import numpy as np,rad
from profils import P
from meniscus import ORD
from PIL import Image,ImageDraw
g=sys.argv[1];Z=list(map(int,sys.argv[2].split(',')));x0,x1=(95,365) if g=='d' else (480,765);y0,y1=(130,350) if g=='d' else (165,375);s=float(sys.argv[4]) if len(sys.argv)>4 else 3
I=[]
for z in Z:
    im=Image.fromarray(rad.V[z,y0:y1,x0:x1]).resize((int((x1-x0)*s),int((y1-y0)*s)),3);d=ImageDraw.Draw(im);d.text((3,3),f'z{z}',fill='yellow')
    for t in range(-(-x0//20)*20,x1,20):d.line([(t-x0)*s,0,(t-x0)*s,6],fill='cyan');d.text(((t-x0)*s+2,6),str(t),fill='cyan')
    for t in range(-(-y0//20)*20,y1,20):d.line([0,(t-y0)*s,6,(t-y0)*s],fill='cyan');d.text((8,(t-y0)*s-5),str(t),fill='cyan')
    if len(sys.argv)<6:
        for c in(g+'m',g+'l'):
            A=sorted((a if a>=ORD[c][0] else a+360) for a in P[c]);cx,cy=rad.C[c]
            for j in(0,2):
                L=[]
                for a in A:
                    q=P[c].get(a%360,P[c].get(a));r=q[j][0];L.append(((cx+r*np.cos(np.radians(a))-x0)*s,(cy+r*np.sin(np.radians(a))-y0)*s))
                d.line(L,fill=(0,255,0))
    I.append(im)
w,h=I[0].size;C=2 if s>=3 else 3;W=Image.new('RGB',(C*w,-(-len(I)//C)*h))
for i,m in enumerate(I):W.paste(m,(i%C*w,i//C*h))
W.save(sys.argv[3]);print(W.size)
