"""Contrôle : ménisques reconstruits reportés sur les coupes axiales (avant recul des os)."""
import sys;sys.path.insert(0,'/tmp/men')
import numpy as np,meniscus as M
from PIL import Image,ImageDraw
import rad
I=[]
for g,(x0,x1,y0,y1) in {'d':(100,340,140,335),'s':(520,760,200,375)}.items():
    for z in(56,64,70,76,80):
        s=4;m=Image.fromarray(rad.V[z,y0:y1,x0:x1]).resize(((x1-x0)*s,195*s) if 0 else ((x1-x0)*s,(y1-y0)*s),3);d=ImageDraw.Draw(m);d.text((5,5),f'{g} z{z}',fill='yellow')
        for c in(g+'m',g+'l'):
            O=M.monde;M.monde=lambda x,y,w:np.stack([x,y,w],-1);v,f=M.surface(c);M.monde=O
            t=v[f];h=t[:,:,2]-z
            for q,k in zip(t,h):
                p=[]
                for a,b in((0,1),(1,2),(2,0)):
                    if k[a]*k[b]<0:w=k[a]/(k[a]-k[b]);r=q[a]+w*(q[b]-q[a]);p.append(((r[0]-x0)*s,(r[1]-y0)*s))
                if len(p)==2:d.line(p,fill=(0,220,0),width=2)
        I.append(m.resize((720,int(m.height*.75))))
h=max(i.height for i in I);W=Image.new('RGB',(720*3,h*4))
for k,m in enumerate(I):r=k if k<5 else k+1;W.paste(m,(r%3*720,r//3*h))
W.save('/tmp/men/axv.png')
