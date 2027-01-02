import sys,numpy as np
from PIL import Image,ImageDraw
# zoom.py sortie x0 x1 y0 y1 grossissement coupes... (repere demi-resolution)
o=sys.argv[1];x0,x1,y0,y1,g=map(float,sys.argv[2:7]);S=[s.split(':') for s in sys.argv[7:]]
T=[]
for s in S:
    dx,dy=(float(s[1]),float(s[2])) if len(s)>1 else (0,0)
    X0,X1,Y0,Y1=x0+dx,x1+dx,y0+dy,y1+dy
    im=Image.open(f'c/{s[0]}.png').convert('RGB').crop((int(X0),int(Y0),int(X1),int(Y1))).resize((int((x1-x0)*g),int((y1-y0)*g)),3)
    a=np.asarray(im).astype(float);a=np.clip((a-15)/(130-15),0,1)**.7*255
    im=Image.fromarray(a.astype('u1'));d=ImageDraw.Draw(im)
    for x in range(int(X0//10*10+10),int(X1),10):d.text(((x-X0)*g,0),str(x),fill='cyan');d.line([((x-X0)*g,0),((x-X0)*g,6)],fill='cyan')
    for y in range(int(Y0//10*10+10),int(Y1),10):d.text((0,(y-Y0)*g-5),str(y),fill='cyan')
    d.text((im.width-40,im.height-14),s[0],fill='yellow');T.append(im)
n=min(3,len(T));w,h=T[0].size;r=-(-len(T)//n);O=Image.new('RGB',(n*w,r*h))
for i,t in enumerate(T):O.paste(t,(i%n*w,i//n*h))
O.save(o)
