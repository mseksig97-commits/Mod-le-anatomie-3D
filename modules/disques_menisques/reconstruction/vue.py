import sys;sys.path.insert(0,'/tmp/men')
import rad;from profils import P;from PIL import Image
rad.R=90;s=5
for c in sys.argv[1:]:
    A=sorted(P[c]);I=[]
    for a in A:
        t,m,o,b,n=P[c][a];I.append(rad.cell(c,a,s,[[t,m,o,b,n,t]]))
    w,h=I[0].size;W=Image.new('RGB',(4*w,-(-len(I)//4)*h))
    for i,x in enumerate(I):W.paste(x,(i%4*w,i//4*h))
    W.save(f'/tmp/men/o_{c}.png')
