import sys;sys.path.insert(0,'/tmp')
import numpy as np
from c2 import planche
for c in'gd':
    M=np.zeros((720,720,420),np.uint8)
    for a in(40,300,500):
        z=np.load(f'/tmp/cryo/s_{c}_{a}.npz');s=z['s'];o=z['o'];M[o[0]:o[0]+s.shape[0],o[1]:o[1]+s.shape[1],o[2]:o[2]+s.shape[2]]=s
    from scipy import ndimage as nd
    for n in(1,2,3):
        for r in((40,290),(290,720)):
            l,k=nd.label(M[r[0]:r[1]]==n)
            if k>1:
                q=np.bincount(l.ravel());q[0]=0;M[r[0]:r[1]][(l>0)&(l!=q.argmax())]=0;print(c,n,r,'fragments retires',sorted(q)[-4:-1])
    np.save(f'/tmp/cryo/seg_{c}.npy',M)
    if c=='g':planche('g',[100,250,305,330,350,362,378,390,405,420,430,440,450,462,480,495,520,560,600,640],'/tmp/cryo/mg.png',50,lambda i:200 if i<500 else 240 if i<590 else 330,M=M,s=2,cols=5,w=200,h=220)
    else:planche('d',[100,250,302,310,320,332,342,354,366,376,384,394,404,420,438,446,460,500,540,600],'/tmp/cryo/md.png',165,lambda i:200 if i<500 else 290 if i<590 else 350,M=M,s=2,cols=5,w=200,h=220)

    if c=='g':planche('g',[336,342,348,352,356,360,366,372],'/tmp/cryo/fosse.png',60,lambda i:220,M=M,s=4,cols=4,w=140,h=125)
