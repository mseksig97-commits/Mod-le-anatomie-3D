import sys;sys.path.insert(0,'/tmp')
import numpy as np
from scipy import ndimage as nd
from skimage.morphology import disk
from skimage.draw import line
from seedc import S as G
PL={'g':{358:((147,302),(158,300)),366:((147,300),(160,300)),374:((150,299),(164,294)),382:((152,299),(166,293))},
    'd':{322:((252,309),(258,311)),328:((246,305),(265,315)),332:((246,305),(271,317)),336:((249,305),(272,317)),342:((258,306),(271,309))}}
for c,f in(('g','gauche'),('d','droite')):
    S=np.load(f'/tmp/cryo/seg_{c}.npy');V=np.load(f'/tmp/cryo/{f}_img.npy',mmap_mode='r');S[263:300]=0;prev=S[260]==1
    for i in range(260,275):
        g=nd.gaussian_filter(np.asarray(V[i,...,1]).astype(float),.8);zone=nd.binary_dilation(prev,iterations=6)
        for s in(110,120,130,140):
            m=nd.binary_opening(nd.binary_fill_holes((g>s)&zone),disk(5));l,k=nd.label(m);q=np.bincount(l[prev],minlength=k+1);q[0]=0;m=l==q.argmax()
            if .9<m.sum()/prev.sum()<1.12:break
        else:print('echec',c,i,m.sum(),prev.sum());break
        S[i]=np.where(S[i]==1,0,S[i]);S[i][m]=1;prev=m
    print(c,'derniere coupe haute',i,int(prev.sum()))
    k=sorted(PL[c])
    for i in range(k[0],k[-1]+1):
        p=[np.interp(i,k,[PL[c][j][a][b] for j in k]) for a in(0,1) for b in(0,1)];m=np.zeros(S.shape[1:],bool);rr,cc=line(*(int(round(v)) for v in(p[1],p[0],p[3],p[2])));m[rr,cc]=True;m=nd.binary_dilation(m,iterations=1,structure=np.ones((3,3)));S[i][m&(S[i]==0)]=1
    a,b=(384,440) if c=='g' else (340,400)
    h=S[a:b]==1;st=np.stack([d_ for d_ in np.ones((9,9,9),bool)]);yy=np.mgrid[-4:5,-4:5,-4:5];st=(yy**2).sum(0)<=20
    cl=nd.binary_closing(np.pad(h,5,mode='edge'),st)[5:-5,5:-5,5:-5];n0=h.sum();S[a:b][cl&(S[a:b]==0)]=1;print('fermeture mm3',int((cl.sum()-n0)/27))
    np.save(f'/tmp/cryo/seg2_{c}.npy',S)
