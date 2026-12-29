"""Sépare les 32 dents du masque Integrity_L_006 : amorces relevées sur une vue déroulée, puis ligne de partage des eaux.

Lit et écrit dans le dossier de travail donné par la variable TRAVAIL (par défaut le dossier courant).
"""
import os
B = os.environ.get("TRAVAIL", ".")
import numpy as np,math
from scipy import ndimage as nd
from skimage.segmentation import watershed
from PIL import Image
d=np.load(B+'/006.npz');Z0,Z1=95,300;off=np.array([110,90,Z0])
sl=np.s_[110:440,90:350,Z0:Z1];M=d['m'][sl];I=d['i'][sl]/1000.
l,n=nd.label(M);c=np.bincount(l.ravel());c[0]=0;M=c[l]>1500
SP=(.3125,.3125,.25);D=nd.distance_transform_edt(M,sampling=SP);cx,cy=277.0,302.0
A={48:[(120,212),(100,190),(95,175)],47:[(290,200),(260,185)],46:[(460,195),(450,182)],45:[(590,193),(560,165),(530,140)],44:[(680,185),(660,160),(642,135)],43:[(765,185),(755,150),(740,120)],42:[(840,178),(838,150),(830,125)],41:[(900,178),(895,155),(892,138)],31:[(960,178),(960,155),(955,135)],32:[(1020,178),(1020,150),(1023,125)],33:[(1090,182),(1110,150),(1130,120)],34:[(1170,185),(1190,160),(1215,132)],35:[(1240,195),(1280,170),(1325,137)],36:[(1390,198),(1400,184)],37:[(1560,208),(1590,192)],38:[(1780,210),(1790,192)],
18:[(140,245),(170,250)],17:[(290,232),(310,255)],16:[(440,225),(450,245)],15:[(555,215),(555,240),(558,265)],14:[(640,215),(630,235),(625,260)],13:[(710,207),(705,235),(695,265)],12:[(790,203),(792,230),(795,255)],11:[(865,203),(865,230),(860,250)],21:[(965,203),(955,225),(945,250)],22:[(1050,207),(1035,235),(1025,260)],23:[(1105,210),(1110,235),(1135,268)],24:[(1180,215),(1195,240),(1205,262)],25:[(1270,215),(1280,240),(1275,268)],26:[(1400,222),(1400,245)],27:[(1550,235),(1545,260)],28:[(1730,240),(1700,260)]}
K=np.zeros(M.shape,np.int32);R=np.arange(20,260,.5)
for t,P in A.items():
    P=np.array(P,float);P=P[np.argsort(P[:,1])]
    pr=None
    for z in np.arange(P[0,1],P[-1,1]+1,1):
        th=math.radians(np.interp(z,P[:,1],P[:,0])/1900*190-5)
        x=cx-math.cos(th)*R-off[0];y=cy-math.sin(th)*R-off[1]
        q=nd.map_coordinates(D,[x,y,np.full(len(R),z-Z0)],order=1);
        lb,k=nd.label(q>.3)
        if not k:continue
        runs=[(np.argmax(np.where(lb==i,q,0))) for i in range(1,k+1)]
        runs=[r for r in runs if q[r]>1.0] or runs
        j=max(runs) if t<30 else min(runs)
        if q[j]<.9:continue
        a,b=int(round(x[j])),int(round(y[j]));w=K[a-1:a+2,b-1:b+2,int(z)-Z0];w[M[a-1:a+2,b-1:b+2,int(z)-Z0]]=t
print({t:int((K==t).sum()) for t in A if (K==t).sum()<40})
L=watershed(-nd.gaussian_filter(D,.7),K,mask=M)
np.savez(B+'/inst.npz',L=L.astype('u1'),D=D.astype('f4'))
S=np.array(SP)
for t in sorted(A):
    p=np.argwhere(L==t)*S;q=p-p.mean(0);w=np.linalg.svd(q,full_matrices=False)[2];e=np.ptp(q@w.T,0)
    l,n=nd.label(L==t);f=np.sort(np.bincount(l.ravel())[1:])[::-1]
    print(t,'vol %.0f'%(len(p)*S.prod()),'axes',e.round(1),'morceaux',f[:3])
