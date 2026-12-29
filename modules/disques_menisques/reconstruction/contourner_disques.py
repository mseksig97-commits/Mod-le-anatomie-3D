"""Fait passer les ligaments longitudinaux devant et derrière les disques, au lieu de les traverser.

Usage : contourner_disques.py <maillages des ligaments.npz> <disques.pkl> <maillages des disques.npz>
Les deux faces du ligament sont déplacées ensemble : son épaisseur ne change pas."""
import sys,pickle,numpy as np
from scipy import ndimage as nd
f=sys.argv[1];L=dict(np.load(f));I=pickle.load(open(sys.argv[2],'rb'));D=np.load(sys.argv[3]);H=1.
for lig,s in(('ligamentum_longitudinale_anterius',-1),('ligamentum_longitudinale_posterius',1)):
    v=L[lig+'/v'].astype(float);v0=v.copy()
    for n,i in I.items():
        o,E=i['o'],i['E'];d=(D[n+'/v']-o)@E.T;q=(v-o)@E.T;hz=np.abs(d[:,2]).max()
        bord=lambda x:(s*d[np.abs(d[:,0]-x)<1.5][:,1]).max() if (np.abs(d[:,0]-x)<1.5).any() else -99
        k=(np.abs(q[:,2])<hz+15)&(np.abs(q[:,1])<40)&(np.abs(q[:,0])<30)
        if not k.any():continue
        B=np.array([bord(x) for x in np.arange(-30,31)]);need=np.zeros(k.sum());m=np.abs(q[k][:,2])<hz+.3
        need[m]=np.maximum(0,np.interp(q[k][m,0],np.arange(-30,31),B)+.1-s*q[k][m,1])
        need[need>9]=0
        G=np.zeros((70,80));a=((q[k][:,0]+35)/H).round().astype(int);b=((q[k][:,2]+40)/H).round().astype(int);np.maximum.at(G,(a,b),need)
        G=nd.gaussian_filter(nd.maximum_filter(G,(7,5)),(2,1.6));dep=nd.map_coordinates(G,[(q[k][:,0]+35)/H,(q[k][:,2]+40)/H],order=1)
        v[k]+=s*dep[:,None]*E[1]
        if dep.max()>.3:print(lig[13:],n[24:],'déplacement max',dep.max().round(1),'mm')
    L[lig+'/v']=v.astype('f4')
np.savez(f,**L)
