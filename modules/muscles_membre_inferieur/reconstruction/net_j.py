"""net_j.py labels sortie : borne chaque muscle autour de ses repères et garde les grands morceaux."""
import sys,numpy as np
from scipy import ndimage as nd
from concurrent.futures import ThreadPoolExecutor
CAP=dict(PSO=17,ILI=14,GMA=26,GME=20,GMI=13,TFL=11,SAR=10,RF=14,OI=8.5,PIR=13,GEM=7,QF=11,OE=13,PEC=14,AB=14,AL=17,AM=26,GR=9,ST=13,SM=23,BFL=18,BFS=12,VL=24,VI=16,VM=26,GM=17,GL=14,SOL=18,PLA=6,POP=11,TA=13,EDL=9,EHL=7,FL=9,FB=9,TP=11,FDL=8,FHL=11,ABH=8,QP=9,FDB=10,ADM=7,FDMP=5,FHB=8,ADH=8,EDB=5,LUP=3.5,IOP=4)
GROS={'GMA','GME','AM','VL','VM'}
def main(f,s,fa=1.):
    A=dict(np.load(f));W=A['W'];Q=A['Q'];N=list(A['noms']);z0=A['zone'][4];V=np.zeros_like(W);bb=nd.find_objects(W);e=(1,.66,.66);aut=set(A['autres'])
    def un(n):
        i=N.index(n)+1;b=tuple(slice(max(0,q.start-1),q.stop+1) for q in bb[i-1]);m=W[b]==i;q=Q[b]==i;o=np.zeros(m.shape,bool)
        for k in range(len(m)):
            if q[k].any() and m[k].any():o[k]=m[k]&(nd.distance_transform_edt(~q[k])*.66<(CAP[n]*fa if n!='AM' or k+b[0].start+z0<2085 else 9.))
        o=np.pad(o,3);r=1.1 if n in GROS else .7;g=nd.distance_transform_edt(o,sampling=e)>r;o&=nd.distance_transform_edt(~g,sampling=e)<r+.7;L,_=nd.label(o,np.ones((3,3,3)));t=np.bincount(L.ravel());t[0]=0;o=(t>max(200,.02*t.max()))[L][3:-3,3:-3,3:-3];return n,i,b,o,int((t>max(200,.02*t.max())).sum())
    with ThreadPoolExecutor(4) as E:
        for n,i,b,o,nb in E.map(un,[n for n in N if n not in aut]):
            V[b][o]=i;k=np.where(o.any((1,2)))[0]+b[0].start+z0;print(n,round(float(o.sum()*.4356/1000),1),'brut',round(float((W[b]==i).sum()*.4356/1000),1),nb,k[0],k[-1])
    A['W0']=W;A['W']=V;np.savez_compressed(s,**A)
main(*sys.argv[1:3],float(sys.argv[3]) if len(sys.argv)>3 else 1.)
