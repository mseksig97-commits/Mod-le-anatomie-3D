"""Contrôles des petites capsules : os traversés, volumes, arêtes, longueurs aberrantes"""
import sys;sys.path.insert(0,'/tmp/cp')
from lig import *
import pickle
O=pickle.load(open('/tmp/cp/p.pkl','rb'));BB={m:(os_(m)[0].min(0),os_(m)[0].max(0)) for m in NOMS};S=[]
for n,o in O.items():
    h=.25;v,t=o['v'],o['t'];lo=v.min(0)-.6;m=np.ceil((v.max(0)+.6-lo)/h).astype(int)+1;X=voxel(v,t,lo,m,h);r=[]
    for b in NOMS:
        if (BB[b][0]<v.max(0)).all() and (BB[b][1]>v.min(0)).all():
            w,q=os_(b);k=((w[q].max(1)[:,:2]>=lo[:2])&(w[q].min(1)[:,:2]<=(lo+m*h)[:2])).all(1)
            if k.any():
                p=(X&voxel(w,q[k],lo,m,h)).sum()/X.sum()
                if p>.02:r.append((b,round(100*p)))
    e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);an=int((np.unique(e,axis=0,return_counts=True)[1]!=2).sum());autres=[x for x in r if x[0] not in o['os']]
    S.append((sum(x[1] for x in r),n,r,autres,an,round(o['lmax']/o['long'],1),round(X.sum()*h**3)))
S.sort(reverse=True);print('aretes',sum(s[4] for s in S),'part os mediane',np.median([s[0] for s in S]))
for s in S[:12]:print(s)
print('AUTRES OS',[(s[1],s[3]) for s in S if s[3]]);print('ETIREES',sorted([(s[5],s[1]) for s in S if s[5]>3],reverse=True))
