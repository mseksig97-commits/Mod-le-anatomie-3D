import sys,numpy as np
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection as LC
def coupe(v,t,z):
    d=v[:,2]-z;s=np.sign(d[t]);T=t[(s.min(1)<0)&(s.max(1)>0)];S=[]
    for f in T:
        p=[]
        for a,b in((0,1),(1,2),(2,0)):
            i,j=f[a],f[b]
            if d[i]*d[j]<0:p.append((v[i]+(v[j]-v[i])*d[i]/(d[i]-d[j]))[:2])
        if len(p)==2:S.append(p)
    return S
o=np.load('/tmp/ep/lisse.npz');c={k:x for f in('coiffe.npz',sys.argv[1]) for k,x in np.load(f).items()};F=np.load('/tmp/mu/finis.npz')
ZZ=(-370,-395,-420,-445,-470,-495,-515,-530,-540,-548,-556,-565);fig,A=plt.subplots(3,4,figsize=(20,16))
C={'longum':'r','laterale':'b','mediale':'g','brachialis':'gray','teres_major':'c','biceps':'gray','coraco':'gray','aponeuro':'m'}
for a,z in zip(A.flat,ZZ):
    for n in('humerus_dx','ulna_dx','scapula_dx'):a.add_collection(LC(coupe(o[n+'/v'].astype(float),o[n+'/t'],z),colors='k'))
    for k in c:
        if k.endswith('/v'):a.add_collection(LC(coupe(np.asarray(c[k],float),c[k[:-1]+'t'].astype(int),z),colors=next((q for w,q in C.items() if w in k),'y')))
    for k in F.files:
        if 'deltoideus_dx/v' in k:a.add_collection(LC(coupe(F[k].astype(float),F[k[:-1]+'t'],z),colors='orange',linestyles=':'))
    a.set_xlim(-240,-140);a.set_ylim(70,-30);a.set_aspect('equal');a.set_title(z);a.grid(alpha=.3)
plt.tight_layout();plt.savefig(sys.argv[2],dpi=60)
