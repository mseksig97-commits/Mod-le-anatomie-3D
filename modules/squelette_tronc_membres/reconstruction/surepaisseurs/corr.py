import sys;sys.path.insert(0,'/tmp/men')
import numpy as np
from retablir import retablir
u=np.load('/tmp/sq/volume.npz')['uh'];M=np.load('/tmp/ep/lisse.npz');R={}
zmin={'humerus_dx':-440,'humerus_sn':-430}
L=[f'{o}_{c}' for o in('tibia','femur','fibula','patella','talus','calcaneus','os_naviculare','os_coxae','humerus') for c in('dx','sn')]
for n in L:
    v0,t=M[n+'/v'].astype(float),M[n+'/t'].astype(int);v=v0;b=(v.min(0)-1,v.max(0)+1)
    if n in zmin:b[0][2]=zmin[n]
    x=[]
    for k in range(4 if n[:3] in('tal','cal') else 2):
        v,a,s,d=retablir(u,v,t,b);x.append((int(a.sum()),float(s[a].max().round(1)) if a.any() else 0))
    d=np.linalg.norm(v-v0,axis=1);R[n+'/v']=v.astype('f4');R[n+'/d']=d.astype('f4')
    vol=lambda p:abs(np.einsum('ij,ij->i',p[t[:,0]],np.cross(p[t[:,1]],p[t[:,2]])).sum()/6000)
    print('%-18s'%n,x,'part deplacee >0.5mm %.3f'%(d>.5).mean(),'max %.1f'%d.max(),'volume %.1f -> %.1f cm3'%(vol(v0),vol(v)))
np.savez('/tmp/men/corr.npz',**R)
