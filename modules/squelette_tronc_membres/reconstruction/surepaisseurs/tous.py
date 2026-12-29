import sys;sys.path.insert(0,'/tmp/men')
import numpy as np,re
from retablir import retablir,lisseur
from scipy.sparse.csgraph import connected_components
u=np.load('/tmp/sq/volume.npz')['uh'];M=dict(np.load('/tmp/ep/lisse.npz'));M.update({k+'/v':v for k,v in np.load('/tmp/men/os.npz').items()})
R={}
for n in sorted(k[:-2] for k in M if k.endswith('/v')):
    if not re.match('femur|tibia|fibula|patella|talus|calcaneus|os_(cun|cub|nav|meta|scaph|lun|triq|pis|trap|cap|ham|cox)|phalanx',n):continue
    v,t=M[n+'/v'],M[n+'/t'].astype(int);b=(v.min(0)-1,v.max(0)+1)
    try:Q,a,s,d=retablir(u,v,t,b)
    except Exception as e:print(n,'echec',e);continue
    e=t[a[t].all(1)];
    if not a.any():continue
    from scipy.sparse import coo_matrix
    g=coo_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,2]])),(len(v),)*2);c,l=connected_components(g,False);big=np.bincount(l[a]);i=big.argmax();p=v[l==i]
    A=np.linalg.norm(np.cross(v[e[:,1]]-v[e[:,0]],v[e[:,2]]-v[e[:,0]]),axis=1).sum()/2
    R[n]=Q.astype('f4');print('%-34s %5.1f%% aire %6.0f mm2  ecart med %.1f max %.1f  principale en'%(n,100*a.mean(),A,np.median(s[a]),s[a].max()),p.mean(0).round())
np.savez('/tmp/men/tous.npz',**R)
