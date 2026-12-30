import sys;sys.path.insert(0,'/tmp/mus');import numpy as np
from tendons import os_
T=np.load('/tmp/mus/a10/maillages.npz');V0=np.load('/tmp/mus/ventres.npz')
from scipy.spatial import cKDTree
for k in T.files:
    if k.startswith('musc') and k.endswith('/v'):
        v=T[k];r=[]
        for b in('humerus','scapula','clavicula','radius','ulna'):
            a,m,K=os_(b+k[-5:-2]);d,i=K.query(v,distance_upper_bound=12);q=np.isfinite(d)
            if q.any():r.append(((v[q]-a[i[q]])*m[i[q]]).sum(1).min())
        e=cKDTree(v).query(V0[k[9:]][::5])[0];print(k[9:-2],'os %.1f'%min(r),'ecart p95 %.1f max %.1f'%(np.percentile(e,95),e.max()))
