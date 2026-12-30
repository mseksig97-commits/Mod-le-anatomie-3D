"""Pénétration dans les os et morceaux, tendons et ventres de l'avant-bras et de la main."""
import sys,numpy as np;sys.path.insert(0,'/tmp/mus')
from tendons_ma import Z,os_
from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc
for f in sys.argv[1:]:
    q=np.load(f)
    for k in q.files:
        if k[-1]!='v':continue
        n=k[:-2];c=n[-2:];v=q[k].astype(float);t=q[n+'/t'];b=(0,'');
        for o in Z:
            if o.endswith(c+'/v'):
                a,m,T=os_(o[:-2])
                if (a.min(0)>v.max(0)).any() or (a.max(0)<v.min(0)).any():continue
                d,i=T.query(v[::2],distance_upper_bound=8);u=np.isfinite(d);
                if u.any():
                    s=((v[::2][u]-a[i[u]])*m[i[u]]).sum(1).min();b=min(b,(round(float(s),1),o[:-2]))
        g,l=cc(coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2));z=np.bincount(l)
        if b[0]<-1 or g>1:print(n,b,g if g==1 else sorted(z)[::-1][:4])
