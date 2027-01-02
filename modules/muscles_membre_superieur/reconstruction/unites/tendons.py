"""Morceaux de tendon disparus : points tendineux d'avant éloignés de la surface finale. tendons.py <avant> <final>"""
import sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial import cKDTree as K
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
A=dict(np.load(sys.argv[1]));B=dict(np.load(sys.argv[2]))
def un(n):
    a,T,b=A[n+'/v'],A[n+'/T'],B[n+'/v'];d=K(b).query(a,distance_upper_bound=60)[0];m=(d>4.5)&(T>.5);t=A[n+'/t'];e=t[m[t].all(1)];q=[]
    if len(e):
        c,l=cc(coo_matrix((np.ones(3*len(e)),(e.ravel(),np.roll(e,1,1).ravel())),shape=(len(a),)*2),False);s=np.bincount(l)
        for i in np.argsort(-s)[:4]:
            if s[i]>25:x=a[l==i];q.append((int(s[i]),round(float(np.linalg.norm(x.max(0)-x.min(0)))),round(float(d[l==i].max())),x.mean(0).round().astype(int).tolist()))
    r=K(a).query(b)[0];return n,q,round(float(np.percentile(r,99.8)),1)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as X:R=list(X.map(un,sorted(k[:-2] for k in B if k.endswith('/T') and k[:-2]+'/v' in A),chunksize=4))
    for n,q,r in R:
        if any(x[1]>12 for x in q):print(n[9:],'perdu (points, étendue mm, écart mm, centre)',q,'| excès',r)
