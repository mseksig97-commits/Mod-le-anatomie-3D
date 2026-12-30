"""os touchés (moins de 1,2 mm) par chaque muscle, à droite et à gauche"""
import sys,re,numpy as np
from scipy.spatial import cKDTree as K
from concurrent.futures import ProcessPoolExecutor as X
O=np.load('/tmp/ep/lisse.npz');B={k[:-2]:O[k] for k in O.files if k.endswith('/v')};T={k:K(v) for k,v in B.items()};C={k:v for k,v in np.load(sys.argv[1]).items() if k[-2:] in('/v','/T')}
def f(n):
    v=C[n+'/v'];o={}
    for b,q in B.items():
        if (q.min(0)>v.max(0)+2).any() or (q.max(0)<v.min(0)-2).any():continue
        c=int((T[b].query(v,distance_upper_bound=1.2)[0]<1.2).sum())
        if c>8:o[re.sub('_(dx|sn)$','',b)]=c
    return n,o,0
if __name__=='__main__':
    N=sorted(k[:-2] for k in C if k.endswith('/T'));
    with X(4) as e:R={n:o for n,o,v in e.map(f,N,chunksize=4)}
    c=lambda b:re.sub('os_|phalanx_|vertebra_|cartilago_costalis','',b)[:22]
    for n in N:
        if n.endswith('_dx'):
            a,b=R[n],R[n[:-3]+'_sn'];m=[c(x) for x in a if x not in b and a[x]>25];p=[c(x) for x in b if x not in a and b[x]>25];gr=lambda o:','.join(sorted({c(x)[:12] for x in o}))
            print(n[8:-3],'|',gr(a)[:110],'| manque à gauche',m[:6] if m else '','| en plus',p[:5] if p else '')
