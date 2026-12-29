import numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial import cKDTree as K
sys.path.insert(0,'/tmp/ep')
from amincir import normales
def charge():
    Z=np.load('/tmp/ep/tout.npz');M=np.load(sys.argv[1] if len(sys.argv)>1 else '/tmp/ep/minces.npz');N=sorted({k.split('/')[0] for k in Z.files});return {n:((M[n+'/v'] if n+'/v' in M.files else Z[n+'/v']).astype(float),Z[n+'/v'].astype(float),(M[n+'/t'] if n+'/t' in M.files else Z[n+'/t'])) for n in N}
D=charge()
def f(p):
    a,b=p;r=[]
    for k in(1,0):
        x,w=D[a][k],D[b][k];t=D[b][2]
        if k==1 and len(w)<=t.max():r.append((9,9,0));continue
        d,i=K(w).query(x,distance_upper_bound=4);m=d<4
        if not m.any():r.append((9,9,0));continue
        q=np.einsum('ij,ij->i',x[m]-w[i[m]],normales(w,t)[i[m]]);r.append((d.min(),q.min(),(q<-.3).sum()))
    return a,b,r
if __name__=='__main__':
    n=list(D);bb={k:(D[k][1].min(0)-3,D[k][1].max(0)+3) for k in n};P=[(a,b) for i,a in enumerate(n) for b in n[i+1:] if (bb[a][0]<bb[b][1]).all() and (bb[b][0]<bb[a][1]).all()]
    with ProcessPoolExecutor(4) as p:R=list(p.map(f,P,chunksize=4))
    print(len(P),'paires ; avant puis apres : distance min, penetration, sommets a plus de 0,3 mm')
    for a,b,(u,v) in R:
        if v[1]<min(-.3,u[1]-.1):print('%-30s %-30s'%(a,b),'%.2f %.2f %d |'%u,'%.2f %.2f %d'%v)
    X=np.array([(u[0],v[0],(u[1]<-.3),(v[1]<-.3)) for _,_,(u,v) in R]);k=(X[:,0]<2);print('paires proches',k.sum(),'chevauchement >0,3 mm avant/apres',X[:,2].sum(),X[:,3].sum(),'variation distance min mediane %.3f p95 %.3f'%(np.median(abs(X[k,0]-X[k,1])),np.percentile(abs(X[k,0]-X[k,1]),95)))
