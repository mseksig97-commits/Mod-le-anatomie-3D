import sys,numpy as np;sys.path.insert(0,'/tmp/ep')
from amincir import normales,adj
from scipy.spatial import cKDTree as K
Z=np.load('/tmp/ex4/tout.npz');M=dict(np.load('/tmp/ep/minces.npz'));n2,n3='vertebra_cervicalis_2','vertebra_cervicalis_3'
v2,t2,v3,t3=Z[n2+'/v'].astype(float),Z[n2+'/t'],M[n3+'/v'].astype(float),Z[n3+'/t'];A2,A3=adj(len(v2),t2),adj(len(v3),t3);o2,o3=v2.copy(),v3.copy()
def pen(x,w,t):d,i=K(w).query(x);N=normales(w,t);return np.where(d<4,np.einsum('ij,ij->i',x-w[i],N[i]),9.),N[i]
for it in range(12):
    q3,n_3=pen(v3,v2,t2);q2,n_2=pen(v2,v3,t3);print(it,q3.min().round(2),q2.min().round(2))
    if min(q3.min(),q2.min())>-.05:break
    for v,q,n,A in((v3,q3,n_3,A3),(v2,q2,n_2,A2)):
        D=n*(np.clip(.1-q,0,2)*(q<.1)*.5)[:,None];S=D.copy()
        for _ in range(4):S=.4*S+.6*(A@S)
        g=np.linalg.norm(D,axis=1);s=np.linalg.norm(S,axis=1);v+=np.where((g>s)[:,None],D,S)*.7
M[n2+'/v'],M[n3+'/v']=v2.astype(np.float32),v3.astype(np.float32)
print('deplacement max axis %.2f C3 %.2f'%(np.linalg.norm(v2-o2,axis=1).max(),np.linalg.norm(v3-o3,axis=1).max()),'sommets',(np.linalg.norm(v2-o2,axis=1)>.1).sum(),(np.linalg.norm(v3-o3,axis=1)>.1).sum());np.savez('/tmp/ep/final.npz',**M)
