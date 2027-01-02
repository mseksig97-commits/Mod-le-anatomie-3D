import numpy as np
from scipy.sparse import coo_matrix,diags
def adj(n,t):
    e=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)).tocsr();A.data[:]=1;return diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def taubin(v,A,k):
    for _ in range(k):
        v=v+.5*(A@v-v);v=v-.53*(A@v-v)
    return v
