"""Dernier adoucissement après la réduction du nombre de faces : ôte les facettes parasites. post.py <entrée> <sortie> <c1>"""
import sys,numpy as np,scipy.sparse as sp
o=dict(np.load(sys.argv[1]));c=np.load(sys.argv[3])
for k in [k[:-2] for k in o if k.endswith('/v') and not k.endswith('_sn/v')]:
    v,t=o[k+'/v'],o[k+'/t']
    if v.shape==c[k+'/v'].shape and np.array_equal(v,c[k+'/v']):continue
    t=np.asarray(t).astype('i4');e=np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]];A=sp.coo_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(v),)*2).tocsr();A.data[:]=1;L=sp.diags(1/np.asarray(A.sum(1)).ravel())@A;z=v.astype(float)
    for _ in range(90 if k.startswith('scapula') else 45 if k.startswith('os_coxae') else 12):z=z+.5*(L@z-z);z=z-.52*(L@z-z)
    pass;print(k,round(float(np.linalg.norm(z-v,axis=1).max()),2),end=' ')
    o[k+'/v']=z.astype('f4');o[k+'/t']=t
    if k.endswith('_dx'):o[k[:-2]+'sn/v']=(z*[-1,1,1]).astype('f4');o[k[:-2]+'sn/t']=o[k+'/t'][:,::-1].copy()
np.savez(sys.argv[2],**o)
