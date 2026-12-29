import numpy as np
M=dict(np.load('/tmp/ep/lisse-260.npz' if __import__('os').path.exists('/tmp/ep/lisse-260.npz') else '/tmp/ep/lisse.npz'));np.savez('/tmp/ep/lisse-260.npz',**M)
C=np.load('/tmp/men/corr.npz');T=np.load('/tmp/men/talus.npz')
for k in C.files:
    if k.endswith('/v'):M[k]=C[k]
for k in T.files:M[k]=T[k]
for c in('dx','sn'):M[f'talus_{c}/comble']=np.zeros(len(M[f'talus_{c}/v']),bool)
np.savez('/tmp/ep/lisse.npz',**M);print(len([k for k in M if k.endswith('/v')]))
