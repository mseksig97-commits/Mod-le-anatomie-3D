import numpy as np,sys
B=np.load('/tmp/lx/brut.npz')
sys.path.insert(0,'/tmp/lx')
import fast_simplification as fs
o={}
for n in sorted({k[:-2] for k in B.files}):
    v,t=B[n+'/v'],B[n+'/t'];c=max(3000,min(len(t),int(24000 if 'tritic' not in n and 'cornic' not in n and 'cuneif' not in n else 3000)))
    if len(t)>c*1.1:v,t=fs.simplify(v.astype('f4'),t.astype('i4'),target_count=c)
    o[n+'/v']=v;o[n+'/t']=t
np.savez('/tmp/lx/dec.npz',**o)
