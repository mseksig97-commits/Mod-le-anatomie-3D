import sys;sys.path.insert(0,'/tmp/lg')
import numpy as np,vue
from vue import rendre,planche
L=np.load('/tmp/lx/lisse.npz');A=[(L[k].astype(float),L[k[:-1]+'t'].astype(np.int64)) for k in L.files if k.endswith('/v')]
lo,hi=[-42,-65,-300],[24,-15,-226]
planche([rendre(A,q,lo,hi,.11,None,10) for q in'ALPR'],'/tmp/lx/v.png',2)
