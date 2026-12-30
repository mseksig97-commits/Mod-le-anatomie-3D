import sys;sys.path.insert(0,'/tmp/lg')
import numpy as np
from vue import *
M={}
for f in sys.argv[1].split(','):
    q=np.load(f);M.update({k:q[k] for k in q.files})
S=[s for s in(sys.argv[3].split(',') if len(sys.argv)>3 else [])if s];b=np.load('/tmp/ep/lisse.npz')
Bo=[k[:-2] for k in b.files if k.endswith('/v') and k.split('_')[0] in('costa','vertebra','scapula','clavicula','humerus','manubrium','corpus','os','sacrum','mandibula','processus') ]
C=dict(trap=(.62,.2,.17),leva=(.75,.35,.3),rhom=(.55,.16,.3),serr=(.72,.3,.2),lati=(.6,.25,.12),pectoralis_ma=(.65,.2,.2),pectoralis_mi=(.8,.4,.3),subc=(.9,.5,.2),tere=(.45,.15,.3))
N=[k[:-2] for k in M if k.endswith('/v') and not any(s in k for s in S)]
col=lambda n:next((c for k,c in C.items() if n.startswith(k)),(.93,.92,.86) if n.startswith(('tendo','apon','fasc')) else (.6,.3,.3))
g=[(M[k+'/v'].astype(float),M[k+'/t'].astype(int)) for k in N]+[os_(x) for x in Bo];cc=[col(k) for k in N]+[(.9,.84,.7)]*len(Bo)
planche([rendre(g,v,[-240,-110,-720],[240,130,-130],.8,None,20,cc) for v in sys.argv[4]],sys.argv[2],len(sys.argv[4]))
