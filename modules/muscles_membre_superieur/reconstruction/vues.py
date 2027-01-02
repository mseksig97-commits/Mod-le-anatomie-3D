import sys;sys.path.insert(0,'/tmp/lg')
import numpy as np
from vue import *
M=np.load(sys.argv[1]);COUL=[(.62,.20,.17),(.70,.30,.20),(.55,.16,.20),(.72,.24,.28),(.60,.28,.14),(.50,.2,.14),(.75,.35,.3)]
def m(n):return M[n+'/v'].astype(float),M[n+'/t'].astype(int)
N=[k[:-2] for k in M.files if k.endswith('/v')]
def vue(c,v,lo,hi,pas=.5,sans=(),seul=None):
    n=[k for k in N if (k.endswith(c) or not k[-3]=='_') and not any(s in k for s in sans) and (seul is None or any(s in k for s in seul))];B=[f'{o}_{c}' for o in('scapula','clavicula','humerus','ulna','radius')]
    col=[COUL[N.index(k)//2%7] if not k.startswith(('tendo','apon')) else (.93,.92,.86) for k in n]+[(.9,.84,.7)]*5;return rendre([m(k) for k in n]+[os_(b) for b in B],v,lo,hi,pas,None,20,col)
if __name__=='__main__':
    L=[vue('dx',v,[-290,-70,-640],[-40,110,-250],.6) for v in 'APRL']+[vue('sn',v,[30,-70,-630],[280,110,-240],.6) for v in 'APLR'];planche(L,sys.argv[2],4)
