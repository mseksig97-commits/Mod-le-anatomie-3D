import sys;sys.path.insert(0,'/tmp/lg');sys.path.insert(0,'/tmp/mus')
import numpy as np
from vue import *
M={}
for f in sys.argv[2].split(','):
    z=np.load(f);M.update({k:z[k] for k in z.files})
N=[k[:-2] for k in M if k.endswith('/v')];COUL=[(.62,.20,.17),(.80,.36,.22),(.55,.16,.25),(.78,.24,.34),(.62,.36,.14),(.45,.18,.12),(.80,.42,.38)]
def boite(c,main):
    b=[o for o in NOMS if o.endswith(c) and any(s in o for s in(('metacarpi','manus','carp','os_capi','os_ham','os_tra','os_sca','os_lun','os_tri','os_pis','sesamoideum_poll','sesamoideum_ind') if main else ('ulna','radius')))];v=np.concatenate([os_(q)[0] for q in b]);return b,v.min(0),v.max(0)
def vue(c,v,main,sans=(),pas=.5,marge=8):
    b,lo,hi=boite(c,main);bb=set(b)|{o for o in NOMS if o.endswith(c) and any(s in o for s in('ulna','radius','humerus','metacarpi','manus','os_capi','os_ham','os_tra','os_sca','os_lun','os_pis'))}
    bb=sorted(bb);n=[k for k in N if k.endswith(c) and not any(s in k for s in sans)]
    fib=('tendo','apon','fascia','retin','vagina');col=[(.93,.92,.86) if k.startswith(fib) else COUL[i%7] for i,k in enumerate(n)]+[(.9,.84,.7)]*len(bb)
    return rendre([(M[k+'/v'].astype(float),M[k+'/t'].astype(int)) for k in n]+[os_(q) for q in bb],v,lo-marge,hi+marge,pas,None,20,col)
if __name__=='__main__':
    main=sys.argv[3]=='main';sans=sys.argv[5].split(',') if len(sys.argv)>5 and sys.argv[5] else ();pas=float(sys.argv[6]) if len(sys.argv)>6 else (.3 if main else .5)
    L=[vue(c,v,main,sans,pas,8 if main else 25) for c in sys.argv[4].split(',') for v in 'APRL'];planche(L,sys.argv[1],4)
