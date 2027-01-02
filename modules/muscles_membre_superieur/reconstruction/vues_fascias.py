from vues import *
def g(c,v,lo,hi):return vue(c,v,lo,hi,.5)
def h(c,v,lo,hi):
    F=np.load('/tmp/mus/fascias.npz');n=[k[:-2] for k in F.files if k.endswith(c+'/v')];C=[(.85,.8,.72),(.95,.6,.3),(.4,.8,.95),(.75,.85,.8),(.85,.75,.85),(.9,.85,.6)]
    return rendre([(F[k+'/v'].astype(float),F[k+'/t'].astype(int)) for k in n]+[os_(f'{o}_{c}') for o in('scapula','clavicula','humerus','ulna')],v,lo,hi,.5,None,20,C[:len(n)]+[(.9,.84,.7)]*4)
L=[h('dx',v,[-275,-60,-600],[-50,110,-265]) for v in 'APRL']+[h('sn',v,[45,-60,-590],[265,115,-255]) for v in 'APLR'];planche(L,'/tmp/mus/vf.png',4)
