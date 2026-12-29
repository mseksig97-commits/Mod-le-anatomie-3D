import sys;sys.path.insert(0,'/tmp/cp')
from vue import *
import pickle
O=pickle.load(open('/tmp/cp/c.pkl','rb'));B={'coxae':(['os_coxae','femur'],[70,45,50]),'gleno':(['scapula','humerus'],[42,38,45]),'cubiti':(['humerus','ulna','radius'],[38,38,38]),'talo':(['tibia','fibula','talus','calcaneus'],[38,42,32]),'genus':(['femur','tibia','patella','fibula'],[55,60,60])}
j,c,out,vues=sys.argv[1:5];bn,_=B[j];K=[n for n in O if n.endswith(c) and (j in n or (j=='coxae' and ('acetab' in n or 'zona' in n)) or (j=='gleno' and 'glenoid' in n))]
if len(sys.argv)>5:K=[n for n in K if sys.argv[5] in n]
v=np.concatenate([O[k]['v'] for k in O if j in k and k.endswith(c)]);lo,hi=v.min(0)-7,v.max(0)+7
col=[(.90,.83,.68)]*len(bn)+[(.3,.6,.95) if 'labrum' in k else (.95,.35,.35) if 'zona' in k else (.98,.65,.35) for k in K]
planche([rendre([os_(b+'_'+c) for b in bn]+[(O[k]['v'],O[k]['t']) for k in K],q,lo,hi,.2,None,10,col) for q in vues],out,3)
