import sys;sys.path.insert(0,'/tmp/cp')
from vue import *
import pickle
O=pickle.load(open('/tmp/cp/p.pkl','rb'))
def v(cle,vue,filtre_os,m=8,pas=.2):
    K=[n for n in O if all(c in n for c in cle.split('*'))];q=np.concatenate([O[k]['v'] for k in K]);lo,hi=q.min(0)-m,q.max(0)+m;B=[n for n in NOMS if any(f in n for f in filtre_os)]
    return [rendre([os_(b) for b in B]+[(O[k]['v'],O[k]['t']) for k in K],x,lo,hi,pas,None,10,[(.90,.83,.68)]*len(B)+[(.98,.55,.25)]*len(K)) for x in vue]
if __name__=='__main__':
    ve=['vertebra','occipit','sacrum']
    if len(sys.argv)<2:
     planche(v('zygapophysialis_c','PRL',ve)+v('atlanto','PAR',ve),'/tmp/cp/q1.png',3)
     planche(v('zygapophysialis_t','P',ve)+v('zygapophysialis_l','PRL',ve),'/tmp/cp/q2.png',4)
     planche(v('costae','PRA',['vertebra_tho','costa_']),'/tmp/cp/q3.png',3)
    M=['phalanx','metacarpi','os_','radius','ulna']
    if len(sys.argv)<2 or 'm' in sys.argv[1]:
     planche(sum([v('sterno*'+c,'A',['clavicula','manubrium','costa_01'])+v('acromio*'+c,'AS',['clavicula','scapula'])+v('temporomandibularis*'+c,'R' if c=='dx' else 'L',['mandibula','temporale'],8,.15)+v('temporomandibularis*'+c,'AP',['mandibula'],8,.15) +v('fibularis*'+c,'RAP' if c=='dx' else 'LAP',['tibia','fibula'],10) for c in('_dx','_sn')],[]),'/tmp/cp/q4.png',7)
     planche(sum([v('manus*'+c,'AP',M) for c in('_dx','_sn')],[])+sum([v('radiocarpea*'+c,'AP',M)+v('carpometacarpea*'+c,'AR',M)+v('pisiformis*'+c,'AR',M) for c in('_dx','_sn')],[]),'/tmp/cp/q5.png',4)
     planche(sum([v('pedis*'+c,'SI',M+['talus','calcaneus'])+v('metatarso*'+c,'SI',M)+v('subtalaris*'+c,'RLP',['talus','calcaneus','navic']) for c in('_dx','_sn')],[]),'/tmp/cp/q6.png',7)
