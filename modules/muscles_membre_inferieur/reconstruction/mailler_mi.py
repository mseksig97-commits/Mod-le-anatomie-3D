"""Muscles du membre inférieur : étiquettes -> maillages dans le repère du modèle. Mêmes règles que mailler_tr.py."""
import sys,os
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,'/tmp/mus')
from mailler_tr import *
import mailler_tr as MT
N_=dict(PSO='psoas_major',ILI='iliacus',GMA='gluteus_maximus',GME='gluteus_medius',GMI='gluteus_minimus',TFL='tensor_fasciae_latae',SAR='sartorius',RF='rectus_femoris',OI='obturatorius_internus',PIR='piriformis',GEM='gemelli',QF='quadratus_femoris',OE='obturatorius_externus',PEC='pectineus',AB='adductor_brevis',AL='adductor_longus',AM='adductor_magnus',GR='gracilis',ST='semitendinosus',SM='semimembranosus',BFL='biceps_femoris_caput_longum',BFS='biceps_femoris_caput_breve',VL='vastus_lateralis',VI='vastus_intermedius',VM='vastus_medialis',
GM='gastrocnemius_caput_mediale',GL='gastrocnemius_caput_laterale',PLA='plantaris',SOL='soleus',POP='popliteus',TA='tibialis_anterior',EDL='extensor_digitorum_longus_et_fibularis_tertius',EHL='extensor_hallucis_longus',FL='fibularis_longus',FB='fibularis_brevis',TP='tibialis_posterior',FDL='flexor_digitorum_longus',FHL='flexor_hallucis_longus',
ABH='abductor_hallucis',QP='quadratus_plantae',FDB='flexor_digitorum_brevis',ADM='abductor_digiti_minimi_pedis',FDMP='flexor_digiti_minimi_brevis_pedis',FHB='flexor_hallucis_brevis',ADH='adductor_hallucis',EDB='extensor_digitorum_brevis_et_hallucis_brevis',LUP='lumbricales_pedis',IOP='interossei_pedis')
CU=list(N_)[:25];JA=list(N_)[25:38];PI=list(N_)[38:]
MTS=[f'os_metatarsi_{i}' for i in range(1,6)];TAR=['calcaneus','os_cuboideum','os_naviculare','os_cuneiforme_mediale','os_cuneiforme_laterale','talus']
O_=dict(PSO=T(12,12)+L_(1,5)+['os_coxae','femur'],GMA=['os_sacrum','os_coxae','femur'],PIR=['os_sacrum','os_coxae','femur'])
for k in CU:O_.setdefault(k,['os_coxae','femur'])
for k in('SAR','GR','ST','BFL','SM'):O_[k]=['os_coxae','femur','tibia']+(['fibula'] if k=='BFL' else [])
for k in('RF','VL','VI','VM','BFS'):O_[k]=['os_coxae','femur','tibia','fibula'] if k=='BFS' else ['os_coxae','femur','tibia']
for k in JA:O_[k]=['tibia','fibula','talus','calcaneus']+(['femur'] if k in('GM','GL','PLA','POP') else [])
for k in PI:O_[k]=TAR+MTS
for f in os.listdir('/tmp/lz'):
    n=f[:-7]
    if n.split('_')[0] in('femur','tibia','fibula','talus','calcaneus') or n.startswith(('os_metat','os_cu','os_nav')):VO[n]=np.load('/tmp/lz/'+f)
MT.OSM=O_;MT.ABIM=[(1970,1988),(2320,2342)]
MIN={'OI','GEM','GMI','PLA','EHL','FL','FDL','EDL','POP','TFL','SAR','GR'}|set(PI)
def un(a):
    c,r,k=a;A=np.load(f'/tmp/mus/n_{r}{c}.npz');N=list(A['noms']);x0,x1,y0,y1,z0,z1=map(int,A['zone']);W=A['W'];m=W==N.index(k)+1
    if not m.any():return None
    s=tuple(slice(max(0,q.start-8),min(d,q.stop+8)) for q,d in zip(nd.find_objects(m.astype('i1'))[0],m.shape));m=np.pad(m[s],3);o=np.array([s[0].start-3+z0,s[1].start-3+y0,s[2].start-3+x0])
    petit=k in PI;f,iso=champ(m,(1.15,1.1,1.1) if k=='FDB' else (.9,.9,.9) if petit else (1.5,1.2,1.2) if k in MIN else (1.8,1.7,1.7),o[0],.9 if petit else 1.6);L,_=nd.label(f>iso);n=np.bincount(L.ravel());n[0]=0
    garde=n>(.03*n.max() if k in('IOP','LUP','ADM') else n.max()-1);f[(L>0)&~garde[L]]=iso-1;perdu=1-n[garde].sum()/n.sum()
    v,t,_,_=marching_cubes(f,iso);p=lisse_t(vers(v,o,c,k),t,8 if petit else 12);q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    if V<0:t=t[:,::-1]
    return f'{N_[k]}_{c}',p.astype('f4'),t.astype('i4'),abs(V)/1000,perdu,int(garde.sum())
if __name__=='__main__':
    J=[(c,r,k) for r,L in(('cu',CU),('ja',JA),('pi',PI)) for k in L for c in('dx','sn')]
    with ProcessPoolExecutor(5) as P:R_=[r for r in P.map(un,J) if r]
    np.savez('/tmp/mus/ventres_mi.npz',**{n+s:x for n,p,t,V,_,_ in R_ for s,x in(('/v',p),('/t',t))})
    for n,p,t,V,e,g in R_:print(n,len(p),'%.1f'%V,'%.1f%%'%(100*e),g)
