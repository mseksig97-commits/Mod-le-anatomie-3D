"""Table des muscles (côté droit et ligne médiane) : ventres, attaches, réglages ; le côté gauche reçoit les mêmes pièces, portées par ses os."""
import sys,re,time,numpy as np
sys.path[:0]=['/tmp/mu']
from unite import *
from sym import reporter
S={}
for d in('a12','a13','a14','a15'):S.update({k:x for k,x in np.load(f'/tmp/mus/{d}/maillages.npz').items() if k[-2:] in('/v','/t')})
for f,g in(('ventres',lambda n:'musculus_'+n),('tendons',lambda n:n)):S.update({g(k):x for k,x in np.load(f'/tmp/mus/{f}.npz').items()})
def PT(n):
    for k in(n,n+'_dx','tendo_'+n+'_dx','tendo_musculi_'+n+'_dx','tendo_'+n):
        if k+'/v' in S:return S[k+'/v'].astype(float),S[k+'/t'].astype(np.int64)
    raise KeyError(n)
def P(n):
    for k in(n,n+'_dx','musculus_'+n+'_dx','musculi_'+n+'_dx','tendo_'+n+'_dx','tendo_musculi_'+n+'_dx','venter_'+n+'_dx','musculi_'+n):
        if k+'/v' in S:return S[k+'/v'].astype(float),S[k+'/t'].astype(np.int64)
    raise KeyError(n)
OSD=[b for b in BN if not b.endswith('_sn')]
def os_re(r):return [b for b in OSD if re.search(r,b)]
HAUT,BAS,MED,LAT,ANT,POST=np.array([[0,0,1],[0,0,-1],[1,0,0],[-1,0,0],[0,-1,0],[0,1,0]],float)
def bout(q,d,pct):
    s=q@np.asarray(d,float);return s>=np.percentile(s,100-pct)
def pres(q,bones,d):
    T=cKDTree(q);R=[]
    for b in bones:
        w=BV[b]
        if (w.min(0)>q.max(0)+d).any() or (w.max(0)<q.min(0)-d).any():continue
        R.append(w[T.query(w,distance_upper_bound=d)[0]<d])
    return np.concatenate(R) if R else np.zeros((0,3))
def T(n,b,bones,**k):return lambda v:dict(bout=b,tendon=PT(n),pied=pres(PT(n)[0],os_re(bones),1.8),nom=n,**k)
def N(n,b,bones,**k):return lambda v:dict(bout=b,tendon=PT(n),pied=pres(PT(n)[0],os_re(bones),2.6),nappe=1,nom=n,**k)
def C(b,bones,d=5.,part=None,an=None,**k):
    def f(v):
        w=v
        if part is not None:w=v[bout(v,*part)]
        q=pres(w,os_re(bones),d)
        if len(q)<20:print('  peu de contact',b,bones,len(q))
        return dict(bout=b,pied=q,portee=d+8,**({} if an is None or len(q)<20 else dict(ancre=q[bout(q,*an)],ra=4.)),**k)
    return f
def E(b,d,pct=4,src=None,**k):return lambda v:dict(bout=b,libre=1,pied=(lambda q:q[bout(q,d,pct)])(v if src is None else PT(src)[0]),teinte=k.pop('teinte',.01),**k)
def Z(b,os,*la,garde=None,an=None,**k):
    def f(v):
        q=zone(os+'_dx',*la,garde=garde);return dict(bout=b,pied=q,**({} if an is None else dict(ancre=q[bout(q,*an)])),**k)
    return f
def part(i,*N_):return (i,N_)
FC=('pronator_teres','flexor_carpi_radialis','flexor_digitorum_superficialis','flexor_carpi_ulnaris');EC=('extensor_carpi_radialis_brevis','extensor_digitorum','extensor_digiti_minimi','extensor_carpi_ulnaris');IJ=('semitendinosus','biceps_femoris_caput_longum','semimembranosus');IP=('iliacus','psoas_major');DI=('anterior_musculi_digastrici','posterior_musculi_digastrici')
pF=lambda i:T('flexorius_communis','o','humerus',part=(i,FC),apo=45);pE=lambda i:T('extensorius_communis','o','humerus',part=(i,EC),apo=50);pI=lambda i:T('ischiocrurales','o','coxae',part=(i,IJ),apo=60)
M={}
def m(nom,*a,v=None,**k):M[nom]=(v or [nom],a,k)
def claviers(v):
    c=BV['clavicula_dx'];a=np.abs(c[:,0]);return dict(bout='o',portee=26,pied=c[(a>a.max()-np.ptp(a)*.36)&(norm_('clavicula_dx')[:,1]<-.35)])
sc=BV['scapula_dx']
# épaule et bras
m('deltoideus',Z('o','scapula','Spina scapulae','Acromion','Angulus acromii',garde=lambda v,n:((n[:,1]>.1)|(np.abs(n[:,0])>.6)|(n[:,1]<-.2))&(np.abs(v[:,0])>np.abs(sc[:,0]).min()+28),portee=24),claviers,Z('i','humerus','Tuberositas deltoidea',blanc=1,prof=3,apo=30),L=14,l=1.5,ferme=15)
for n,z,a,L_,l_ in(('supraspinatus','Fossa supraspinata',22,11,1.3),('infraspinatus','Fossa infraspinata',30,14,1.8),('subscapularis','Fossa subscapularis',22,11,1.3)):m(n,Z('o','scapula',z,an=(MED,22),portee=16),T(n,'i','humerus',apo=a),L=L_,l=l_)
m('teres_minor',C('o','scapula',3.5),T('teres_minor','i','humerus',apo=18),L=11,l=1.3)
m('teres_major',lambda v:dict(bout='o',portee=26,pied=zone('scapula_dx','Angulus inferior scapulae',r=9,garde=lambda v,n:n[:,1]>0)),T('teres_major','i','humerus',apo=25),L=11,l=1.3)
m('coracobrachialis',T('coracobrachialis','o','scapula',apo=22),C('i','humerus',3.,(BAS,50)),L=11,l=1.3)
m('biceps_brachii',T('biceps_brachii_caput_longum','o','scapula',apo=25),T('biceps_brachii_caput_breve','o','scapula',apo=35),T('biceps_brachii_distalis','i','radius',apo=45,cote=(0,-1,0)),L=15,l=1.3,ferme=1.2)
m('brachialis',C('o','humerus',2.5,(HAUT,75),(HAUT,12)),Z('i','ulna','Tuberositas ulnae',blanc=1,prof=4,apo=40,cote=(0,-1,-.3)),L=15,l=1.4)
tb=['triceps_brachii_caput_'+x for x in('longum','laterale','mediale')]
m('triceps_brachii',T('triceps_brachii_caput_longum','o','scapula',apo=30),C('o','humerus',2.5,(HAUT,85),(HAUT,12)),T('tendo_triceps_brachii','i','ulna',apo=110,cote=(0,1,0)),v=tb,chefs=1,L=15,l=1.4)
m('anconeus',T('anconeus','o','humerus',apo=14),C('i','ulna',3.),L=7)
# avant-bras
A=dict(L=11,l=1.1,ferme=1.4)
m('pronator_teres',pF(0),T('pronator_teres','i','radius',apo=20),**A)
m('flexor_carpi_radialis',pF(1),T('flexor_carpi_radialis','i','metacarpi_[23]',apo=45),**A)
m('flexor_digitorum_superficialis',pF(2),C('o','radius',3.,(HAUT,60),(HAUT,40)),*[T(f'flexor_digitorum_superficialis_{i}','i','phalanx_media',apo=30) for i in(2,3,4,5)],**A)
m('flexor_carpi_ulnaris',pF(3),C('o','ulna',3.,(HAUT,60),(HAUT,30)),T('flexor_carpi_ulnaris','i','pisiforme',apo=60),**A)
m('flexor_digitorum_profundus',C('o','ulna',3.5,(HAUT,85),(HAUT,25)),*[T(f'flexor_digitorum_profundus_{i}','i','phalanx_distalis',apo=35) for i in(2,3,4,5)],**A)
m('flexor_pollicis_longus',C('o','radius',3.5,(HAUT,80),(HAUT,30)),T('flexor_pollicis_longus','i','phalanx_distalis',apo=45),**A)
m('pronator_quadratus',C('o','ulna',4.),C('i','radius',4.),L=7)
m('brachioradialis',C('o','humerus',4.,None,(HAUT,40)),T('brachioradialis','i','radius',apo=55),**A)
m('extensor_carpi_radialis_longus',C('o','humerus',4.,None,(HAUT,60)),T('extensor_carpi_radialis_longus','i','metacarpi_2',apo=45),**A)
m('extensor_carpi_radialis_brevis',pE(0),T('extensor_carpi_radialis_brevis','i','metacarpi_3',apo=45),**A)
m('extensor_digitorum',pE(1),*[T(f'extensor_digitorum_{i}','i','phalanx_(media|distalis)',apo=35) for i in(2,3,4,5)],**A)
m('extensor_digiti_minimi',pE(2),T('extensor_digiti_minimi','i','phalanx',apo=25),**A)
m('extensor_carpi_ulnaris',pE(3),T('extensor_carpi_ulnaris','i','metacarpi_5',apo=40),**A)
m('supinator',C('o','humerus|ulna',4.),C('i','radius',3.,(LAT,60),(BAS,60)),L=6)
m('abductor_pollicis_longus_et_extensor_pollicis_brevis',C('o','ulna|radius',3.5,(HAUT,75),(HAUT,35)),T('abductor_pollicis_longus','i','metacarpi_1|trapezium',apo=25),T('extensor_pollicis_brevis','i','phalanx_proximalis',apo=25),**A)
m('extensor_pollicis_longus',C('o','ulna',4.,(HAUT,75),(HAUT,40)),T('extensor_pollicis_longus','i','phalanx_distalis',apo=25),**A)
m('extensor_indicis',C('o','ulna',4.,(HAUT,75),(HAUT,40)),T('extensor_indicis','i','phalanx',apo=20),**A)
# main
B=dict(L=5,l=.9,ferme=1.2)
m('abductor_pollicis_brevis',C('o','scaphoideum|trapezium',6.,(HAUT,40)),T('abductor_pollicis_brevis','i','phalanx|sesam',apo=8),**B)
m('flexor_pollicis_brevis',C('o','trapezium|trapezoideum|capitatum',6.,(HAUT,40)),T('flexor_pollicis_brevis','i','phalanx|sesam',apo=8),**B)
m('opponens_pollicis',C('o','trapezium',6.),C('i','metacarpi_1',4.),**B)
m('adductor_pollicis',C('o','metacarpi_3|capitatum',5.),T('adductor_pollicis','i','phalanx',apo=9),**B)
m('abductor_digiti_minimi_manus',C('o','pisiforme',6.,(HAUT,40)),T('abductor_digiti_minimi_manus','i','phalanx',apo=9),**B)
m('flexor_digiti_minimi_brevis_manus',C('o','hamatum',7.,(HAUT,40)),T('flexor_digiti_minimi_brevis_manus','i','phalanx',apo=9),**B)
m('opponens_digiti_minimi_manus',C('o','hamatum',7.,(HAUT,40)),C('i','metacarpi_5',4.),**B)
for i in(1,2,3,4):
    m(f'interosseus_dorsalis_manus_{i}',C('o',f'metacarpi_[{i}{i+1}]',3.,(HAUT,80),(HAUT,45)),T(f'interosseus_dorsalis_manus_{i}','i','phalanx',apo=9),**B)
    m(f'lumbricalis_manus_{i}',E('o',HAUT,8,teinte=2.),T(f'lumbricalis_manus_{i}','i','phalanx',apo=8),L=5,l=.8,ferme=1.)
for i,k in((1,2),(2,4),(3,5)):m(f'interosseus_palmaris_{i}',C('o',f'metacarpi_{k}',3.,(HAUT,80),(HAUT,45)),T(f'interosseus_palmaris_{i}','i','phalanx',apo=9),**B)
# tronc vers l'épaule
G=dict(L=14,l=1.5,ferme=3)
m('trapezius',N('aponeurosis_musculi_trapezii','o','vertebra|occip'),T('trapezii_pars_descendens','o','occip'),C('o','vertebra',8.,(MED,15)),C('i','clavicula|scapula',6.),**G)
m('levator_scapulae',T('levator_scapulae','o','cervic',apo=18),C('i','scapula',6.,(BAS,40)),L=11,l=1.3)
m('rhomboideus_major_et_minor',C('o','vertebra',10.,(MED,20)),C('i','scapula',7.,(LAT,20)),**G)
m('serratus_anterior',C('o','costa',4.5,(ANT,45)),C('i','scapula',7.,(POST,30)),**G)
m('latissimus_dorsi',C('o','vertebra|coxae',10.,(MED,25)),N('fascia_thoracolumbalis','o','vertebra|sacrum|coxae'),E('o',(.5,.2,-.9),6,teinte=7.),T('latissimus_dorsi','i','humerus',apo=30),L=14,l=1.5,ferme=2,fventre=16)
m('pectoralis_major',C('o','corpus_st|manub|cartilago|clavicula',7.,None),T('pectoralis_major','i','humerus',apo=22),L=14,l=1.6,ferme=6)
m('pectoralis_minor',C('o','costa|cartilago',5.,(BAS,45)),T('pectoralis_minor','i','scapula',apo=20),L=11,l=1.3)
m('subclavius',T('subclavius','o','costa|cartilago',apo=10),C('i','clavicula',4.),L=7)
# tronc
m('obliquus_externus_abdominis',C('o','costa',4.,(HAUT,60)),N('aponeurosis_musculi_obliqui_externi_abdominis','i','xx'),N('lamina_anterior_vaginae_musculi_recti_abdominis','i','xiph|coxae'),E('i',MED,7,'lamina_anterior_vaginae_musculi_recti_abdominis'),C('i','coxae',7.,(BAS,20)),**G)
m('obliquus_internus_abdominis',C('o','coxae',7.,(BAS,25)),E('o',POST,4,teinte=5.),C('i','costa|cartilago',6.,(HAUT,25)),N('aponeurosis_musculi_obliqui_interni_abdominis','i','xx'),E('i',(1,-.4,0),6,'aponeurosis_musculi_obliqui_interni_abdominis'),**G,garde=2.)
m('transversus_abdominis',C('o','costa|cartilago|coxae',5.),E('o',POST,4,teinte=5.),N('aponeurosis_musculi_transversi_abdominis','i','xx'),E('i',(1,-.4,0),6,'aponeurosis_musculi_transversi_abdominis'),**G)
m('rectus_abdominis',C('o','cartilago|costa|xiph',7.,(HAUT,15)),T('recti_abdominis','i','coxae',apo=20),v=['rectus_abdominis','intersectiones_tendineae_musculi_recti_abdominis'],bandes='intersectiones_tendineae_musculi_recti_abdominis',**G)
m('quadratus_lumborum',C('o','coxae',8.,(BAS,20)),C('i','costa|vertebra',6.,(HAUT,75),(HAUT,30)),L=11,l=1.4)
AE=('longissimus_thoracis','iliocostalis','transversospinales')
m('iliocostalis',N('aponeurosis_erectoris_spinae','o','sacrum|coxae',part=(1,AE)),C('o','sacrum|coxae',9.,(BAS,15)),C('i','costa',5.,(HAUT,70),(HAUT,25)),**G)
m('longissimus_thoracis',N('aponeurosis_erectoris_spinae','o','sacrum|coxae|lumb',part=(0,AE)),C('o','sacrum|coxae',9.,(BAS,15)),C('i','costa|vertebra',5.,(HAUT,70),(HAUT,25)),**G)
m('spinalis_thoracis',C('o','vertebra',5.,(BAS,40),(BAS,60)),C('i','vertebra',5.,(HAUT,40),(HAUT,60)),L=11,l=1.3)
m('transversospinales',C('o','sacrum|coxae|vertebra',4.,(BAS,40),(BAS,20)),C('i','vertebra',4.,(HAUT,60),(HAUT,10)),**G)
m('serratus_posterior_inferior',N('aponeurosis_musculi_serrati_posterioris_inferioris','o','vertebra'),E('o',MED,5,'aponeurosis_musculi_serrati_posterioris_inferioris'),C('i','costa',5.,(LAT,40)),L=9,l=.9,ferme=1.)
m('levator_ani',C('o','coxae',6.),C('i','coccyg|sacrum',14.),E('i',MED,6,teinte=3.),L=7)
m('coccygeus',C('o','coxae',9.),C('i','coccyg|sacrum',14.),L=6)
# hanche et cuisse
m('gluteus_maximus',C('o','coxae|sacrum|coccyg',9.,((1,.4,.7),35)),T('gluteus_maximus','i','femur',apo=30),L=15,l=1.6,ferme=3)
m('gluteus_medius',C('o','coxae',5.,None,(HAUT,40)),T('gluteus_medius','i','femur',apo=30),L=13,l=1.5)
m('gluteus_minimus',C('o','coxae',5.,None,(HAUT,40)),T('gluteus_minimus','i','femur',apo=28),L=11,l=1.3)
m('piriformis',C('o','sacrum',7.),T('piriformis','i','femur',apo=22),L=9)
m('obturatorius_internus',C('o','coxae',4.,None,(MED,50)),T('obturatorius_internus','i','femur',apo=15),L=8)
m('gemelli',C('o','coxae',6.,(MED,40)),T('gemelli','i','femur',apo=8),L=6)
m('obturatorius_externus',C('o','coxae',4.,(MED,75)),T('obturatorius_externus','i','femur',apo=14),L=8)
m('quadratus_femoris',C('o','coxae',8.),C('i','femur',7.),L=7)
m('tensor_fasciae_latae',T('tensor_fasciae_latae','o','coxae',apo=12),E('i',BAS,5,teinte=12.),L=11)
m('iliacus',C('o','coxae',4.,None,(HAUT,35)),T('iliopsoas','i','femur',part=(0,IP),apo=30),L=13,l=1.4)
m('psoas_major',C('o','vertebra',5.,None,(HAUT,45)),T('iliopsoas','i','femur',part=(1,IP),apo=45),L=15,l=1.4)
m('sartorius',T('sartorius_proximalis','o','coxae',apo=12),T('sartorius_distalis','i','tibia',apo=25),L=15,l=1.2)
m('gracilis',T('tendo_gracilis','o','coxae',apo=22),T('gracilis_distalis','i','tibia',apo=30),L=15,l=1.2)
m('pectineus',T('pectineus','o','coxae',apo=10),C('i','femur',9.),L=10,l=1.3)
m('adductor_longus',T('adductor_longus','o','coxae',apo=22),C('i','femur',15.,(LAT,30)),L=13,l=1.4)
m('adductor_brevis',T('adductor_brevis','o','coxae',apo=12),C('i','femur',8.,(LAT,30)),L=11,l=1.3)
m('adductor_magnus',T('tendo_adductor_magnus','o','coxae',apo=16),C('i','femur',8.,(LAT,45)),T('adductor_magnus_distalis','i','femur',apo=45),L=15,l=1.5)
m('semitendinosus',pI(0),T('semitendinosus_distalis','i','tibia',apo=40),L=15,l=1.3)
m('semimembranosus',pI(2),T('semimembranosus','i','tibia',apo=40),L=15,l=1.4)
m('biceps_femoris_caput_longum',pI(1),T('biceps_femoris','i','fibula',apo=80,cote=(-1,.6,0)),L=15,l=1.4)
m('biceps_femoris_caput_breve',C('o','femur',8.,None,(HAUT,40)),T('biceps_femoris','i','fibula',apo=45,cote=(-1,.6,0)),L=13,l=1.3)
m('quadriceps_femoris',T('rectus_femoris_proximalis','o','coxae',apo=60),C('o','femur',4.,(HAUT,85),(HAUT,14)),T('quadriceps_femoris','i','patella',apo=85,cote=(0,-1,0)),v=['rectus_femoris','vastus_lateralis','vastus_medialis','vastus_intermedius'],chefs=1,commun=95.,L=16,l=1.5)
# jambe
m('triceps_surae',T('gastrocnemius','o','femur',apo=45),C('o','tibia|fibula',6.,(HAUT,60),(HAUT,40)),T('calcaneus','i','calcaneus',apo=48,cote=(0,1,0)),v=['gastrocnemius_caput_laterale','gastrocnemius_caput_mediale','soleus'],chefs=1,commun=205.,L=15,l=1.4)
m('plantaris',T('plantaris_proximalis','o','femur',apo=10),T('tendo_plantaris','i','calcaneus',apo=15),L=9,ferme=1.2)
m('popliteus',T('popliteus','o','femur',apo=14),C('i','tibia',4.),L=8)
m('tibialis_anterior',C('o','tibia|fibula',3.5,(HAUT,75),(HAUT,25)),T('tibialis_anterior','i','cuneiforme_med|metatarsi_1',apo=80,cote=(0,-1,0)),**A)
m('extensor_hallucis_longus',C('o','fibula|tibia',4.5,(HAUT,80),(HAUT,40)),T('extensor_hallucis_longus','i','phalanx_distalis_pedis_1',apo=50,cote=(0,-1,0)),**A)
m('extensor_digitorum_longus_et_fibularis_tertius',C('o','tibia|fibula',4.,(HAUT,80),(HAUT,25)),T('extensor_digitorum_longus_et_fibularis_tertius','i','phalanx_(media|distalis)|metatarsi_5',apo=55,cote=(0,-1,0)),**A)
m('fibularis_longus',C('o','fibula|tibia',4.,(HAUT,80),(HAUT,30)),T('fibularis_longus','i','metatarsi_1|cuneiforme_med',apo=70,cote=(-1,0,0)),**A)
m('fibularis_brevis',C('o','fibula',4.,(HAUT,85),(HAUT,40)),T('fibularis_brevis','i','metatarsi_5',apo=40),**A)
m('flexor_digitorum_longus',C('o','tibia',4.,(HAUT,80),(HAUT,35)),T('flexor_digitorum_longus','i','phalanx_.*distalis',apo=40),**A)
m('flexor_hallucis_longus',C('o','fibula',4.,(HAUT,80),(HAUT,35)),T('flexor_hallucis_longus','i','phalanx_distalis_pedis_1',apo=45),**A)
m('tibialis_posterior',C('o','tibia|fibula',4.,(HAUT,85),(HAUT,30)),T('tibialis_posterior','i','navic|cuneif',apo=55),**A)
# pied
m('abductor_hallucis',C('o','calcaneus',6.,(POST,40)),T('abductor_hallucis','i','phalanx|sesam',apo=20),**B)
m('flexor_digitorum_brevis',C('o','calcaneus',7.,(POST,40)),T('flexor_digitorum_brevis','i','phalanx_media',apo=18),**B)
m('abductor_digiti_minimi_pedis',C('o','calcaneus',7.,(POST,40)),T('abductor_digiti_minimi_pedis','i','phalanx',apo=18),**B)
m('quadratus_plantae',C('o','calcaneus',5.,(POST,60)),E('i',ANT,8,teinte=4.),**B)
m('lumbricales_pedis',E('o',POST,10,teinte=2.),T('lumbricales_pedis','i','phalanx',apo=7),L=5,l=.8,ferme=1.)
m('interossei_pedis',C('o','metatarsi',3.,(POST,75),(POST,40)),T('interossei_pedis','i','phalanx',apo=8),L=5,l=.8,ferme=1.)
m('flexor_hallucis_brevis',C('o','cuboid|cuneif',7.,(POST,40)),T('flexor_hallucis_brevis','i','phalanx|sesam',apo=9),**B)
m('adductor_hallucis',C('o','cuboid|cuneif|metatarsi_[2345]',5.,(POST,60)),T('adductor_hallucis','i','phalanx|sesam',apo=9),**B)
m('flexor_digiti_minimi_brevis_pedis',C('o','metatarsi_5|cuboid',5.,(POST,50)),T('flexor_digiti_minimi_brevis_pedis','i','phalanx',apo=9),**B)
m('extensor_digitorum_brevis_et_hallucis_brevis',C('o','calcaneus',6.,(POST,40)),T('extensor_digitorum_brevis_et_hallucis_brevis','i','phalanx',apo=14),**B)
# cou et nuque
K=dict(L=9,l=1.1)
m('sternocleidomastoideus',T('sternocleidomastoidei','o','manub|clavic',apo=28),T('sternocleidomastoidei','i','temporale|occip',apo=22),L=13,l=1.2)
m('semispinalis_capitis',C('o','vertebra',5.,(BAS,60),(BAS,40)),T('semispinalis_capitis','i','occip',apo=16),L=11,l=1.2)
m('splenius_capitis_et_cervicis',C('o','vertebra',10.,(BAS,60)),E('o',(1,.3,-1),6,teinte=3.),T('splenii_capitis_et_cervicis','i','temporale|occip',apo=14),L=11,l=1.2)
m('longissimus_capitis_et_cervicis',E('o',BAS,6,teinte=2.),T('longissimi_capitis_et_cervicis','i','temporale|cervicalis_[2-5]',apo=16),**K)
m('longus_capitis',T('longi_capitis','o','cervicalis_[3-6]',apo=9),T('longi_capitis','i','occip|sphen',apo=9),**K)
m('longus_colli',C('o','vertebra',4.,(BAS,40),(BAS,40)),C('i','vertebra',4.,(HAUT,40),(HAUT,30)),**K)
m('rectus_capitis_posterior_major',T('recti_capitis_posterioris_majoris','o','cervic',apo=6),T('recti_capitis_posterioris_majoris','i','occip',apo=6),L=6)
m('rectus_capitis_posterior_minor',T('recti_capitis_posterioris_minoris','o','cervic',apo=5),C('i','occip',5.,(HAUT,50)),L=5)
m('obliquus_capitis_inferior',T('obliqui_capitis_inferioris','o','cervicalis_2',apo=6),T('obliqui_capitis_inferioris','i','cervicalis_1',apo=6),L=6)
m('obliquus_capitis_superior',T('obliqui_capitis_superioris','o','cervic',apo=6),C('i','occip',5.),L=6)
m('scalenus_anterior',T('scaleni_anterioris','o','cervic',apo=9),T('scaleni_anterioris','i','costa',apo=14),**K)
m('scalenus_medius_et_posterior',T('scaleni_medii_et_posterioris','o','cervic',apo=9),T('scaleni_medii_et_posterioris','i','costa',apo=14),**K)
m('sternohyoideus_et_sternothyroideus',T('tendines_musculorum_sternohyoidei_et_sternothyroidei','o','manub|clavic|cartilago_costa',apo=7),T('tendines_musculorum_sternohyoidei_et_sternothyroidei','i','hyoid',apo=5),**K)
m('thyrohyoideus',E('o',BAS,8,teinte=2.),T('thyrohyoidei','i','hyoid',apo=4),L=5)
m('inferior_musculi_omohyoidei',T('ventris_inferioris_musculi_omohyoidei','o','scapula',apo=10),T('intermedius_musculi_omohyoidei','i','xx',apo=8),E('i',MED,10,'tendo_intermedius_musculi_omohyoidei'),L=7,ferme=1.4)
m('posterior_musculi_digastrici',T('ventris_posterioris_musculi_digastrici','o','temporale',apo=8),T('intermedius_musculi_digastrici','i','xx',part=(1,DI),apo=10),E('i',(1,-1,-.3),12,'tendo_intermedius_musculi_digastrici'),L=7,ferme=1.4)
m('anterior_musculi_digastrici',T('ventris_anterioris_musculi_digastrici','i','mandib',apo=6),T('intermedius_musculi_digastrici','o','xx',part=(0,DI),apo=10),E('o',(-1,1,0),12,'tendo_intermedius_musculi_digastrici'),L=7,ferme=1.4)
m('mylohyoideus',C('o','mandib',5.),C('i','hyoid',14.),E('i',MED,6,teinte=2.),L=6)
m('hyoglossus',T('hyoglossi','o','hyoid',apo=5),E('i',HAUT,8,teinte=.01),L=6)
m('masseter',T('masseteris','o','zygom|temporale|maxilla',apo=28,cote=(-1,-.5,0)),C('i','mandib',5.,(BAS,60)),L=9,l=1.2)
m('temporalis',C('o','temporale|parietale|frontale|sphen',5.,(HAUT,85),(HAUT,35)),T('temporalis','i','mandib',apo=32,cote=(-1,0,0)),L=11,l=1.4)
m('pterygoideus_lateralis',T('pterygoidei_lateralis','o','sphen',apo=6),T('pterygoidei_lateralis','i','mandib',apo=6),L=6)
m('pterygoideus_medialis',C('o','sphen|palat|maxilla',5.),C('i','mandib',5.),L=7)
REG=[('avb','radius|ulna|scaph|lunat|triquet|pisif|trapez|capitat|hamat|metacarp|manus|pollicis'),('hum','humerus'),('jambe','femur|tibia|fibula|patella|talus|calcan|navic|cuneif|cuboid|metatars|pedis|hallucis'),('cein','scapula|clavicula'),('tronc','vertebra|costa|cartilago_costa|manub|corpus|xiph|sacrum|coccyg|coxae')]
def region(b):return next((r for r,e in REG if re.search(e,b)),'tete')
def porteurs(vv,pieds,d=35,tous=False):
    """os qui portent une pièce : proches d'elle, et d'une région où elle s'attache (sans cela, la main proche du ventre entraînait le droit de l'abdomen)"""
    pr=[b for b in OSD if cKDTree(vv[::20]).query(BV[b][::10])[0].min()<d];q=np.concatenate([p for p in pieds if len(p)] or [vv]);R={region(b) for b in OSD if cKDTree(q).query(BV[b][::4])[0].min()<4}
    B_={'avb','hum','cein'};ok=(B_-({'avb'}-R)) if R<=B_ else {'tronc','tete','jambe'}|R
    if tous:return [b for b in OSD if region(b) in ok and cKDTree(vv[::40]).query(BV[b][::20])[0].min()<150]
    return [b for b in pr if region(b) in ok] or pr
CO=None
def un(a):
    nom,c=a;t0=time.time();vn,at,kw=M[nom];kw=dict(kw);ch=kw.pop('chefs',None);V=[P(x) for x in vn];vv=np.concatenate([v for v,_ in V]);AT=[f(vv) for f in at];AT=[x for x in AT if len(x['pied']) or x.get('tendon')]
    for x in AT:
        if x.get('part'):x['part']=(x['part'][0],[P(y) for y in x['part'][1]])
    if kw.get('bandes'):                                       # intersections du droit de l'abdomen : bandes en zigzag aux quatre hauteurs lues sur les coupes, à droite
        x=np.arange(vv[:,0].min(),vv[:,0].max(),.5);tri=np.abs((x/11)%1-.5)*4-1;kw['bandes']=np.concatenate([np.stack([x,np.full(len(x),np.median(vv[np.abs(vv[:,2]-z)<6,1])),z+3*tri+e],1) for z in(-557,-608,-706,-781) for e in np.arange(-2,2.1,.5)])
    if c=='sn':
        L=porteurs(vv,[x['pied'] for x in AT]);LL=porteurs(vv,[x['pied'] for x in AT],tous=True);rp=lambda p:reporter(p,L,loin=LL) if len(p) else p
        for x in AT:
            tl=[b for b in OSD if x.get('tendon') and region(b) in {region(c) for c in L} and cKDTree(x['tendon'][0][::5]).query(BV[b][::10])[0].min()<30] or L;r2=lambda p,tl=tl:reporter(p,tl,loin=LL) if len(p) else p
            for q in('pied','ancre'):
                if x.get(q) is not None:x[q]=r2(x[q])
            if x.get('tendon'):x['tendon']=(r2(x['tendon'][0]),x['tendon'][1][:,::-1])
            if x.get('part'):x['part']=(x['part'][0],[(reporter(v,tl,loin=LL),t[:,::-1]) for v,t in x['part'][1]])
            if x.get('cote') is not None:x['cote']=np.array(x['cote'],float)*[-1,1,1]
        V=[(rp(v),t[:,::-1]) for v,t in V]
        if kw.get('bandes') is not None:kw['bandes']=rp(kw['bandes'])
    # un bout sans os ni limite : on prend l'extrémité libre
    mu=Muscle(nom,V,AT,**kw);R=[]
    for n,f in(mu.chefs(V,vn) if ch else [(nom,None)]):
        w,t=mu.maillage(f);w,t=alleger(w,t);T_,p=mu.attributs(w,normales(w,t));pre=next(k for k in S if k.endswith('_dx/v') and re.fullmatch('(musculus|musculi|venter)_'+n+'_dx/v',k))[:-5];R.append((f'{pre}_{c}',w,t,T_,p,mu.lo,(mu.f if f is None else f).astype('f2'),mu.ame))
    return nom,R,time.time()-t0
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor,as_completed
    import os
    noms=[n for n in M if re.search(sys.argv[2],n)] if len(sys.argv)>2 else list(M);cs=sys.argv[3].split(',') if len(sys.argv)>3 else ['dx','sn'];os.makedirs(sys.argv[1],exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[4]) if len(sys.argv)>4 else 3,max_tasks_per_child=6) as X:
        F={X.submit(un,(n,c)):(n,c) for n in noms for c in cs}
        for f in as_completed(F):
            try:nom,R,dt=f.result()
            except Exception as e:print('ECHEC',F[f],repr(e)[:300],flush=True);continue
            for n,v,t,T_,p,lo,g,am in R:
                q=v[t];vol=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6000;np.savez(f'{sys.argv[1]}/{n}.npz',v=v.astype('f4'),t=t,T=T_.astype('f4'),p=p.astype('f4'),lo=lo,f=g,ame=am);S_=S.get(n+'/v');q0=S_[S[n+'/t']].astype(float) if S_ is not None else None
                print(n,len(t),'%.1f cm3 (avant %.1f) %.0fs'%(vol,abs(np.einsum('ij,ij->',q0[:,0],np.cross(q0[:,1],q0[:,2])))/6000,dt),flush=True)
