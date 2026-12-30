"""Fiche standard par muscle (onze rubriques). Usage : fiches_standard.py <dépôt> <epais.npz> <portions.npz> <reliefs.json> <compris.json> <fiches.json pour la page>
Mesures : prises sur le modèle. Origine et terminaison : texte de structures.json. Architecture : Ruggiero et al. 2016, une seule personne. Rien de trouvé : null."""
import sys,re,json,numpy as np
sys.path[:0]=['/tmp/mu']
from pathlib import Path
from scipy.spatial import cKDTree as K
from concurrent.futures import ProcessPoolExecutor
R=Path(sys.argv[1]);C=dict(np.load(sys.argv[2]));OS=dict(np.load('/tmp/ep/lisse.npz'))
# Tableaux 2 et 3 : angle de pennation (degrés) et longueur des fascicules (cm), à la longueur optimale
A='''anconeus 0 2.1|brachialis 0 4.5|brachioradialis 0 7.3|coracobrachialis 0 8.8|extensor_carpi_radialis_brevis 11.5 6.3|extensor_carpi_radialis_longus 0 9.0|extensor_carpi_ulnaris 0 2.3|extensor_digiti_minimi 0 3.1|extensor_indicis 0 4.7|extensor_pollicis_longus 0 3.2|flexor_carpi_radialis 0 6.8|flexor_carpi_ulnaris 3.1 7.0|flexor_pollicis_longus 10.1 4.7|infraspinatus 17.5 4.2|latissimus_dorsi 21.8 6.7|pectoralis_major 39.2 9.1|pectoralis_minor 11.8 9.0|pronator_quadratus 0 2.3|pronator_teres 0 3.4|serratus_anterior 16.8 3.1|subscapularis 15.5 3.8|supinator 0 2.3|supraspinatus 0 5.0|teres_major 0 3.6|teres_minor 0 3.7|trapezius 43.5 5.0|triceps_brachii_caput_laterale 0 4.7|triceps_brachii_caput_longum 0 5.2|triceps_brachii_caput_mediale 0 3.2|adductor_brevis 0 7.5|adductor_longus 0 5.3|adductor_magnus 0 14.9|biceps_femoris_caput_longum 6.1 10.2|biceps_femoris_caput_breve 24.5 13.7|extensor_hallucis_longus 12.2 6.4|flexor_digitorum_longus 12.0 5.3|flexor_hallucis_longus 15.9 4.0|gastrocnemius_caput_laterale 6.7 9.6|gastrocnemius_caput_mediale 14.4 9.0|gluteus_maximus 0 12.6|gluteus_medius 53.0 6.1|gracilis 0 19.6|iliacus 0 9.0|obturatorius_externus 26.8 5.9|obturatorius_internus 15.5 5.4|pectineus 0 8.5|fibularis_brevis 0 3.3|fibularis_longus 25.1 3.3|piriformis 7.2 6.3|plantaris 6.1 4.4|popliteus 0 3.0|psoas_major 18.5 10.6|quadratus_femoris 0 4.6|rectus_femoris 9.5 7.3|sartorius 0 38.2|semimembranosus 32.2 6.0|semitendinosus 0 9.0|soleus 22.9 5.8|tensor_fasciae_latae 0 13.8|tibialis_anterior 3.9 10.6|tibialis_posterior 9.7 3.7|vastus_intermedius 9.4 8.5|vastus_lateralis 8.2 8.0|vastus_medialis 24.5 9.4'''
ARCH={x.split()[0]:[(None,float(x.split()[1]),float(x.split()[2]))] for x in A.split('|')}
ARCH['deltoideus']=[('partie antérieure',29.8,9.7),('partie moyenne',0.,9.2),('partie postérieure',10.,8.4)]
ARCH['biceps_brachii']=[('chef long',0.,4.4),('chef court',0.,6.7)]
ARCH['flexor_digitorum_superficialis']=[('doigt %d'%d,a,l) for d,a,l in((2,7.4,6.9),(3,7.,12.5),(4,3.8,7.7),(5,3.,9.))]
ARCH['flexor_digitorum_profundus']=[('doigt %d'%d,a,l) for d,a,l in((2,4.6,6.8),(3,8.8,8.2),(4,4.8,7.8),(5,5.6,6.7))]
ARCH['extensor_digitorum']=[('doigt %d'%d,0.,l) for d,l in((2,4.),(3,4.7),(4,4.7),(5,3.))]
# région et loge : premier motif reconnu
REG=[('Tête','muscles de la mimique','orbicularis|zygomat|buccin|mentalis|labii|anguli|frontalis|platysma'),('Tête','muscles masticateurs','masseter|temporalis|pterygoid'),('Tête','muscles de l’orbite','rectus_(sup|inf|lat|med)'),('Tête','muscles de la langue','glossus'),
('Cou','muscles suboccipitaux','capitis_(inferior|superior|posterior)'),('Cou','muscles supra-hyoïdiens','digastric|mylohy'),('Cou','muscles infra-hyoïdiens','omohy|sternohy|thyrohy'),('Cou','muscles scalènes','scalen'),('Cou','muscles prévertébraux','longus_c'),('Cou','plan superficiel','sternocleido'),
('Dos','muscles intrinsèques','semispin|splenius|longissimus|iliocost|spinalis_thor|transversospin'),('Dos','muscles extrinsèques, vers le membre supérieur','trapezius|latissimus|levator_scap|rhomb'),('Dos','muscles extrinsèques, vers les côtes','serratus_posterior'),
('Thorax','muscles thoraco-appendiculaires','pectoralis|subclavius|serratus_anterior'),('Thorax','paroi thoracique','intercostal|diaphragma'),
('Abdomen','paroi antérolatérale','obliquus_(ext|int)ernus|transversus_abd|rectus_abd'),('Abdomen','paroi postérieure','quadratus_lumb'),('Pelvis','plancher pelvien','levator_ani|coccygeus'),
('Épaule','coiffe des rotateurs','supraspin|infraspin|teres_minor|subscap'),('Épaule','muscles scapulo-huméraux','delt|teres_major'),('Bras','loge antérieure','biceps_brachii|brachialis|coracobr'),('Bras','loge postérieure','triceps_brachii|anconeus'),
('Main','loge thénar','pollicis_brevis_d|pollicis_brevis_s|opponens_pollicis|flexor_pollicis_brevis'),('Main','loge de l’adducteur','adductor_pollicis'),('Main','loge hypothénar','manus_(dx|sn)$.*|palmaris_brevis'),('Main','muscles interosseux','interosseus'),('Main','muscles lombricaux','lumbricalis_manus'),
('Avant-bras','loge antérieure, plan superficiel','pronator_teres|flexor_carpi|digitorum_superf'),('Avant-bras','loge antérieure, plan profond','digitorum_prof|flexor_pollicis_longus|pronator_quad'),('Avant-bras','loge postérieure, groupe radial','brachioradialis|carpi_radialis_(long|brev)'),('Avant-bras','loge postérieure, plan superficiel','extensor_digitorum_(dx|sn)|digiti_minimi_(dx|sn)|extensor_carpi_uln'),('Avant-bras','loge postérieure, plan profond','supinator|pollicis_longus|extensor_indicis'),
('Hanche','muscles pelvitrochantériens','piriformis|obturat|gemelli|quadratus_femoris'),('Hanche','muscles glutéaux','glute|tensor_f'),('Hanche','muscles antérieurs','iliacus|psoas'),
('Cuisse','loge antérieure','sartorius|rectus_femoris|vastus'),('Cuisse','loge médiale','adductor_(longus|brevis|magnus)|gracilis|pectineus'),('Cuisse','loge postérieure','biceps_femoris|semitend|semimemb'),
('Pied','plan dorsal','digitorum_brevis_et_hallucis'),('Pied','plante du pied','pedis|hallucis_(dx|sn)|hallucis_brevis|quadratus_plant|flexor_digitorum_brevis'),
('Jambe','loge antérieure','tibialis_anterior|extensor_(hallucis_longus|digitorum_longus)'),('Jambe','loge latérale','fibularis'),('Jambe','loge postérieure superficielle','gastrocn|soleus|plantaris'),('Jambe','loge postérieure profonde','popliteus|tibialis_post|flexor_(digitorum|hallucis)_longus')]
def region(n):
    if n.endswith(('manus_dx','manus_sn')) and 'digiti_minimi' in n:return 'Main','loge hypothénar'
    if n.startswith('musculus_abductor_pollicis_brevis'):return 'Main','loge thénar'
    return next(((a,b) for a,b,e in REG if re.search(e,n)),(None,None))
S={};MO={}
for f in sorted(R.glob('modules/*/structures.json')):
    for s in json.load(open(f)):S[s['id']]=s;MO[s['id']]=f.parent.name
sans=lambda t:re.sub(r',? côté (droit|gauche)$','',t)
MU=[n for n in S if n+'/v' in C and re.match('(musculus|musculi|venter|diaphragma)',n) and MO[n].startswith('muscles_')]
def aire(v,t):q=v[t];return np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)/2
def un(n):
    v,t=C[n+'/v'].astype(float),C[n+'/t'];q=v[t];g=q.mean(1);a=aire(v,t);c=v.mean(0);o=q-c;vol=abs(np.einsum('ij,ij->',o[:,0],np.cross(o[:,1],o[:,2])))/6000
    T=C[n+'/T'] if n+'/T' in C else None;w,V=np.linalg.eigh(np.cov((v-c).T));L=[float(np.ptp(np.percentile(v@V[:,i],[.2,99.8]))) for i in(2,1,0)];lo,hi=v.min(0),v.max(0);R_={};N={}
    gg=g[::3];aa=a[::3]*3
    for b in [k[:-2] for k in OS if k.endswith('/v')]:
        w_=OS[b+'/v']
        if (w_.min(0)>hi+2).any() or (w_.max(0)<lo-2).any():continue
        d=K(w_).query(gg,distance_upper_bound=1.6)[0];x=float(aa[np.isfinite(d)].sum())
        if x>=15:R_[b]=round(x/100,1)
    for m in MU:
        if m==n:continue
        w_=C[m+'/v']
        if (w_.min(0)>hi+3).any() or (w_.max(0)<lo-3).any():continue
        d=K(w_[::2]).query(gg,distance_upper_bound=2.5)[0];x=aa[np.isfinite(d)].sum()/a.sum()
        if x>=.02:N[m]=round(float(x)*100)
    return n,dict(vol=round(vol,1),L=[round(x) for x in L],os=R_,vois=dict(sorted(N.items(),key=lambda y:-y[1])),tend=None if T is None else round(float(a[T[t].mean(1)>.5].sum()/a.sum()*100)))
def dit(s):
    x=s['justification'].split('. ')[0].strip().rstrip('.');m=re.match(r"(Du|De la|De l’|Des|De|D’)\s?(.*)",x)
    if not m:return None,None,x
    return None,None,x
if __name__=='__main__':
    sys.path[:0]=[str(R/'modules/muscles_membre_superieur/reconstruction/unites')];import portions
    RE=json.load(open(sys.argv[4]));PO=np.load(sys.argv[3]);COM=json.load(open(sys.argv[5]));TAB={c:portions.table(RE,c) for c in('dx','sn')}
    with ProcessPoolExecutor(4) as X:Q=dict(X.map(un,MU,chunksize=4))
    nom=lambda b:(lambda f:f[0].lower()+f[1:])(sans(S[b]['terme_francais'])) if b in S else b
    OUT={};PAGE={}
    for n in MU:
        s=S[n];q=Q[n];k=re.sub('^(musculus|musculi|venter)_','',n)[:-3];reg,lo=region(n);ph=s['justification'].split('. ')[0].rstrip('.');po=None
        if n in PO.files:
            v,t=C[n+'/v'],C[n+'/t'];l=PO[n+'#epais'] if n+'#epais' in PO.files else None;po=[dict(ta2_id=x[0],terme_latin=x[1],terme_francais=x[2],attache_decisive=x[3]) for x in TAB[n[-2:]][k]]
        ar=[dict(portion=a,angle_pennation_deg=b,longueur_fascicules_cm=c) for a,b,c in ARCH[k]] if k in ARCH else None
        cote={'dx':'droit','sn':'gauche'}.get(n[-2:])
        inc=[x['justification'] for x in s.get('mesures',[]) if 0]
        d=dict(id=n,identification=dict(terme_latin=s['terme_latin'],terme_francais=s['terme_francais'],ta2_id=s['ta2_id'],synonymes=None,lateralite=cote),classification=dict(region=reg,loge_ou_groupe=lo,plan=None),
          morphologie=dict(forme=None,volume_cm3=q['vol'],encombrement_mm=q['L'],note='Volume avec les tendons. Encombrement : longueur, largeur et épaisseur de la pièce entière, courbure comprise.'),
          subdivisions=po,origine_et_terminaison=dict(texte=ph,surfaces_de_contact_cm2=q['os'],note='Surface de la pièce à moins de 1,6 mm de l’os : attaches et simples contacts réunis.'),trajet=None,
          architecture=dict(mesures_publiees=ar,sujets=1 if ar else None,source='ruggiero_2016' if ar else None,qualitatif='Partie acromiale multipennée : quatre bandes fibreuses profondes entre lesquelles les fibres sont obliques.' if k=='deltoideus' else None,sources_qualitatif=['lorne_2001','peterson_2011','sakoma_2011'] if k=='deltoideus' else []),
          tendons_et_aponevroses=dict(part_de_la_surface_pct=q['tend'],compris=(re.search('La pièce comprend : (.*?)\\.',s['justification']) or [None,None])[1]),rapports=dict(muscles_voisins_pct_de_la_surface=q['vois']),statut=s['statut'],validation=s['validation'])
        OUT.setdefault(MO[n],[]).append(d)
        PAGE[n]=dict(r=reg,l=lo,o=ph,v=q['vol'],t=q['tend'],a=[[a,b,c] for a,b,c in ARCH[k]] if k in ARCH else None,x=k=='deltoideus',n=[nom(m) for m in q['vois'] if m[:-3]!=n[:-3]][:5],b=[nom(b) for b in q['os']][:9])
    for m,L in OUT.items():json.dump(L,open(R/'modules'/m/'fiches-muscles.json','w'),ensure_ascii=False,indent=1);print(m,len(L),'sans région',[x['id'] for x in L if not x['classification']['region']])
    json.dump(PAGE,open(sys.argv[6],'w'),ensure_ascii=False,separators=(',',':'));print(len(PAGE),'avec architecture',sum(1 for x in PAGE.values() if x['a']))
    print(json.dumps(OUT['muscles_membre_superieur'][[x['id'] for x in OUT['muscles_membre_superieur']].index('musculus_deltoideus_dx')],ensure_ascii=False)[:2600])
