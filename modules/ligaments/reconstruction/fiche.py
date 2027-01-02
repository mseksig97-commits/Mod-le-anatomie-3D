"""Noms, hiérarchie et fiches du module ligaments ; usage : fiche.py <brut.pkl> <dépôt> <maillages.npz>"""
import json,re,sys,pickle,csv,numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from noms_ta2 import officiel,OS as OSL
F=dict(l.split('=') for l in '''cruciatum_anterius=Ligament croisé antérieur
cruciatum_posterius=Ligament croisé postérieur
collaterale_fibulare=Ligament collatéral fibulaire du genou
collaterale_tibiale=Ligament collatéral tibial du genou
patellae=Ligament patellaire
popliteum_obliquum=Ligament poplité oblique
popliteum_arcuatum=Ligament poplité arqué
retinaculum_patellae_mediale=Rétinaculum patellaire médial
retinaculum_patellae_laterale=Rétinaculum patellaire latéral
capitis_fibulae_anterius=Ligament antérieur de la tête fibulaire
capitis_fibulae_posterius=Ligament postérieur de la tête fibulaire
sacrotuberale=Ligament sacrotubéral
sacrospinale=Ligament sacroépineux
sacroiliacum_anterius=Ligament sacro-iliaque antérieur
sacroiliacum_posterius_breve=Ligament sacro-iliaque postérieur, faisceau court
sacroiliacum_posterius_longum=Ligament sacro-iliaque postérieur, faisceau long
sacroiliacum_interosseum=Ligament sacro-iliaque interosseux
iliolumbale=Ligament iliolombal
membrana_obturatoria=Membrane obturatrice
inguinale=Ligament inguinal
sacrococcygeum_laterale=Ligament sacrococcygien latéral
iliofemorale_pars_transversa=Ligament iliofémoral, partie transverse
iliofemorale_pars_descendens=Ligament iliofémoral, partie descendante
pubofemorale=Ligament pubofémoral
ischiofemorale=Ligament ischiofémoral
capitis_femoris=Ligament de la tête fémorale
transversum_acetabuli=Ligament transverse de l'acétabulum
acromioclaviculare=Ligament acromioclaviculaire
coracoacromiale=Ligament coracoacromial
coracohumerale=Ligament coracohuméral
trapezoideum=Ligament trapézoïde
conoideum=Ligament conoïde
transversum_scapulae_superius=Ligament transverse supérieur de la scapula
transversum_scapulae_inferius=Ligament transverse inférieur de la scapula
glenohumerale_superius=Ligament glénohuméral supérieur
glenohumerale_medium=Ligament glénohuméral moyen
glenohumerale_inferius=Ligament glénohuméral inférieur
transversum_humeri=Ligament transverse de l'humérus
sternoclaviculare_anterius=Ligament sternoclaviculaire antérieur
sternoclaviculare_posterius=Ligament sternoclaviculaire postérieur
costoclaviculare=Ligament costoclaviculaire
collaterale_ulnare_pars_anterior=Ligament collatéral ulnaire du coude, partie antérieure
collaterale_ulnare_pars_posterior=Ligament collatéral ulnaire du coude, partie postérieure
collaterale_ulnare_pars_transversa=Ligament collatéral ulnaire du coude, partie transverse
collaterale_radiale=Ligament collatéral radial du coude
quadratum=Ligament carré
alare=Ligament alaire
atlantooccipitale_laterale=Ligament atlanto-occipital latéral
laterale_articulationis_temporomandibularis=Ligament latéral de l'articulation temporomandibulaire
sphenomandibulare=Ligament sphénomandibulaire
collaterale_mediale_pars_tibionavicularis=Ligament collatéral médial de la cheville, partie tibionaviculaire
collaterale_mediale_pars_tibiocalcanea=Ligament collatéral médial de la cheville, partie tibiocalcanéenne
collaterale_mediale_pars_tibiotalaris_posterior=Ligament collatéral médial de la cheville, partie tibiotalaire postérieure
collaterale_mediale_pars_tibiotalaris_anterior=Ligament collatéral médial de la cheville, partie tibiotalaire antérieure
talofibulare_anterius=Ligament talofibulaire antérieur
talofibulare_posterius=Ligament talofibulaire postérieur
calcaneofibulare=Ligament calcanéofibulaire
tibiofibulare_anterius=Ligament tibiofibulaire antérieur
tibiofibulare_posterius=Ligament tibiofibulaire postérieur
talocalcaneum_interosseum=Ligament talocalcanéen interosseux
talocalcaneum_laterale=Ligament talocalcanéen latéral
talocalcaneum_posterius=Ligament talocalcanéen postérieur
talocalcaneum_mediale=Ligament talocalcanéen médial
talonaviculare=Ligament talonaviculaire
bifurcatum_pars_calcaneonavicularis=Ligament bifurqué, partie calcanéonaviculaire
bifurcatum_pars_calcaneocuboidea=Ligament bifurqué, partie calcanéocuboïdienne
calcaneocuboideum_dorsale=Ligament calcanéocuboïdien dorsal
plantare_longum=Ligament plantaire long
calcaneocuboideum_plantare=Ligament calcanéocuboïdien plantaire
calcaneonaviculare_plantare=Ligament calcanéonaviculaire plantaire
cuboideonaviculare_dorsale=Ligament cuboïdonaviculaire dorsal
cuboideonaviculare_plantare=Ligament cuboïdonaviculaire plantaire
cuneocuboideum_dorsale=Ligament cunéocuboïdien dorsal
cuneocuboideum_plantare=Ligament cunéocuboïdien plantaire
cuneometatarsale_interosseum_mediale=Ligament cunéométatarsien interosseux médial
radioulnare_palmare=Ligament radio-ulnaire palmaire
radioulnare_dorsale=Ligament radio-ulnaire dorsal
radiocarpale_palmare_pars_capitata=Ligament radiocarpien palmaire, faisceau vers le capitatum
radiocarpale_palmare_pars_lunotriquetra=Ligament radiocarpien palmaire, faisceau vers le lunatum et le triquétrum
radiocarpale_dorsale=Ligament radiocarpien dorsal
ulnocarpale_palmare=Ligament ulnolunaire
meniscofemorale_anterius=Ligament méniscofémoral antérieur
meniscofemorale_posterius=Ligament méniscofémoral postérieur
transversum_genus=Ligament transverse du genou
collaterale_tibiale_pars_profunda=Ligament collatéral tibial du genou, partie profonde
meniscotibiale_mediale=Ligament méniscotibial médial
meniscotibiale_laterale=Ligament méniscotibial latéral
patellofemorale_mediale=Ligament patellofémoral médial
meniscopatellare_mediale=Ligament méniscopatellaire médial
patellotibiale_mediale=Ligament patellotibial médial
radiolunatum_breve=Ligament radiolunaire court
radioscapholunatum=Ligament radioscapholunaire
ulnocapitatum=Ligament ulnocapital
ulnotriquetrum=Ligament ulnotriquétral
scaphotriquetrum_dorsale=Ligament scaphotriquétral dorsal
scaphotrapeziotrapezoideum_pars_trapezia=Ligament scaphotrapéziotrapézoïdien, faisceau vers le trapèze
scaphotrapeziotrapezoideum_pars_trapezoidea=Ligament scaphotrapéziotrapézoïdien, faisceau vers le trapézoïde
triquetrohamatum=Ligament triquétrohamatal
pisotriquetrum_radiale=Ligament pisotriquétral, faisceau radial
pisotriquetrum_ulnare=Ligament pisotriquétral, faisceau ulnaire
collaterale_carpi_radiale=Ligament collatéral radial du carpe
collaterale_carpi_ulnare=Ligament collatéral ulnaire du carpe
scapholunatum=Ligament scapholunaire
lunotriquetrum=Ligament lunotriquétral
trapeziotrapezoideum=Ligament trapéziotrapézoïdien
trapezoideocapitatum=Ligament trapézoïdocapital
capitohamatum=Ligament capitohamatal
carpi_radiatum_pars_scaphoidea=Ligament radié du carpe, faisceau scaphoïdien
carpi_radiatum_pars_triquetra=Ligament radié du carpe, faisceau triquétral
pisohamatum=Ligament pisohamatal
pisometacarpeum=Ligament pisométacarpien
retinaculum_musculorum_flexorum_manus=Rétinaculum des fléchisseurs de la main
carpometacarpale_pollicis_palmare=Ligament carpométacarpien palmaire du pouce
carpometacarpale_pollicis_dorsoradiale=Ligament carpométacarpien dorsoradial du pouce
pubicum_superius=Ligament pubien supérieur
pubicum_inferius=Ligament pubien inférieur
sacrococcygeum_anterius=Ligament sacrococcygien antérieur
sacrococcygeum_posterius_superficiale=Ligament sacrococcygien postérieur superficiel
interclaviculare=Ligament interclaviculaire
apicis_dentis=Ligament de l'apex de la dent
transversum_atlantis=Ligament transverse de l'atlas
fasciculi_longitudinales_ligamenti_cruciformis_atlantis=Faisceaux longitudinaux du ligament cruciforme de l'atlas
membrana_tectoria=Membrane tectoriale
membrana_atlantooccipitalis_anterior=Membrane atlanto-occipitale antérieure
membrana_atlantooccipitalis_posterior=Membrane atlanto-occipitale postérieure
membrana_atlantoaxialis_anterior=Membrane atlanto-axoïdienne antérieure
membrana_atlantoaxialis_posterior=Membrane atlanto-axoïdienne postérieure
membrana_interossea_antebrachii=Membrane interosseuse de l'avant-bras
annulare_radii=Ligament annulaire du radius
chorda_obliqua=Corde oblique
membrana_interossea_cruris=Membrane interosseuse de la jambe
longitudinale_anterius=Ligament longitudinal antérieur
longitudinale_posterius=Ligament longitudinal postérieur
supraspinale=Ligament supraépineux
nuchae=Ligament nuchal
lumbocostale=Ligament lombocostal
costoxiphoideum=Ligament costoxiphoïdien'''.split('\n'))
OS=dict(c1='cunéiforme médial',c2='cunéiforme intermédiaire',c3='cunéiforme latéral',cu='cuboïde',tm='trapèze',td='trapézoïde',ca='capitatum',ha='hamatum')
DOIGT={'manus':['','','deuxième doigt','troisième doigt','quatrième doigt','cinquième doigt'],'pedis':['','','deuxième orteil','troisième orteil','quatrième orteil','cinquième orteil']}
ADJ=dict(interosseum='interosseux',dorsale='dorsal',plantare='plantaire',palmare='palmaire',ulnare='ulnaire',radiale='radial',mediale='médial',laterale='latéral',anterius='antérieur',posterius='postérieur')
ART=dict(metacarpophalangeum='métacarpophalangien',metatarsophalangeum='métatarsophalangien',interphalangeum_proximale='interphalangien proximal',interphalangeum_distale='interphalangien distal',interphalangeum='interphalangien')
niv=lambda a:a[0].upper()+str(int(a[1:]))
def francais(b):
    c=b.removeprefix('ligamentum_')
    if c in F:return F[c]
    m=re.fullmatch(r'(flavum|interspinale|intertransversarium)_([ctls]\d+)_([ctls]\d+)',c)
    if m:return {'flavum':'Ligament jaune','interspinale':'Ligament interépineux','intertransversarium':'Ligament intertransversaire'}[m[1]]+f' {niv(m[2])}-{niv(m[3])}'
    m=re.fullmatch(r'(capitis_costae_radiatum|costotransversarium|costotransversarium_laterale|costotransversarium_superius)_(\d\d)',c)
    if m:return {'capitis_costae_radiatum':'Ligament radié de la tête costale','costotransversarium':'Ligament costotransversaire','costotransversarium_laterale':'Ligament costotransversaire latéral','costotransversarium_superius':'Ligament costotransversaire supérieur'}[m[1]]+f', côte {int(m[2])}'
    m=re.fullmatch(r'sternocostale_radiatum_(anterius|posterius)_(\d\d)',c)
    if m:return f'Ligament sternocostal radié {ADJ[m[1]]}, cartilage {int(m[2])}'
    m=re.fullmatch(r'(collaterale|palmare|plantare)_(metacarpophalangeum|metatarsophalangeum|interphalangeum_proximale|interphalangeum_distale|interphalangeum)_(?:(pollicis|hallucis)|(manus|pedis)_(\d))(?:_(\w+))?',c)
    if m:
        q={'pollicis':'du pouce','hallucis':"de l'hallux"}.get(m[3]) or 'du '+DOIGT[m[4]][int(m[5])];n={'collaterale':'collatéral','palmare':'palmaire','plantare':'plantaire'}[m[1]];return f'Ligament {n} {ART[m[2]]} {q}'+(f', côté {ADJ[m[6]]}' if m[6] else '')
    m=re.fullmatch(r'(tarsometatarsale|carpometacarpale)_(dorsale|plantare|palmare)_(\w\w)_m(\d)',c)
    if m:return f"Ligament {'tarsométatarsien' if m[1][0]=='t' else 'carpométacarpien'} {ADJ[m[2]]}, {OS[m[3]]} et {'métatarsien' if m[1][0]=='t' else 'métacarpien'} {m[4]}"
    m=re.fullmatch(r'(metatarsale|metacarpale)_(dorsale|plantare|palmare|interosseum)_(\d)',c)
    if m:return f"Ligament {'métatarsien' if 'tar' in m[1] else 'métacarpien'} {ADJ[m[2]]}, bases {m[3]} et {int(m[3])+1}"
    m=re.fullmatch(r'(metatarsale|metacarpale)_transversum_profundum_(\d)',c)
    if m:return f"Ligament {'métatarsien' if 'tar' in m[1] else 'métacarpien'} transverse profond, têtes {m[2]} et {int(m[2])+1}"
    m=re.fullmatch(r'cuneonaviculare_(dorsale|plantare)_(\d)',c)
    if m:return f"Ligament cunéonaviculaire {ADJ[m[1]]}, {OS['c'+m[2]]}"
    m=re.fullmatch(r'intercuneiforme_(dorsale|plantare)_(\d)',c)
    if m:return f"Ligament intercunéiforme {ADJ[m[1]]}, {OS['c'+m[2]]} et {OS['c'+str(int(m[2])+1)]}"
    m=re.fullmatch(r'(scapholunatum|lunotriquetrum|trapeziotrapezoideum|trapezoideocapitatum|capitohamatum)_(dorsale|palmare|interosseum)',c)
    if m:return F[m[1]]+' '+ADJ[m[2]]
    raise KeyError(b)
def latin(b):
    m=re.search(r'_(ca|ha|td|tm|c1|c2|c3|cu)_m(\d)$',b)
    if m:return latin(b[:m.start()])+f', {OSL[m[1]]} et os '+('metatarsi ' if 'metatars' in b else 'metacarpi ')+m[2]
    x=re.sub(r'_([ctls]\d+)_([ctls]\d+)$',lambda m:f' {niv(m[1])}-{niv(m[2])}',b);x=re.sub(r'_(\d\d)$',lambda m:', costa '+str(int(m[1])),x);x=re.sub(r'_(manus|pedis)_(\d)',r' \1, digitus \2,',x).rstrip(',').replace(',_',', ')
    x=x.replace('_pars_',', pars ').replace('talofibulare','talofibulare');x=x.replace('_',' ');return x[0].upper()+x[1:]
G=[('columnae_vertebralis','Ligamenta columnae vertebralis','Ligaments du rachis'),('craniocervicalia','Ligamenta craniocervicalia et mandibulae','Ligaments de la jonction craniocervicale et de la mandibule'),('thoracis','Ligamenta thoracis','Ligaments du thorax'),('cinguli_pectoralis','Ligamenta cinguli pectoralis et humeri','Ligaments de la ceinture scapulaire et de l’épaule'),('cubiti_antebrachii','Ligamenta cubiti et antebrachii','Ligaments du coude et de l’avant-bras'),('manus','Ligamenta manus','Ligaments du poignet et de la main'),('pelvis_coxae','Ligamenta pelvis et coxae','Ligaments du bassin et de la hanche'),('genus_cruris','Ligamenta genus et cruris','Ligaments du genou et de la jambe'),('pedis','Ligamenta pedis','Ligaments de la cheville et du pied')]
def groupe(o,n):
    a,b=o;j=a+' '+b;h=lambda *m:any(x in j for x in m)
    if n.startswith('ligamentum_iliolumb'):return 6
    if 'meniscus' in j or 'patella' in j:return 7
    if n.startswith('ligamentum_nuchae'):return 0
    if h('os_occipitale','mandibula','os_sphenoideum') or ('cervicalis_1' in a and 'cervicalis_' in b) :return 1
    if n.startswith(('ligamentum_costocl','ligamentum_sternocl','ligamentum_interclav')) or 'clavicula' in j or 'scapula' in j or n.startswith('ligamentum_transversum_humeri'):return 3
    if h('costa','cartilago'):return 2
    if h('os_coxae','coccyg'):return 6
    if h('vertebra'):return 0
    if h('carpi','manus','scaphoi','lunat','triquet','pisif','trapez','capitat','hamat','pollicis'):return 5
    if h('pedis','talus','calcan','navic','cuneif','cuboid','metatarsi'):return 8
    if n.startswith('ligamentum_radioulnare'):return 5
    if h('humerus','ulna','radius'):return 4
    if n.startswith('ligamentum_tibiofibulare'):return 8
    return 7
# ligaments ajoutés après Gray : sources des insertions
SRC=dict(meniscofemorale_anterius=['kusayama_1994','de_abreu_2007'],meniscofemorale_posterius=['gray_1918','kusayama_1994','de_abreu_2007'],transversum_genus=['gray_1918','tchekryguin_2025'],
collaterale_tibiale_pars_profunda=['laprade_2007'],meniscotibiale_mediale=['gray_1918','song_2024'],meniscotibiale_laterale=['gray_1918','song_2024','aman_2019'],patellofemorale_mediale=['kruckeberg_2018','laprade_2007'],
meniscopatellare_mediale=['kruckeberg_2018'],patellotibiale_mediale=['kruckeberg_2018'],radiolunatum_breve=['berger_1990'],radioscapholunatum=['berger_2001','berger_1996'],ulnocapitatum=['berger_2001','moritomo_2008'],ulnotriquetrum=['berger_2001','moritomo_2008'],
scaphotriquetrum_dorsale=['fermin_2023'],scaphotrapeziotrapezoideum_pars_trapezia=['gheno_2010'],scaphotrapeziotrapezoideum_pars_trapezoidea=['gheno_2010'],triquetrohamatum=['gheno_2010'],pisotriquetrum_radiale=['rayan_2005'],pisotriquetrum_ulnare=['rayan_2005'],
scapholunatum_interosseum=['gray_1918','berger_1996'],lunotriquetrum_interosseum=['gray_1918'],trapeziotrapezoideum_interosseum=['gray_1918','berger_2001'],trapezoideocapitatum_interosseum=['gray_1918','berger_2001'],capitohamatum_interosseum=['gray_1918','ritt_1996'],
metacarpale_interosseum_2=['nanno_2007','dzwierzynski_1997'],metacarpale_interosseum_3=['nanno_2007','dzwierzynski_1997'],metacarpale_interosseum_4=['nanno_2007','dzwierzynski_1997'])
SRC={'ligamentum_'+k:v for k,v in SRC.items()}
EP={'ligamentum_meniscofemorale_anterius','ligamentum_meniscofemorale_posterius','ligamentum_transversum_genus'}   # épaisseur moyenne publiée
MES={ # nom : (longueur, dispersion, effectif, source), (largeur…)
'ligamentum_cruciatum_anterius':((32.5,'± 4,33',26,'saxena_2012'),(9.38,'± 1,58',26,'saxena_2012')),
'ligamentum_collaterale_tibiale':((94.8,None,8,'laprade_2007'),None),
'ligamentum_talofibulare_anterius':((18.4,'étendue des moyennes de 16 études : 12 à 24,8',None,'matsui_2017'),(8.05,'étendue des moyennes de 16 études : 5 à 11,1',None,'matsui_2017')),
'ligamentum_calcaneofibulare':((31.8,None,72,'kitsoulis_2011'),(4.4,None,72,'kitsoulis_2011')),
'ligamentum_bifurcatum_pars_calcaneonavicularis':((22.7,'± 4,12',53,'kafka_2019'),None),
'ligamentum_bifurcatum_pars_calcaneocuboidea':((10.9,'± 2,53',53,'kafka_2019'),None),
'ligamentum_transversum_genus':((34.18,'± 4,34, genou droit de femmes ; à gauche 34,78 ± 4,89',None,'tchekryguin_2025'),None),
'ligamentum_meniscotibiale_laterale':(None,(12.8,'± 3,9, attache au ménisque',14,'aman_2019')),
'ligamentum_coracoacromiale':((34.94,'± 4,59, bord latéral',60,'demir_2019'),None)}
if __name__=='__main__':
    R=pickle.load(open(sys.argv[1],'rb'));D=Path(sys.argv[2])/'modules/ligaments';T=Path(sys.argv[2])/'modules/squelette_tronc_membres';D.mkdir(exist_ok=True)
    fr={};ST=[dict(id='ligamenta',terme_latin='Ligamenta',terme_francais='Ligaments du squelette',ta2_id=None,hors_ta2='Regroupement propre au projet',parent=None,groupe=True,mesures=[])]
    for g,l,f in G:ST.append(dict(id='ligamenta_'+g,terme_latin=l,terme_francais=f,ta2_id=None,hors_ta2='Regroupement propre au projet',parent='ligamenta',groupe=True,mesures=[]))
    for m in('crane','thorax_squelette','squelette_tronc_membres','disques_menisques'):
        for s in json.load(open(D.parent/m/'structures.json')):fr[s['id']]=s['terme_francais']
    out={};lignes=[];REN={}
    for n in sorted(R):
        x=R[n];b=re.sub(r'_(dx|sn)$','',n);c=n[-2:] if n!=b else None;cote={'dx':', côté droit','sn':', côté gauche',None:''}[c];a,o=x['os'];g=G[groupe((a,o),n)]
        src=[*SRC.get(b,['gray_1918']),'nlm_vhp'];mes=[]
        if b in MES:
            for lab,e,v in zip(('Longueur','Largeur'),MES[b],(x['long'],x['larg'])):
                if e:
                    mes.append(dict(nom=lab,valeur=e[0],unite='mm',dispersion=e[1],effectif=e[2],statut='extrapole',sources=[e[3]],justification=('Milieu de l’étendue publiée, faute de moyenne globale' if e[3]=='matsui_2017' else 'Valeur d’autres sujets, une seule étude'+('' if e[3]=='tchekryguin_2025' else ' lue en résumé')),valeur_modele=round(float(v),1)))
                    if e[3] not in src:src.append(e[3])
        nb,num,note=officiel(b);REN[b]=nb;REN[n]=nb+(f'_{c}' if c else '')
        ST.append(dict(id=n,terme_latin=latin(nb)+(f' ({c})' if c else ''),terme_francais=francais(b)+cote,ta2_id=num,hors_ta2=note,parent='ligamenta_'+g[0],statut='extrapole',justification=f'Ligament non visible sur les images du sujet. Insertions : {fr[a]} et {fr[o]}, d’après la description citée. '+('Épaisseur moyenne publiée, prise chez d’autres sujets.' if b in EP else 'Épaisseur choisie par le projet, sans mesure.'),sources=src,simplifications=['Bande ou membrane d’épaisseur constante, tendue au plus court entre deux insertions sans traverser les os','Fibres, faisceaux et fusion avec la capsule non représentés'],mesures=mes,geometrie=dict(source='nlm_vhp',individu='vh_femme',methode='Construit par calcul sur les os du sujet ; '+('insertion relevée à droite puis reportée à gauche par superposition de l’os' if c=='sn' and not re.search(r'flavum|costo|costa|intertransv|phalang|interossea|annulare|chorda|profundum',n) else 'insertion relevée sur l’os')),validation='V2',relectures=[]))
        out[n+'/v']=x['v'].astype('f4');out[n+'/t']=x['t'].astype('i4');out[n+'/comble']=np.zeros(len(x['v']),bool)
        lignes.append([n,a,o,round(float(x['long']),1),round(float(x['larg']),1),x['e'],round(100*x['dedans'],1),round(x['axe'],2)])
    L=[s['id'] for s in ST if not s.get('groupe')];assert len({REN[n] for n in L})==len(L)
    J=lambda f,d:(D/f).write_text(re.sub(r'"([a-z0-9_]+)"',lambda m:'"'+REN.get(m[1],m[1])+'"',json.dumps(d,ensure_ascii=False,indent=1))+'\n',encoding='utf-8')
    J('structures.json',ST);np.savez(sys.argv[3],**{REN[k.rsplit('/',1)[0]]+'/'+k.rsplit('/',1)[1]:v for k,v in out.items()})
    with open(D/'reconstruction/dimensions.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['ligament','os_a','os_b','longueur_mm','largeur_mm','epaisseur_choisie_mm','part_dans_l_os_pct','distance_min_axe_os_mm']);w.writerows([[REN[l[0]]]+l[1:] for l in lignes])
    J('module.json',dict(id='ligaments',titre='Ligaments du squelette',type_modele='individuel',individus=[dict(id='vh_femme',sexe='femme',age=None,source='nlm_vhp')],population_et_methode=None,recalage=None,usage_commercial=None,unite='mm',repere='LPS',fichier_glb='modele/ligaments.glb'))
    def S(id,ref,acces,doi,pmid,lec,fia,st,don,lim,lic='Droits réservés ; seules des valeurs numériques sont citées',re_='interdite'):return dict(id=id,reference=ref,acces=acces,doi=doi,pmid=pmid,lecture=lec,fiabilite=fia,structures_concernees=st,donnees_exploitables=don,limites=lim,licence=lic,reutilisation=re_,cohorte=None)
    P='https://pubmed.ncbi.nlm.nih.gov/'
    J('sources.json',[next(s for s in json.load(open(T/'sources.json')) if s['id']=='nlm_vhp'),
    S('gray_1918','Gray H. Anatomy of the Human Body, 20e édition (Lewis WH, éd.). Philadelphia: Lea & Febiger, 1918. Chapitre Syndesmology.','https://theodora.com/anatomy/the_knee_joint.html',None,None,'page','moyenne',['Tous les ligaments du module'],'Os et zones d’insertion de chaque ligament ; quelques dimensions (ligament patellaire environ 8 cm, ligament collatéral tibial environ 10 cm)','Traité ancien, lu en extraits sur une copie en ligne (24 pages d’articulations) ; nomenclature différente de la TA2 ; presque aucune mesure ; source principale des insertions','Édition de 1918, domaine public aux États-Unis','libre'),
    S('saxena_2012','Saxena A, Ray B, Rajagopal KV, D’Souza AS, Pyrtuh S. Morphometry and magnetic resonance imaging of anterior cruciate ligament and measurement of secondary signs of anterior cruciate ligament tear. Bratisl Lek Listy 2012;113(9):539-43.',P+'22979909/','10.4149/bll_2012_121','22979909','resume','moyenne',['ligamentum_cruciatum_anterius'],'Longueur 32,5 ± 4,33 mm, largeur 9,38 ± 1,58 mm','26 genoux formolés, 21 hommes et 5 femmes'),
    S('laprade_2007','LaPrade RF, Engebretsen AH, Ly TV, Johansen S, Wentorf FA, Engebretsen L. The anatomy of the medial part of the knee. J Bone Joint Surg Am 2007;89(9):2000-10.',P+'17768198/','10.2106/JBJS.F.01176','17768198','resume','elevee',['ligamentum_collaterale_tibiale'],'Longueur moyenne 94,8 mm ; insertion tibiale distale 61,2 mm sous l’interligne','8 genoux ; pas de dispersion dans le résumé'),
    S('matsui_2017','Matsui K, Takao M, Tochigi Y, Ozeki S, Glazebrook M. Anatomy of anterior talofibular ligament and calcaneofibular ligament for minimally invasive surgery: a systematic review. Knee Surg Sports Traumatol Arthrosc 2017;25(6):1892-1902.',P+'27295109/','10.1007/s00167-016-4194-y','27295109','resume','elevee',['ligamentum_talofibulare_anterius','ligamentum_calcaneofibulare'],'Longueurs 12 à 24,8 mm (talofibulaire antérieur) et 18,5 à 35,8 mm (calcanéofibulaire) ; largeurs 5 à 11,1 et 4,6 à 7,6 mm','Étendue de 16 études, sans moyenne globale'),
    S('kitsoulis_2011','Kitsoulis P, Marini A, Pseftinakou A, Iliou K, Galani V, Paraskevas G. Morphological study of the calcaneofibular ligament in cadavers. Folia Morphol (Warsz) 2011;70(3):180-4.',P+'21866529/',None,'21866529','resume','moyenne',['ligamentum_calcaneofibulare'],'Longueur 31,8 mm, largeur 4,4 mm, épaisseur 1,5 mm','72 membres ; pas de dispersion dans le résumé'),
    *[S(i,ref,P+pm+'/',doi,pm,lec,'moyenne',st,don,lim) for i,ref,doi,pm,lec,st,don,lim in [
    ('kruckeberg_2018','Kruckeberg BM, Chahla J, Moatshe G, et al. Quantitative and Qualitative Analysis of the Medial Patellar Ligaments: An Anatomic and Radiographic Study. Am J Sports Med 2018;46(1):153-162.','10.1177/0363546517729818','29016187','resume',['ligamentum_patellofemorale_mediale','ligamentum_meniscopatellare','ligamentum_patellotibiale'],'Centres des attaches par rapport à l’épicondyle médial, au tubercule de l’adducteur et aux pôles de la patella','10 genoux ; résumé seul'),
    ('kusayama_1994','Kusayama T, Harner CD, Carlin GJ, Xerogeanes JW, Smith BA. Anatomical and biomechanical characteristics of human meniscofemoral ligaments. Knee Surg Sports Traumatol Arthrosc 1994;2(4):234-7.','10.1007/BF01845594','8536047','resume',['ligamentum_meniscofemorale'],'Fréquence et section des deux ligaments méniscofémoraux','26 genoux ; résumé seul ; insertions non décrites dans le résumé'),
    ('de_abreu_2007','de Abreu MR, Chung CB, Trudell D, Resnick D. Meniscofemoral ligaments: patterns of tears and pseudotears of the menisci using cadaveric and clinical material. Skeletal Radiol 2007;36(8):729-35.','10.1007/s00256-007-0298-2','17483944','resume',['ligamentum_meniscofemorale'],'Épaisseur moyenne 1,9 mm (antérieur) et 1,8 mm (postérieur) ; fréquence','49 patients en IRM ; résumé seul'),
    ('tchekryguin_2025','Tchekryguin NA, Neal MC, Blythe E, Archer B, Sadacharan C, Tippen SP. The Anterior Intermeniscal Ligament: A Comparative Study of Morphology in Male and Female Cadavers. Cureus 2025;17(5):e84021.','10.7759/cureus.84021','40519373','texte-integral',['ligamentum_transversum_genus'],'Longueur et épaisseur par sexe et par côté ; attache aux cornes antérieures','112 genoux de cadavres'),
    ('song_2024','Song ST, Wang XJ, Ye J, et al. The meniscotibial ligament does exist: An anatomic and histological description. Asia Pac J Sports Med Arthrosc Rehabil Technol 2024;37:33-39.','10.1016/j.asmart.2024.06.004','39113679','resume',['ligamentum_meniscotibiale'],'Attache tibiale à 10 ± 1,2 mm (médial) et 19 ± 1,0 mm (latéral) de la surface articulaire','6 genoux ; résumé seul'),
    ('aman_2019','Aman ZS, DePhillipo NN, Storaci HW, et al. Quantitative and Qualitative Assessment of Posterolateral Meniscal Anatomy. Am J Sports Med 2019;47(8):1797-1803.','10.1177/0363546519849933','31136201','resume',['ligamentum_meniscotibiale_laterale'],'Attache au bord postéro-inférieur du ménisque latéral sur 12,8 ± 3,9 mm','14 genoux d’hommes ; résumé seul'),
    ('berger_1990','Berger RA, Landsmeer JM. The palmar radiocarpal ligaments: a study of adult and fetal human wrist joints. J Hand Surg Am 1990;15(6):847-54.','10.1016/0363-5023(90)90002-9','2269772','resume',['ligamentum_radiolunatum_breve'],'Origine en avant de la facette lunaire du radius, insertion au bord proximal de la face palmaire du lunatum','54 poignets adultes ; résumé seul'),
    ('berger_1996','Berger RA. The gross and histologic anatomy of the scapholunate interosseous ligament. J Hand Surg Am 1996;21(2):170-8.','10.1016/S0363-5023(96)80096-7','8683042','resume',['ligamentum_scapholunatum_interosseum','ligamentum_radioscapholunatum'],'Trois régions, dorsale, proximale et palmaire ; place du ligament radioscapholunaire entre les deux dernières','37 poignets ; résumé seul'),
    ('berger_2001','Berger RA. The anatomy of the ligaments of the wrist and distal radioulnar joints. Clin Orthop Relat Res 2001;(383):32-40.','10.1097/00003086-200102000-00006','11210966','resume',['Ligaments du poignet'],'Liste et organisation des ligaments ; les ulnocarpiens s’attachent au ligament radio-ulnaire palmaire plutôt qu’à l’ulna','Revue ; résumé seul'),
    ('moritomo_2008','Moritomo H, Murase T, Arimitsu S, Oka K, Yoshikawa H, Sugamoto K. Change in the length of the ulnocarpal ligaments during radiocarpal motion. J Hand Surg Am 2008;33(8):1278-86.','10.1016/j.jhsa.2008.04.033','18929189','resume',['ligamentum_ulnocapitatum','ligamentum_ulnotriquetrum'],'Trajet au plus court entre la fovéa de l’ulna et chaque insertion','15 volontaires en IRM ; résumé seul ; longueurs absentes du résumé'),
    ('fermin_2023','Fermín TM, Zampeli F, Hagert E. The Lateral-W Construct: An Anatomical Variant of the Dorsal Wrist Ligaments. J Wrist Surg 2023;12(5):474-476.','10.1055/s-0042-1758706','37841349','resume',['ligamentum_scaphotriquetrum_dorsale'],'Du tubercule dorsal du triquétrum au sillon dorsal du scaphoïde ; fréquence des attaches','Présentation d’une variante ; résumé seul'),
    ('gheno_2010','Gheno R, Buck FM, Nico MAC, Trudell DJ, Resnick D. Differences between radial and ulnar deviation of the wrist in the study of the intrinsic intercarpal ligaments. Skeletal Radiol 2010;39(8):799-805.','10.1007/s00256-009-0796-5','19820928','texte-integral',['ligamentum_scaphotrapeziotrapezoideum','ligamentum_triquetrohamatum'],'Description des insertions des ligaments intrinsèques','10 poignets ; étude d’imagerie, sans mesure des ligaments'),
    ('rayan_2005','Rayan GM, Jameson BH, Chung KW. The pisotriquetral joint: anatomic, biomechanical, and radiographic analysis. J Hand Surg Am 2005;30(3):596-602.','10.1016/j.jhsa.2004.12.015','15925173','resume',['ligamentum_pisotriquetrum'],'Deux ligaments pisotriquétraux, radial et ulnaire','12 membres ; résumé seul ; points d’insertion non donnés'),
    ('ritt_1996','Ritt MJ, Berger RA, Bishop AT, An KN. The capitohamate ligaments. A comparison of biomechanical properties. J Hand Surg Br 1996;21(4):451-4.','10.1016/s0266-7681(96)80044-1','8856532','resume',['ligamentum_capitohamatum_interosseum'],'Trois ligaments, dorsal, palmaire et profond','12 sujets ; étude mécanique ; résumé seul'),
    ('nanno_2007','Nanno M, Buford WL, Patterson RM, Andersen CR, Viegas SF. Three-dimensional analysis of the ligamentous attachments of the second through fifth carpometacarpal joints. Clin Anat 2007;20(5):530-44.','10.1002/ca.20426','17072871','resume',['ligamentum_metacarpeum_interosseum'],'Trois ligaments interosseux entre les métacarpiens 2 à 5','10 poignets ; résumé seul'),
    ('dzwierzynski_1997','Dzwierzynski WW, Matloub HS, Yan JG, Deng S, Sanger JR, Yousif NJ. Anatomy of the intermetacarpal ligaments of the carpometacarpal joints of the fingers. J Hand Surg Am 1997;22(5):931-4.','10.1016/S0363-5023(97)80093-7','9330157','resume',['ligamentum_metacarpeum_interosseum'],'Deux ligaments interosseux disposés en V','10 cadavres ; résumé seul')]],
    S('kafka_2019','Kafka RM, Aveytua IL, Choi PJ, et al. Anatomico-radiological Study of the Bifurcate Ligament of the Foot with Clinical Significance. Cureus 2019;11(1):e3847.',P+'30891387/','10.7759/cureus.3847','30891387','resume','moyenne',['ligamentum_bifurcatum'],'Longueurs 22,7 ± 4,12 mm (calcanéonaviculaire) et 10,9 ± 2,53 mm (calcanéocuboïdien)','53 pieds embaumés'),
    S('demir_2019','Demir M, Güneri B. Geometric Morphology of the Coracoacromial Ligament: A Cadaveric Study. Biomed Res Int 2019;2019:3024769.',P+'30881984/','10.1155/2019/3024769','30881984','resume','moyenne',['ligamentum_coracoacromiale'],'Bord latéral 34,94 ± 4,59 mm, bord médial 33,58 ± 5,31 mm','60 épaules, sujets de 61 à 98 ans')])
    q=lambda *m:[n for n in L if any(x in n for x in m)]
    U=lambda id,st,d,i,b=False:dict(id=id,structures=st,description=d,impact=i,bloquante=b,etat='ouverte',resolution=None)
    J('incertitudes.json',[
    U('ligaments_non_vus',L,'Ligament placé d’après une description anatomique, pas observé sur les images de cette femme.','Trajet, forme et longueur réels du sujet inconnus ; ne pas mesurer ni planifier un geste sur ces pièces.',True),
    U('aucune_relecture',L,'Aucun anatomiste n’a relu ce ligament.','Une insertion peut être décalée ou erronée.',True),
    U('source_unique',[n for n in L if 'gray_1918' in next(s for s in ST if s['id']==n)['sources'] and re.sub(r'_(dx|sn)$','',n) not in SRC],'Insertion tirée d’un seul traité, l’édition de Gray de 1918.','Les descriptions plus récentes peuvent différer.',True),
    U('insertions_resumes',[n for n in L if re.sub(r'_(dx|sn)$','',n) in SRC],'Os reliés d’après des publications lues surtout en résumé ; point exact de l’insertion choisi par le projet sur l’os.','Position à quelques millimètres près, forme non établie.',True),
    U('interosseux_etroits',[n for n in L if 'interosseum' in n and re.sub(r'_(dx|sn)$','',n) in SRC],'Ligament placé là où l’écart entre les deux os est mesurable, car leurs surfaces se touchent presque dans le modèle.','Place, largeur et longueur indicatives.'),
    U('ulnocarpiens_origine',q('ulnocapitatum','ulnotriquetrum','ulnocarpale_palmare'),'Origine posée sur l’ulna. Une revue décrit une attache au ligament radio-ulnaire palmaire plutôt qu’à l’ulna.','Origine anatomique simplifiée.'),
    U('menisque_support',[n for n in L if 'menisc' in n or n.startswith(('ligamentum_transversum_genus','ligamentum_collaterale_tibiale_pars'))],'Attaché à un ménisque tracé à la main sur les coupes du sujet, non relu.','L’extrémité méniscale peut être décalée.'),
    U('transverse_genou_court',q('ligamentum_transversum_genus'),'Trajet repéré sur une bande visible entre les deux cornes antérieures sur les coupes axiales ; 23,5 et 21,2 mm (droite, gauche) contre 34 mm environ chez des femmes dans l’étude citée.','Identification de la bande non confirmée ; la part du ligament qui longe les ménisques n’est pas représentée.'),
    U('epaisseur_choisie',[n for n in L if re.sub(r'_(dx|sn)$','',n) not in EP],'Épaisseur choisie par le projet, sans mesure.','Volume et section sans valeur anatomique.'),
    U('ta2_non_individuel',[s['id'] for s in ST if s['ta2_id'] is None and not s.get('groupe')],'Ligament sans terme propre dans la Terminologia Anatomica.','Nom descriptif choisi par le projet ; il peut différer d’un auteur à l’autre.'),
    U('main_pied_petits',q('manus','pollicis','carp','triquetr','scapholun','trapezo','capitoham','pisom','pedis','hallucis','cuneo','cuneif','cubo','tarso','metatars'),'Petit ligament posé sur des os dont la limite est en partie placée à la main.','Position à quelques millimètres près.'),
    U('longitudinal_enveloppe',q('longitudinale'),'Le ligament suit une enveloppe lissée des corps vertébraux, calculée avant les disques du module disques_menisques.','Rapport avec les disques approximatif.'),
    U('rachis_calcule',q('flavum','interspin','intertransv','supraspin','costotrans','radiatum','lumbocost'),'Insertion repérée par calcul sur chaque vertèbre ou chaque côte, sans relevé individuel.','Niveau anatomique juste, contour approximatif.'),
    U('six_lombales',q('_l5_l6','_l6_s1','iliolumbale'),'Ce sujet a six vertèbres de type lombal : le niveau habituel de ce ligament est transposé à la sixième.','Étage non comparable aux descriptions à cinq vertèbres lombales.'),
    U('patellaire_court',q('ligamentum_patellae'),'55 à 57 mm dans le modèle contre environ 80 mm dans la description citée.','Position de la patella au scanner ou limite de la description ; cause non établie.'),
    U('dans_l_os',[l[0] for l in lignes if l[6]>20 or l[7]<-.8],'Une partie du ligament pénètre dans un os voisin, car l’espace entre les deux os est très étroit.','Chevauchement local de l’ordre du millimètre.')])
    J('variations.json',[dict(id='meniscofemoraux_frequence',structures=q('meniscofemorale'),description='Un ou deux ligaments méniscofémoraux selon les genoux. Les deux sont modélisés, sans preuve qu’ils existent chez cette femme.',frequence='Les deux 46 %, antérieur seul 23 %, postérieur seul 31 %, n = 26 ; en IRM, antérieur 55 % et postérieur 94 %, n = 49',population='Genoux de cadavres ; patients en IRM',sources=['kusayama_1994','de_abreu_2007']),dict(id='transverse_genou_absent',structures=q('transversum_genus'),description='Ligament transverse du genou parfois absent',frequence='Présent dans 34 à 94 % des genoux selon les études',population='Études citées par la source',sources=['tchekryguin_2025']),dict(id='scaphotriquetral_dorsal_attaches',structures=q('scaphotriquetrum_dorsale'),description='Le ligament intercarpien dorsal s’attache aussi au lunatum et parfois au trapèze. Seule la bande vers le scaphoïde est modélisée.',frequence='Scaphoïde 97 à 100 %, lunatum 75 à 90 %, trapèze 12,5 à 50 %',population='Études citées par la source',sources=['fermin_2023']),dict(id='ligament_calcaneocuboidien_absent',structures=q('pars_calcaneocuboidea'),description='Absence de la partie calcanéocuboïdienne du ligament bifurqué',frequence='9,4 %, n = 53',population='Pieds embaumés',sources=['kafka_2019']),dict(id='calcaneofibulaire_faisceaux',structures=q('ligamentum_calcaneofibulare'),description='Ligament calcanéofibulaire à deux ou trois faisceaux',frequence='22,2 % à deux faisceaux et 5,6 % à trois, n = 72',population='Membres inférieurs de cadavres',sources=['kitsoulis_2011']),dict(id='coracoacromial_formes',structures=q('coracoacromiale'),description='Forme du ligament coracoacromial : en V, en bande large, quadrangulaire, en Y ou à faisceaux multiples. Une bande simple est modélisée.',frequence='40 %, 20 %, 15 %, 15 % et 10 %, n = 60',population='Épaules de sujets de 61 à 98 ans',sources=['demir_2019'])])
    from collections import Counter;print(Counter(s['parent'] for s in ST));print(len(L));import random;random.seed(2)
    for s in random.sample([s for s in ST if not s.get('groupe')],45):print(s['terme_latin'],'|',s['terme_francais'],'|',s['parent'][10:])
    for s in ST:
        for m in s.get('mesures',[]):print(s['id'],m['nom'],m['valeur'],m['valeur_modele'])
