"""Fiches du module capsules_labrums ; usage : fiche.py <dépôt> <c.pkl>"""
import json,sys,pickle
from pathlib import Path
R=Path(sys.argv[1])/'modules';D=R/'capsules_labrums';O=pickle.load(open(sys.argv[2],'rb'))
grp=lambda id,l,f,p:dict(id=id,terme_latin=l,terme_francais=f,ta2_id=None,hors_ta2='Regroupement propre au projet',parent=p,groupe=True,mesures=[])
ST=[grp('capsulae_et_labra','Capsulae articulares et labra','Capsules articulaires et labrums',None),grp('labra_articularia','Labra articularia','Labrums','capsulae_et_labra'),grp('capsulae_articulares','Capsulae articulares','Capsules articulaires','capsulae_et_labra')]
def me(nom,val,disp,eff,src,mod,just=''):return dict(nom=nom,valeur=val,unite='mm',dispersion=disp,effectif=eff,statut='extrapole',sources=[src],justification='Valeur d’autres sujets'+just,valeur_modele=mod)
cs='capurro_soler_2026';res=' ; étude lue en résumé'
K=dict(
labrum_acetabuli=('Labrum acetabuli','Labrum acétabulaire',1880,None,['gray_1918',cs],lambda c:[me('Hauteur supérieure, femmes',6.29,'± 0,91',None,cs,6.3,' ; hauteur reprise pour construire la pièce, ce n’est pas un contrôle'+res),me('Hauteur postérieure, femmes',6.93,'± 0,70',None,cs,6.9,' ; même remarque'+res),me('Hauteur antérieure, femmes',5.03,'± 0,71',None,cs,5.0,' ; même remarque'+res)],'Bord libre triangulaire sur le rebord acétabulaire du sujet, interrompu à l’incisure. Hauteur tirée d’une série de femmes ; base de 4,5 mm et hauteur inférieure de 5,5 mm choisies par le projet.'),
labrum_glenoideum=('Labrum glenoideum','Labrum glénoïdal',1765,None,['gray_1918'],lambda c:[],'Anneau triangulaire sur le rebord glénoïdal du sujet. Section de 3,5 × 3,5 mm choisie par le projet.'),
zona_orbicularis=('Zona orbicularis','Zone orbiculaire',1874,None,['gray_1918'],lambda c:[],'Bande circulaire de 2 mm d’épaisseur au plus étroit de la capsule, à sa face profonde. Largeur et épaisseur choisies par le projet.'),
capsula_coxae=('Capsula articularis coxae','Capsule de la hanche',None,1,['gray_1918'],lambda c:[],'Insertions d’après la description citée : au-delà du labrum en haut et en arrière, près de son bord en avant ; ligne intertrochantérique en avant, col du fémur en arrière.'),
capsula_glenohumeralis=('Capsula articularis glenohumeralis','Capsule de l’épaule',None,1,['gray_1918','momma_2018'],lambda c:[],'Insertions : pourtour de la glène, col anatomique de l’humérus, plus bas en dedans.'),
capsula_cubiti=('Capsula articularis cubiti','Capsule du coude',None,1,['gray_1918','ablove_2006','weber_2009'],lambda c:[me('Distance de la pointe du processus coronoïde à l’insertion',2.36,'± 0,39',None,'ablove_2006',{'dx':4.4,'sn':4.8}[c],res),me('Même distance, autre étude',5.9,None,None,'weber_2009',{'dx':4.4,'sn':4.8}[c],' ; les deux études se contredisent'+res)],'Insertions : au-dessus des fosses coronoïdienne, radiale et olécrânienne, sous les épicondyles ; ulna et ligament annulaire.'),
capsula_genus=('Capsula articularis genus','Capsule du genou',None,1,['gray_1918','zibis_2021'],lambda c:[],'Nappe ouverte en avant, d’un bord de la patella à l’autre en passant par l’arrière. En avant et au-dessus de la patella, la description citée ne décrit pas de capsule fibreuse.'),
capsula_talocruralis=('Capsula articularis talocruralis','Capsule de la cheville',None,1,['gray_1918','tantigate_2018'],lambda c:[],'Insertions : marge articulaire du tibia et des malléoles, talus au-delà de la trochlée.'))
fr=lambda c:', côté droit' if c=='dx' else ', côté gauche'
virg=lambda x:str(x).replace('.',',')
IM={'coxae','glenohumeralis'}
N=sorted(O)
for n in N:
    b,c=n[:-3],n[-2:];l,f,t,h,src,m,j=K[b];lab=b.startswith('labrum');caps=b.startswith('capsula')
    ST.append(dict(id=n,terme_latin=f'{l} ({c})',terme_francais=f+fr(c),ta2_id=t,hors_ta2='La TA2 ne donne que le terme général « capsula articularis » (1536), sans terme propre à cette articulation' if h else None,parent='labra_articularia' if lab else 'capsulae_articulares',statut='extrapole',
     justification=j+(f' Épaisseur de {virg(O[n]["e"])} mm choisie par le projet.' if caps else ''),sources=[*src,'nlm_vhp'],
     simplifications=(['Section triangulaire régulière','Attaches des tendons et ligaments sur le labrum non représentées'] if lab else ['Nappe d’épaisseur constante, tendue entre ses insertions','Récessus synoviaux, replis et orifices des tendons non représentés'] if caps else ['Anneau séparé, alors que ses fibres se fondent dans la capsule']),
     mesures=m(c),geometrie=dict(source='nlm_vhp',individu='vh_femme',methode='Construit par calcul sur les os du sujet, sans segmentation sur ses images'),validation='V2',relectures=[]))
J=lambda f,d:(D/f).write_text(json.dumps(d,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')
J('structures.json',ST)
J('module.json',dict(id='capsules_labrums',titre='Capsules articulaires et labrums des grandes articulations',type_modele='individuel',individus=[dict(id='vh_femme',sexe='femme',age=None,source='nlm_vhp')],population_et_methode=None,recalage=None,usage_commercial=None,unite='mm',repere='LPS',fichier_glb='modele/capsules_labrums.glb'))
Q={s['id']:s for s in json.load(open(R/'squelette_tronc_membres/sources.json'))};q=lambda *m:[n for n in N if any(x in n for x in m)]
P='https://pubmed.ncbi.nlm.nih.gov/'
def s_(id,ref,pm,doi,lec,fia,st,don,lim,coh=None,acces=None,lic='Droits réservés ; seules des valeurs numériques sont citées',re_='interdite'):return dict(id=id,reference=ref,acces=acces or P+pm+'/',doi=doi,pmid=pm,lecture=lec,fiabilite=fia,structures_concernees=st,donnees_exploitables=don,limites=lim,licence=lic,reutilisation=re_,cohorte=coh)
nl=dict(Q['nlm_vhp']);nl['structures_concernees']=N;cr=dict(Q['nlm_vhp_cryosections']);cr['structures_concernees']=q('coxae','glenohum','labrum');cr['donnees_exploitables']='Coupes anatomiques en couleur à 0,33 mm ; contrôle visuel des hanches et des épaules';cr['limites']='Un seul sujet ; labrum et capsule peu distincts des tissus voisins'
J('sources.json',[nl,cr,
s_('gray_1918','Gray H. Anatomy of the Human Body, 20e édition (Lewis WH, éd.). Philadelphia: Lea & Febiger, 1918. Chapitre Syndesmology : épaule, coude, hanche, genou, articulation talocrurale.',None,None,'page','moyenne',N,'Lignes d’insertion des capsules ; labrum triangulaire à la coupe ; zone orbiculaire ; absence de capsule fibreuse en avant du genou','Traité ancien, lu en ligne ; presque aucune mesure',acces='https://theodora.com/anatomy/coxal_articulation_or_hip_joint.html',lic='Édition de 1918, domaine public aux États-Unis',re_='libre'),
s_('fipat_ta2','FIPAT. Terminologia Anatomica, 2e édition, partie 2. Federative International Programme for Anatomical Terminology, 2019.',None,None,'page','elevee',N,'Numéros 1765, 1880 et 1874 ; terme général « capsula articularis » 1536','Nomenclature seulement',acces='https://cdn.dal.ca/content/dam/dalhousie/pdf/library/FIPAT/TA2/FIPAT-TA2-Part-2.pdf',lic='CC BY-ND 4.0 ; termes isolés cités'),
*json.load(open(Path(__file__).with_name('sources_mesures.json')))])
U=lambda id,st,d,i,b=False:dict(id=id,structures=st,description=d,impact=i,bloquante=b,etat='ouverte',resolution=None)
J('incertitudes.json',[
U('aucune_relecture',N,'Aucun anatomiste n’a relu cette pièce.','Insertion ou forme possiblement erronée.',True),
U('construit_par_calcul',N,'Pièce construite par calcul sur les os. Elle n’est pas segmentée sur les images du sujet.','Forme, tension et épaisseur réelles inconnues ; ne pas mesurer ni planifier un geste sur cette pièce.',True),
U('non_superpose_aux_coupes',q('cubiti','genus','talocruralis'),'Pièce non superposée aux coupes anatomiques, contrairement à la hanche et à l’épaule.','Écart avec les tissus du sujet inconnu.',True),
U('superposition_ligaments',q('capsula'),'Les ligaments voisins épaississent la capsule dans la réalité. Ici, ils sont des pièces séparées qui la traversent en partie : jusqu’à 83 % de leur volume pour la partie profonde du ligament collatéral tibial, 74 % pour le ligament pubofémoral.','Capsule et ligaments ne forment pas un plan de dissection réaliste.'),
U('orifices',q('capsula'),'Orifices et prolongements non représentés : tendon du long biceps, bourse du subscapulaire, bourse suprapatellaire, tendon du poplité, bourse de l’iliopsoas.','Capsule plus fermée que dans la réalité.'),
U('insertion_coronoide',q('cubiti'),'Deux études donnent des distances différentes entre la pointe du processus coronoïde et l’insertion : 2,36 et 5,9 mm. Le modèle se place entre les deux.','Insertion à quelques millimètres près.'),
U('capsule_coude_os',q('capsula_cubiti'),'La capsule entre par endroits dans l’humérus près de l’épicondyle médial : 0,4 % de la surface à droite, 3,7 mm au plus.','Contact local non réaliste.'),
U('ligament_croise_posterieur',q('genus'),'La capsule recouvre environ 19 % du ligament croisé postérieur près du tibia.','Rapport entre capsule et ligament croisé postérieur approximatif.'),
U('capsules_absentes',q('capsula_glenohumeralis'),'Capsules non modélisées : articulations acromioclaviculaire, sternoclaviculaire, temporomandibulaire, vertébrales, sacro-iliaque, du poignet, de la main, du pied et tibiofibulaire proximale.','Ensemble des capsules incomplet.')])
J('variations.json',[])
print(len(N))
