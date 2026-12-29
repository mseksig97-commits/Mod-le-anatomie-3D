"""Fiches du module disques_menisques ; usage : fiche.py <dépôt> <disques.pkl> <maillages.npz>"""
import json,re,sys,pickle,numpy as np
from pathlib import Path
R=Path(sys.argv[1])/'modules';D=R/'disques_menisques';D.mkdir(exist_ok=True)
I=pickle.load(open(sys.argv[2],'rb'));Z=np.load(sys.argv[3]);fr={s['id']:s['terme_francais'] for m in('thorax_squelette','squelette_tronc_membres') for s in json.load(open(R/m/'structures.json'))}
grp=lambda id,l,f,p,t=None,h='Regroupement propre au projet':dict(id=id,terme_latin=l,terme_francais=f,ta2_id=t,hors_ta2=None if t else h,parent=p,groupe=True,mesures=[])
ST=[grp('disci_et_menisci','Disci intervertebrales et menisci','Disques intervertébraux et ménisques',None),grp('disci_intervertebrales','Disci intervertebrales','Disques intervertébraux','disci_et_menisci'),grp('menisci_genus','Menisci genus','Ménisques du genou','disci_et_menisci')]
BACH={'t12_l1':(4.8,.8),'l1_l2':(5.8,.9),'l2_l3':(6.9,1.1),'l3_l4':(7.6,1.2),'l4_l5':(8.5,1.6),'l6_s1':(8.6,1.8)}
S=lambda k:k.upper().replace('_','-').replace('T0','T')
H={};DI=[]
for n,i in I.items():
    k=n.replace('discus_intervertebralis_','');DI.append(n);h=round((i['avant']+i['milieu']+i['arriere'])/3,1);H[k]=h;m=[]
    if k in BACH:m=[dict(nom='Hauteur, moyenne des bords et du centre, femmes',valeur=BACH[k][0],unite='mm',dispersion=f'± {BACH[k][1]}'.replace('.',','),effectif=131,statut='extrapole',sources=['bach_2019'],justification='Valeur d’autres sujets, une seule étude lue en résumé'+(' ; niveau L5-S1 de l’étude comparé à L6-S1, faute de sixième vertèbre lombale dans l’étude' if k=='l6_s1' else ''),valeur_modele=h)]
    ST.append(dict(id=n,terme_latin='Discus intervertebralis '+S(k),terme_francais='Disque intervertébral '+S(k),ta2_id=1684,hors_ta2=None,parent='disci_intervertebrales',statut='extrapole',justification='Bords du disque non distingués des tissus voisins au scanner. Hauteur mesurée entre les deux plateaux osseux du sujet ; contour déduit de leur étendue commune.',sources=['nlm_vhp'],simplifications=['Anneau fibreux, noyau pulpeux et plaques cartilagineuses non séparés','Bombement du bord choisi par le projet, 0,8 mm au plus'],mesures=m,geometrie=dict(source='nlm_vhp',individu='vh_femme',methode='Espace entre les plateaux vertébraux du modèle, limité à leur contour commun et vérifié sur le scanner'),validation='V2',relectures=[]))
ME=[]
for b,l,f,t in(('medialis','Meniscus medialis','Ménisque médial',1888),('lateralis','Meniscus lateralis','Ménisque latéral',1885)):
    for c,cf in(('dx','droit'),('sn','gauche')):
        n=f'meniscus_{b}_{c}';ME.append(n)
        ST.append(dict(id=n,terme_latin=f'{l} ({c})',terme_francais=f'{f}, côté {cf}',ta2_id=t,hors_ta2=None,parent='menisci_genus',statut='incertain',justification=None,sources=['nlm_vhp_cryosections','nlm_vhp'],simplifications=['Contours tracés à la main sur des sections radiaires puis interpolés','Écarté de 0,1 mm des os là où il s’y enfonçait, 1,2 mm au plus'],mesures=[],geometrie=dict(source='nlm_vhp_cryosections',individu='vh_femme',methode='Contours relevés sur les cryosections à 0,33 mm du même sujet, placés sur le tibia du modèle par recalage rigide'),validation='V2',relectures=[]))
T=[s for s in ST if not s.get('groupe')];assert len(T)==28 and {s['id'] for s in T}=={k.split('/')[0] for k in Z.files}
J=lambda f,d:(D/f).write_text(json.dumps(d,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')
J('structures.json',ST)
J('module.json',dict(id='disques_menisques',titre='Disques intervertébraux et ménisques',type_modele='individuel',individus=[dict(id='vh_femme',sexe='femme',age=None,source='nlm_vhp')],population_et_methode=None,recalage=None,usage_commercial=None,unite='mm',repere='LPS',fichier_glb='modele/disques_menisques.glb'))
Q={s['id']:s for s in json.load(open(R/'squelette_tronc_membres/sources.json'))};cr=dict(Q['nlm_vhp_cryosections']);cr['structures_concernees']=ME;cr['donnees_exploitables']='Coupes anatomiques en couleur, 0,33 mm dans les trois directions ; avf2200a à avf2289c pour les genoux';cr['limites']='Un seul sujet, état des ménisques non évalué par un spécialiste ; genoux un peu plus fléchis ou étendus que sur le scanner, 4° environ'
J('sources.json',[Q['nlm_vhp'],cr,dict(id='bach_2019',reference='Bach K, Ford J, Foley R, Januszewski J, Murtagh R, Decker S, Uribe JS. Morphometric Analysis of Lumbar Intervertebral Disc Height: An Imaging Study. World Neurosurg 2019;124:e106-e118.',acces='https://pubmed.ncbi.nlm.nih.gov/30579030/',doi='10.1016/j.wneu.2018.12.014',pmid='30579030',lecture='resume',fiabilite='moyenne',structures_concernees=[n for n in DI if n[24:] in BACH],donnees_exploitables='Hauteur moyenne des disques de T12-L1 à L5-S1 chez 131 femmes, moyenne de trois mesures sur le plan médian',limites='Lue en résumé ; une seule étude ; cinq vertèbres lombales, alors que ce sujet en a six',licence='Droits réservés ; seules des valeurs numériques sont citées',reutilisation='interdite',cohorte=None)])
U=lambda id,st,d,i,b=False:dict(id=id,structures=st,description=d,impact=i,bloquante=b,etat='ouverte',resolution=None)
q=lambda *k:['discus_intervertebralis_'+x for x in k]
J('incertitudes.json',[
U('aucune_relecture',DI+ME,'Aucun anatomiste n’a relu cette pièce.','Contour ou épaisseur possiblement erronés.',True),
U('contour_disque',DI,'Le bord du disque ne se distingue pas des tissus voisins au scanner : le contour suit l’étendue commune des deux plateaux.','Une hernie ou un bombement réel de ce sujet ne serait pas représenté.',True),
U('disques_thoraciques_minces',q('t02_t03','t03_t04','t04_t05','t05_t06','t06_t07'),'Interligne presque fermé en avant, avec des ponts osseux antérieurs. Une épaisseur minimale de 0,3 mm est imposée.','En avant, le disque est presque nul et peut chevaucher l’os de quelques dixièmes de millimètre.'),
U('contours_coupes',q('c2_c3','c3_c4','l6_s1'),'Contour coupé à la main : débord derrière l’uncus gauche en C2-C3 et C3-C4, cornes postérolatérales en L6-S1.','Bord postérolatéral approximatif.'),
U('six_lombales_disques',q('l5_l6','l6_s1'),'Ce sujet a six vertèbres de type lombal.','Étages non comparables un à un aux études à cinq vertèbres lombales.'),
U('menisques_contours',ME,'Contours tracés à la main par l’auteur du modèle seul ; les cornes et leurs attaches sont moins nettes que le corps.','Forme des cornes approximative ; une lésion méniscale n’a pas été recherchée.',True),
U('menisques_position',ME,'Ménisques relevés sur les cryosections, puis placés sur le tibia du scanner. La flexion du genou diffère d’environ 4° entre les deux images.','Contact avec le fémur non exact ; ne pas étudier la congruence sur ce modèle.'),
U('menisques_sans_mesure',ME,'Aucune mesure publiée n’a été retenue pour comparer ces ménisques.','Vraisemblance des dimensions non contrôlée.')])
J('variations.json',[])
print(H)
