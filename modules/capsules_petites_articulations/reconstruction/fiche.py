"""Fiches du module capsules_petites_articulations ; usage : fiche.py <dépôt> <p.pkl>"""
import json,sys,pickle,re
from pathlib import Path
R=Path(sys.argv[1])/'modules';D=R/'capsules_petites_articulations';O=pickle.load(open(sys.argv[2],'rb'));N=sorted(O)
g=lambda id,l,f,p:dict(id=id,terme_latin=l,terme_francais=f,ta2_id=None,hors_ta2='Regroupement propre au projet',parent=p,groupe=True,mesures=[])
A='capsulae_articulationum_minorum'
ST=[g(A,'Capsulae articulares articulationum minorum','Capsules des petites articulations',None)]+[g('capsulae_'+i,l,f,A) for i,l,f in(
 ('columnae','Capsulae columnae vertebralis et cranii','Capsules du rachis, du crâne et de la mâchoire'),('costarum','Capsulae articulationum costovertebralium','Capsules costovertébrales'),
 ('membri_superioris','Capsulae membri superioris','Capsules du membre supérieur'),('membri_inferioris','Capsulae membri inferioris','Capsules du membre inférieur'))]
DG={'1':'pouce','2':'2e doigt','3':'3e doigt','4':'4e doigt','5':'5e doigt'};OR={'1':'hallux','2':'2e orteil','3':'3e orteil','4':'4e orteil','5':'5e orteil'}
GEN='Insertions près du pourtour des surfaces articulaires, repérées par calcul sur les os du sujet.'
DIG=GEN+' Gray (1918) ne décrit pas de capsule à ces articulations, mais des ligaments palmaires ou plantaires et collatéraux ; son existence vient d’articles récents.'
MC=['hunter_smith_2015','sato_2018'];PIP=['chikenji_2010','punsola_izard_2025']
def desc(b):
    """latin, français, groupe, article TA2, sources, justification"""
    x=b[8:]
    F=dict(atlantooccipitalis=('atlantooccipitalis','atlantooccipitale','columnae','',[],GEN),atlantoaxialis_lateralis=('atlantoaxialis lateralis','atlantoaxiale latérale','columnae','',[],GEN),
     temporomandibularis=('temporomandibularis','temporomandibulaire','columnae',1622,['christo_2005'],'Insertions placées à la main sur les os : pourtour de la fosse mandibulaire et tubercule articulaire, pôles latéral et médial puis col du condyle. Bouche ouverte, comme sur le scanner.'),
     sternoclavicularis=('sternoclavicularis','sternoclaviculaire','membri_superioris',1750,[],GEN),acromioclavicularis=('acromioclavicularis','acromioclaviculaire','membri_superioris',1744,['stine_2009'],GEN+' Recul des insertions repris d’une étude cadavérique.'),
     radiocarpea=('radiocarpea','radiocarpienne','membri_superioris',1786,[],GEN),carpometacarpea_pollicis=('carpometacarpea pollicis','carpométacarpienne du pouce','membri_superioris',1830,[],GEN),
     ossis_pisiformis=('ossis pisiformis','de l’os pisiforme','membri_superioris','',[],GEN),tibiofibularis=('tibiofibularis','tibiofibulaire proximale','membri_inferioris',1909,[],GEN),
     subtalaris=('subtalaris','subtalaire, surface postérieure','membri_inferioris',1924,[],GEN+' Limitée à la surface postérieure.'))
    if x in F:return F[x]
    if m:=re.fullmatch(r'zygapophysialis_(\w)(\d+)_(\w)(\d+)',x):
        s=f'{m[1].upper()}{int(m[2])}-{m[3].upper()}{int(m[4])}';return 'zygapophysialis '+s,'zygapophysaire '+s,'columnae',1707,[],GEN
    if m:=re.fullmatch(r'capitis_costae_(\d+)',x):return f'capitis costae {int(m[1])}',f'de la tête de la côte {int(m[1])}','costarum','',[],GEN
    if m:=re.fullmatch(r'costotransversaria_(\d+)',x):return f'costotransversaria {int(m[1])}',f'costotransversaire de la côte {int(m[1])}','costarum','',[],GEN
    if m:=re.fullmatch(r'metacarpophalangea_(\d)',x):return f'metacarpophalangea {m[1]}',f'métacarpophalangienne du {DG[m[1]]}','membri_superioris',1835,MC,DIG
    if m:=re.fullmatch(r'metatarsophalangea_(\d)',x):return f'metatarsophalangea {m[1]}',f'métatarsophalangienne de l’{OR[m[1]]}' if m[1]=='1' else f'métatarsophalangienne du {OR[m[1]]}','membri_inferioris',1964,[],DIG.replace(' ; son existence vient d’articles récents.','. Capsule supposée par analogie avec la main ; aucune source propre à cette articulation n’a été retenue.')
    if m:=re.fullmatch(r'interphalangea_(proximalis_|distalis_)?(manus|pedis)_(\d)',x):
        p=dict(proximalis_=' proximale',distalis_=' distale').get(m[1],'');l=dict(proximalis_=' proximalis',distalis_=' distalis').get(m[1],'');h=m[2]=='manus'
        return f'interphalangea{l} {m[2]} {m[3]}',f'interphalangienne{p} '+(f'du {DG[m[3]]}' if h else f'de l’{OR[m[3]]}' if m[3]=='1' else f'du {OR[m[3]]}'),'membri_superioris' if h else 'membri_inferioris',({'proximalis_':1840,'distalis_':1841}.get(m[1],1842) if h else {'proximalis_':1969,'distalis_':1970}.get(m[1],1971)),(['acar_2024'] if m[3]=='1' else PIP if m[1]=='proximalis_' else []) if h else ['waizy_2014'],DIG if not h or m[3]=='1' or m[1]=='proximalis_' else DIG.replace(' ; son existence vient d’articles récents.','. Capsule supposée par analogie avec l’articulation proximale.')
    raise SystemExit(b)
SR={}
for n in N:
    b,c=n[:-3],n[-2:];l,f,gr,t,s,j=desc(b);SR[n]=s
    me=[dict(nom=k,valeur=v,unite='mm',dispersion=d,effectif=28,statut='extrapole',sources=['stine_2009'],justification='Valeur d’autres sujets, reprise pour placer l’insertion : ce n’est pas un contrôle ; étude lue en résumé',valeur_modele=v) for k,v,d in(('Insertion depuis le bord médial de l’acromion',2.8,'2,3 à 3,3'),('Insertion depuis l’extrémité latérale de la clavicule',3.5,'2,9 à 3,9'))] if 'acromio' in n else []
    ST.append(dict(id=n,terme_latin=f'Capsula articularis {l} ({c})',terme_francais=f'Capsule {f}, côté '+('droit' if c=='dx' else 'gauche'),ta2_id=None,hors_ta2='La TA2 ne donne que le terme général « capsula articularis » (1536)'+(f' ; l’articulation porte le numéro {t}' if t else ''),parent='capsulae_'+gr,statut='extrapole',
     justification=j+f' Épaisseur de {str(O[n]["e"]).replace(".",",")} mm choisie par le projet.',sources=['gray_1918',*s,'nlm_vhp'],
     simplifications=['Nappe d’épaisseur constante, tendue entre ses insertions','Récessus synoviaux, replis et fusion avec ligaments et tendons non représentés'],mesures=me,
     geometrie=dict(source='nlm_vhp',individu='vh_femme',methode='Construit par calcul sur les os du sujet, sans segmentation sur ses images'),validation='V2',relectures=[]))
J=lambda f,d:(D/f).write_text(json.dumps(d,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')
J('structures.json',ST);J('variations.json',[])
m=json.load(open(R/'capsules_labrums/module.json'));m.update(id='capsules_petites_articulations',titre='Capsules des petites articulations',fichier_glb='modele/capsules_petites_articulations.glb');J('module.json',m)
Q={s['id']:s for s in json.load(open(R/'capsules_labrums/sources.json'))}
nl=dict(Q['nlm_vhp'],structures_concernees=N);gr=dict(Q['gray_1918'],structures_concernees=N,acces='https://theodora.com/anatomy/articulations_of_the_vertebral_column.html',donnees_exploitables='Lignes d’insertion des capsules du rachis, des côtes, de la mâchoire, de la clavicule, du poignet, du pouce, du pisiforme, de la tibiofibulaire et de la subtalaire ; absence de capsule décrite aux doigts et aux orteils')
gr['reference']='Gray H. Anatomy of the Human Body, 20e édition (Lewis WH, éd.). Philadelphia: Lea & Febiger, 1918. Chapitre Syndesmology : rachis, crâne, mandibule, côtes, clavicule, poignet, main, tibia et fibula, pied.'
fi=dict(Q['fipat_ta2'],structures_concernees=N,donnees_exploitables='Terme général « capsula articularis » (1536) et numéros des articulations')
def s_(id,ref,pm,doi,don,lim,coh=None):return dict(id=id,reference=ref,acces=f'https://pubmed.ncbi.nlm.nih.gov/{pm}/',doi=doi,pmid=pm,lecture='resume',fiabilite='moyenne',structures_concernees=[n for n in N if id in SR[n]],donnees_exploitables=don,limites='Résumé seul'+lim,licence='Non relevée ; seuls des faits et des valeurs numériques sont cités',reutilisation='interdite',cohorte=coh)
J('sources.json',[nl,gr,fi,
s_('stine_2009','Stine IA, Vangsness CT Jr. Analysis of the capsule and ligament insertions about the acromioclavicular joint: a cadaveric study. Arthroscopy 2009;25(9):968-74.','19732634','10.1016/j.arthro.2009.04.072','Insertion à 2,8 mm (2,3 à 3,3) du bord médial de l’acromion et à 3,5 mm (2,9 à 3,9) de l’extrémité de la clavicule','','28 épaules'),
s_('christo_2005','Christo JE, Bennett S, Wilkinson TM, et al. Discal attachments of the human temporomandibular joint. Aust Dent J 2005;50(3):152-60.','16238212','10.1111/j.1834-7819.2005.tb00354.x','Insertion latérale au pôle latéral du condyle, médiale au pôle médial','','10 articulations'),
s_('punsola_izard_2025','Punsola-Izard V, Schultz KS, Llusà-Perez M, et al. Prioritize proximal interphalangeal joint extension, a cadaver study clarifying PIPJ neutral position and joint capsular behavior. J Hand Ther 2025;38(3):558-565.','39979167','10.1016/j.jht.2024.12.015','Existence d’une capsule interphalangienne proximale','','15 doigts'),
s_('chikenji_2010','Chikenji T, Suzuki D, Fujimiya M, et al. Distribution of nerve endings in the human proximal interphalangeal joint and surrounding structures. J Hand Surg Am 2010;35(8):1286-93.','20630670','10.1016/j.jhsa.2010.04.026','Capsule dorsale, radiale et ulnaire, et plaque palmaire de l’interphalangienne proximale',''),
s_('hunter_smith_2015','Hunter-Smith DJ, Slattery PG, Rizzitelli A, et al. The Dorsal Triangular Fibrocartilage of the Metacarpophalangeal Joint: A Cadaveric Study. J Hand Surg Am 2015;40(7):1410-5.','25944552','10.1016/j.jhsa.2015.03.019','Fibrocartilage dorsal compris dans la capsule métacarpophalangienne',''),
s_('sato_2018','Sato T, Nimura A, Yamaguchi R, et al. Intramuscular Tendon of the Adductor Pollicis and Underlying Capsule of the Metacarpophalangeal Joint: An Anatomical Study With Possible Implications for the Stener Lesion. J Hand Surg Am 2018;43(7):682.e1-682.e8.','29395587','10.1016/j.jhsa.2017.12.009','Capsule métacarpophalangienne du pouce',' ; pouce seulement'),
s_('acar_2024','Acar B, Unal M, May H, et al. Distribution of nerve endings in human thumb interphalangeal joint. J Anat 2024;244(3):468-475.','37946592','10.1111/joa.13970','Interphalangienne du pouce',''),
s_('waizy_2014','Waizy H, Abbara-Czardybon M. [Arthodesis of the proximal and distal interphalangeal joint]. Oper Orthop Traumatol 2014;26(3):307-21; uqiz 322.','24924511','10.1007/s00064-014-0309-0','Capsule interphalangienne des orteils, incisée pendant l’opération',' ; article de technique chirurgicale')])
q=lambda *m:[n for n in N if any(x in n for x in m)]
U=lambda id,st,d,i,b=False:dict(id=id,structures=st,description=d,impact=i,bloquante=b,etat='ouverte',resolution=None)
J('incertitudes.json',[
U('aucune_relecture',N,'Aucun anatomiste n’a relu cette pièce.','Insertion ou forme possiblement erronée.',True),
U('construit_par_calcul',N,'Pièce construite par calcul sur les os. Elle n’est ni segmentée ni superposée aux images du sujet.','Forme, tension et épaisseur réelles inconnues ; ne pas mesurer ni planifier un geste sur cette pièce.',True),
U('interligne_non_visible',q('phalangea','ossis_pisiformis','carpometacarpea'),'Les os se touchent ou presque dans le modèle : l’étendue des surfaces articulaires est déduite de leur forme, pas vue.','Insertion à quelques millimètres près.'),
U('capsule_non_decrite',q('phalangea'),'Gray (1918) ne décrit pas de capsule à cette articulation. Son existence vient d’articles lus en résumé ou d’une analogie avec une articulation voisine.','Capsule et ligaments collatéraux, palmaires ou plantaires en partie confondus.'),
U('contacts_os',N,'La nappe est posée sur les os : 22 % de son volume les pénètre en médiane, 38 % au plus.','Volume de la pièce non interprétable.'),
U('longueur_irreguliere',q('atlantooccipitalis_dx'),'La nappe s’étire par endroits jusqu’à 23 mm, soit 3,3 fois sa longueur médiane.','Insertion locale à revoir.'),
U('axe_dans_os',q('zygapophysialis','capitis_costae','costotransversaria'),'Les insertions trop étirées ont été ramenées au bord des surfaces articulaires. En contrepartie, l’axe de la nappe entre par endroits dans l’os : 2,5 mm au plus, et jusqu’à 14 % de la surface (C6-C7 à gauche). À la tête de la septième côte droite, la partie haute de la capsule disparaît dans l’interligne.','Contacts locaux non réalistes.'),
U('bouche_ouverte',q('temporomandibularis'),'Le sujet a la bouche ouverte et son disque articulaire n’est pas modélisé. À gauche, le côté latéral de la nappe est très échancré autour du condyle.','Forme non transposable à la bouche fermée.'),
U('capsules_absentes',q('radiocarpea','subtalaris'),'Capsules non modélisées : sacro-iliaque, radio-ulnaire distale, médiocarpienne et intercarpiennes, carpométacarpiennes 2 à 5, atlantoaxiale médiane, sternocostales, talocalcanéonaviculaire, calcanéocuboïdienne et autres articulations du tarse et tarsométatarsiennes.','Ensemble des capsules incomplet.')])
import collections;print(len(N),collections.Counter(s.get('parent') for s in ST));print([s['terme_francais'] for s in ST[5::13]])
