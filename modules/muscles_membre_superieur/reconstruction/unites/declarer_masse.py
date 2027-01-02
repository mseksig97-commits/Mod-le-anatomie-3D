"""Déclare la masse idéalisée dans les cinq modules de muscles. declarer_masse.py <dépôt> <finis.json> <masse.json> <autres.npz>. Peut être relancé."""
import sys,json,re,numpy as np
from pathlib import Path
R=Path(sys.argv[1])/'modules';FI=json.load(open(sys.argv[2]));MA=json.load(open(sys.argv[3]));LB=json.load(open('/tmp/mu/ligne_blanche.json'))
MI='gluteus_maximus gluteus_medius gluteus_minimus rectus_femoris vastus_lateralis vastus_intermedius vastus_medialis semimembranosus semitendinosus biceps_femoris_caput_longum biceps_femoris_caput_breve adductor_magnus gracilis sartorius tensor_fasciae_latae psoas_major iliacus gastrocnemius_caput_laterale gastrocnemius_caput_mediale soleus tibialis_anterior extensor_digitorum_longus_et_fibularis_tertius extensor_hallucis_longus'.split()
def lire(p):return json.loads(p.read_text())
def ecrire(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=1)+'\n')
fr=lambda x:f'{x:.2f}'.rstrip('0').rstrip('.').replace('.',',')
S1='Forme idéalisée : surface fortement lissée le long des fibres, creux et bosses du relevé effacés'
for m in('muscles_membre_superieur','muscles_tronc_epaule','muscles_membre_inferieur','muscles_tronc','muscles_tete_cou'):
    d=R/m;s=lire(d/'structures.json');mus=[];mi=[];aut=[]
    for x in s:
        n=x['id']
        if n in FI:
            c=re.sub('^(musculus|musculi)_','',n)[:-3];f=MA[n][1];mus.append(n);src=c in MI
            if src:mi.append(n)
            L=[y for y in x['simplifications'] if not y.startswith(('Forme idéalisée','Volume visé','Déplacé par'))]+[S1]
            L.append((f'Volume visé : {fr(f)} fois celui du sujet, '+('d’après la moyenne de sprinteurs masculins ramenée à la taille du squelette' if src else 'facteur choisi, sans mesure publiée')) if f!=1 else 'Déplacé par le grossissement des muscles voisins, sans grossissement propre')
            x['simplifications']=L
            if src and 'miller_2024' not in x['sources']:x['sources'].append('miller_2024')
            for q in x.get('mesures',[]):
                if q['nom'].startswith('Volume de la pièce'):q['valeur']=q['valeur_modele']=FI[n];q['justification']='Mesuré sur ce modèle idéalisé ; ce n’est pas le volume du muscle du sujet'
            if 'idéalisée' not in x['geometrie']['methode']:x['geometrie']['methode']+=' ; forme et volume idéalisés ensuite (homme musclé)'
        elif not x.get('groupe') and re.search('fascia|aponeurosis|retinac|tractus|septum|platysma|lamina|linea',n):aut.append(n)
    if m=='muscles_tronc':
        for x in s:
            if x['id']=='linea_alba':
                x['simplifications']=[y for y in x['simplifications'] if not y.startswith('Largeur choisie')]+['Largeur choisie, plus fine que celle du sujet et proche des plus petites valeurs publiées']
                for q in x.get('mesures',[]):print('mesure ligne blanche',q['nom'],q['valeur'],q.get('valeur_modele'))
    ecrire(d/'structures.json',s)
    i=[x for x in lire(d/'incertitudes.json') if x['id'] not in('masse_idealisee','fascias_reposes','ligne_blanche_large','ligne_blanche_choisie','paroi_abdominale_choisie')]
    N=lambda **k:dict(k,bloquante=True,etat='ouverte',resolution=None)
    i.append(N(id='masse_idealisee',structures=mus,description='Relief lissé et volumes agrandis pour figurer un homme musclé, sur le squelette d’une femme. '+('Fessiers, cuisse et jambe suivent les volumes moyens de 31 sprinteurs, par groupe ; les autres facteurs sont choisis.' if mi else 'Les facteurs de grossissement sont choisis, sans mesure publiée.'),impact='Ne plus lire ici la musculature du sujet. Volumes, épaisseurs, contours et rapports fins ne sont pas ceux d’une personne réelle.'))
    if aut:i.append(N(id='fascias_reposes',structures=aut,description='Pièces déplacées avec les muscles agrandis, puis repoussées hors d’eux par calcul. Les cloisons profondes et les fascias de la scapula restent en partie traversés par les muscles.',impact='Contact entre fascia et muscle non fiable.'))
    if m=='muscles_tronc':
        i.append(N(id='ligne_blanche_choisie',structures=['linea_alba'],description=f'Largeur choisie, de {LB["min"]} à {LB["max"]} mm. Le relevé du sujet donnait de 9 à 48 mm. Les études lues donnent en moyenne 7 à 13 mm chez des femmes jeunes sans grossesse (beer_2009) et des médianes de 3 à 25 mm chez des adultes des deux sexes (kaufmann_2022).',impact='Ne pas prendre cette largeur pour une mesure.'))
        i.append(N(id='paroi_abdominale_choisie',structures=[x for x in('musculus_rectus_abdominis_dx','musculus_rectus_abdominis_sn','musculus_obliquus_externus_abdominis_dx','musculus_obliquus_externus_abdominis_sn') if x in mus],description='Trous du relevé de l’oblique externe comblés, haut du droit de l’abdomen et de sa gaine construit jusqu’aux cartilages 5 à 7, ventre rendu moins saillant, creux dessinés aux intersections tendineuses.',impact='Bords, épaisseur et profondeur des creux non observés.'))
    if m=='muscles_tronc_epaule' and any('latissimus' in x for x in mus):i.append(N(id='paroi_abdominale_choisie',structures=[x for x in mus if 'latissimus' in x],description='Trous du relevé de l’aponévrose du grand dorsal comblés par calcul.',impact='Étendue réelle de l’aponévrose non observée à ces endroits.'))
    for x in i:
        if x['id']=='paroi_abdominale_choisie' and m!='muscles_tronc':x['id']='trous_combles'
    k=[];vus=set()
    for x in i:
        if x['id'] not in vus:k.append(x);vus.add(x['id'])
    ecrire(d/'incertitudes.json',k)
    o=[x for x in lire(d/'sources.json') if x['id'] not in('miller_2024','kaufmann_2022')]
    if mi:o.append(dict(id='miller_2024',reference='Miller R, Balshaw TG, Massey GJ, Maeo S, Lanza MB, Haug B, Johnston M, Allen SJ, Folland JP. Sex differences in muscle morphology between male and female sprinters. J Appl Physiol. 2024;136(6):1568-1579.',acces='https://doi.org/10.1152/japplphysiol.00009.2023',doi='10.1152/japplphysiol.00009.2023',pmid='38660724',lecture='texte-integral',fiabilite='elevee',structures_concernees=mi,donnees_exploitables='Volumes de 23 muscles ou loges du membre inférieur en IRM 3 T, 31 sprinteurs et 22 sprinteuses (tableau 2)',limites='Sprinteurs entraînés, d’une taille moyenne de 1,78 m ; volumes multipliés par 0,87 pour un squelette de 1,70 m',licence='À vérifier ; seules des mesures sont citées',reutilisation='a-verifier',cohorte=None))
    if m=='muscles_tronc':o.append(dict(id='kaufmann_2022',reference='Kaufmann RL, Reiner CS, Dietz UA, Clavien PA, Vonlanthen R, Käser SA. Normal width of the linea alba, prevalence, and risk factors for diastasis recti abdominis in adults, a cross-sectional study. Hernia. 2022;26(2):609-618.',acces='https://doi.org/10.1007/s10029-021-02493-7',doi='10.1007/s10029-021-02493-7',pmid='34609664',lecture='resume',fiabilite='elevee',structures_concernees=['linea_alba'],donnees_exploitables='Largeur médiane de la ligne blanche au scanner chez 329 adultes : 3 mm au processus xiphoïde, 22 mm à 3 cm au-dessus de l’ombilic, 25 mm à l’ombilic, 14 mm à 2 cm au-dessous',limites='Résumé seulement',licence='À vérifier ; seules des mesures sont citées',reutilisation='a-verifier',cohorte=None))
    ecrire(d/'sources.json',o)
    j=lire(d/'module.json');j['type_modele']='reference';j['population_et_methode']='Muscles relevés sur une femme (vh_femme), puis lissés et agrandis pour figurer un homme musclé sur ce même squelette. '+('Volumes visés du membre inférieur : moyennes de 31 sprinteurs (miller_2024), par groupe, ramenées à la taille du squelette ; autres facteurs choisis.' if mi else 'Facteurs de grossissement choisis.')+' Méthode : modules/muscles_membre_superieur/reconstruction/unites/README.md.'
    ecrire(d/'module.json',j);print(m,len(mus),len(mi),len(aut))
