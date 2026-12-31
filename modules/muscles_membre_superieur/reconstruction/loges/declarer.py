"""Déclare la coiffe refaite dans structures, sources, incertitudes et paramètres. declarer.py <dépôt> <finis.json>. Peut être relancé."""
import sys,json
from pathlib import Path
R=Path(sys.argv[1])/'modules';FI=json.load(open(sys.argv[2]));lire=lambda p:json.loads(p.read_text())
def ecrire(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=1)+'\n')
C={'supraspinatus':'De la fosse supra-épineuse à la facette supérieure du tubercule majeur.','infraspinatus':'De la fosse infra-épineuse à la facette moyenne du tubercule majeur.','teres_minor':'Du bord latéral de la scapula, face dorsale, à la facette inférieure du tubercule majeur.','subscapularis':'De la fosse subscapulaire au tubercule mineur.'}
ids=[f'musculus_{c}_{s}' for c in C for s in('dx','sn')]
G={'teres_major':'De la face dorsale de l’angle inférieur de la scapula à la crête du tubercule mineur.','coracobrachialis':'De la pointe du processus coracoïde au bord médial de l’humérus, à mi-diaphyse.','biceps_brachii':'Chef court depuis le processus coracoïde, chef long depuis le tubercule supraglénoïdal, par le sillon intertuberculaire ; terminaison sur la tubérosité du radius.','brachialis':'De la moitié distale de la face antérieure de l’humérus à la tubérosité de l’ulna.','triceps_brachii_caput_longum':'Du tubercule infraglénoïdal à l’olécrâne.','triceps_brachii_caput_laterale':'De la face postérieure de l’humérus, au-dessus du sillon du nerf radial, à l’olécrâne.','triceps_brachii_caput_mediale':'De la face postérieure de l’humérus, au-dessous du sillon du nerf radial, à l’olécrâne.'}
ids2=[f'musculus_{c}_{s}' for c in G for s in('dx','sn')]
for d in R.glob('muscles_*'):
    s=lire(d/'structures.json')
    for x in s:
        for q in x.get('mesures',[]) or []:
            if q['nom'].startswith('Volume de la pièce') and x['id'] in FI:q['valeur']=q['valeur_modele']=FI[x['id']]
        if x['id'] in ids:
            c=x['id'][9:-3];x['justification']=C[c]+' Muscle dessiné sur les os standardisés, sans reprendre le relevé des coupes.';x['statut']='incertain'
            x['sources']=['gray_1918','cours_2017','akgun_2024','curtis_2006']+(['mochizuki_2008'] if 'spinatus' in c else [])
            x['simplifications']=['Forme, épaisseur et étendue du tendon choisies ; aucune surface relevée n’est reprise','Muscle et tendon en une seule pièce, rempli jusqu’à l’os ; tendons intramusculaires non modélisés','Terminaison placée à l’œil sur le tubercule, dimensions publiées pour repère','Côté gauche égal au miroir du droit']
            x['mesures']=[dict(q,sources=['nlm_vhp'],justification='Mesuré sur ce muscle dessiné ; ce n’est pas le volume du muscle du sujet') for q in x['mesures'] if q['nom'].startswith('Volume de la pièce')]
            x['geometrie']=dict(x['geometrie'],source='nlm_vhp',methode='Dessiné par calcul sur les os : nappe de fibres tendue de l’origine à la terminaison, épaissie par un profil régulier')
        if x['id'] in ids2:
            c=x['id'][9:-3];x['justification']=G[c]+' Muscle dessiné sur les os standardisés, sans reprendre le relevé des coupes.';x['statut']='incertain'
            x['sources']=['gray_1918','cours_2017','vidt_2012'];x['simplifications']=['Trajet, forme, épaisseur et étendue du tendon choisis ; aucune surface relevée n’est reprise','Muscle et tendon en une seule pièce ; tendons intramusculaires non modélisés','Attaches placées à l’œil sur les reliefs de l’os','Côté gauche égal au miroir du droit']+(['Aponévrose bicipitale et cloison entre les deux chefs non modélisées'] if c=='biceps_brachii' else [])
            x['mesures']=[dict(q,sources=['nlm_vhp'],justification='Mesuré sur ce muscle dessiné ; ce n’est pas le volume du muscle du sujet') for q in x['mesures'] if q['nom'].startswith('Volume de la pièce')]
            x['geometrie']=dict(x['geometrie'],source='nlm_vhp',methode='Dessiné par calcul sur les os : un fuseau par chef, le long d’une courbe allant de l’origine à la terminaison')
    ecrire(d/'structures.json',s)
d=R/'muscles_membre_superieur'
i=[x for x in lire(d/'incertitudes.json') if x['id'] not in('coiffe_dessinee','coiffe_voisins','limite_petit_rond','groupe2_dessine')]
for x in i:
    if x['id'] in('limites_tracees_a_l_oeil','masse_idealisee','extremites_prolongees'):x['structures']=[y for y in x['structures'] if y not in ids+ids2]
for x in i:
    if x['id']=='muscles_avant_bras_redessines':x['structures']=[y for y in x['structures'] if y not in ids2];x['description']=x['description'].replace(', tendon du chef long et bas du biceps','')
N=lambda **k:dict(k,bloquante=True,etat='ouverte',resolution=None)
v=lambda c:round(FI[f'musculus_{c}_dx'])
i+=[N(id='coiffe_dessinee',structures=ids,description=f'Coiffe des rotateurs dessinée sur les os, sans relevé. Volumes : supra-épineux {v("supraspinatus")} cm³, infra-épineux et petit rond {round(FI["musculus_infraspinatus_dx"]+FI["musculus_teres_minor_dx"])} cm³, subscapulaire {v("subscapularis")} cm³ ; témoins masculins publiés (akgun_2024) : 62, 182 et 194 cm³.',impact='Forme, épaisseur et limite entre infra-épineux et petit rond non mesurées.'),
 N(id='groupe2_dessine',structures=ids2,description='Grand rond, coracobrachial, biceps brachial, brachial et triceps brachial dessinés sur les os, sans relevé. Trajets et épaisseurs choisis. Seul le volume du grand rond a été réglé sur une mesure publiée (vidt_2012, 40,6 cm³ chez l’homme âgé) ; le triceps, 205 cm³, reste sous la moyenne publiée des femmes, 222 cm³.',impact='Forme, volume et limite entre les chefs non mesurés.'),
 N(id='coiffe_voisins',structures=[f'musculus_{c}_{s}' for c in('subscapularis','deltoideus','brachioradialis','anconeus') for s in('dx','sn')],description='Les muscles voisins, pas encore refaits, ont été écartés des nouveaux muscles. Le dentelé antérieur entre encore dans le subscapulaire (4,9 mm au plus).',impact='Forme et rapports de ces voisins provisoires.')]
ecrire(d/'incertitudes.json',i)
S=lambda **k:dict(dict(structures_concernees=ids),**k,fiabilite='moyenne',licence='Droits réservés ; seules des valeurs numériques sont citées',reutilisation='interdite')
o=[x for x in lire(d/'sources.json') if x['id'] not in('vidt_2012','akgun_2024','curtis_2006','mochizuki_2008')]
o+=[S(id='akgun_2024',reference='Akgün D, Gebauer H, Paksoy A, Schafer F, Herbst E, Karczewski D, Pastor MF, Moroder P. Differences in Osseous Shoulder Morphology, Scapulothoracic Orientation, and Muscle Volume in Patients With Constitutional Static Posterior Shoulder Instability (Type C1) Compared With Healthy Controls. Am J Sports Med. 2024;52(5):1299-1307.',acces='https://pmc.ncbi.nlm.nih.gov/articles/PMC10986147/',doi='10.1177/03635465241233706',pmid='38488401',lecture='texte-integral',donnees_exploitables='Volumes par IRM de 34 épaules saines de 20 hommes : supra-épineux 62 ± 8,6 ; subscapulaire 194,3 ± 30,1 ; infra-épineux et petit rond 181,7 ± 28 cm³',limites='Témoins tirés d’examens TEP-IRM ; infra-épineux et petit rond non séparés',cohorte=None),
 S(id='vidt_2012',reference='Vidt ME, Daly M, Miller ME, Davis CC, Marsh AP, Saul KR. Characterizing upper limb muscle volume and strength in older adults: a comparison with young adults. J Biomech. 2012;45(2):334-41.',acces='https://pmc.ncbi.nlm.nih.gov/articles/PMC3246044/',doi='10.1016/j.jbiomech.2011.10.007',pmid='22047782',lecture='texte-integral',donnees_exploitables='Volumes par IRM, hommes puis femmes (cm³) : grand rond 40,6 ± 8,9 et 26,8 ± 7,4 ; petit rond 31,1 et 18,1 ; coracobrachial 14,7 et 11,2 ; biceps 178,7 et 97,9 ; brachial 111,0 et 78,9 ; triceps 369,1 et 222,4',limites='18 adultes de 66 à 83 ans, volumes plus faibles que chez le jeune adulte',cohorte=None,structures_concernees=ids2),
 S(id='curtis_2006',reference='Curtis AS, Burbank KM, Tierney JJ, Scheller AD, Curran AR. The insertional footprint of the rotator cuff: an anatomic study. Arthroscopy. 2006;22(6):609.e1.',acces='https://pubmed.ncbi.nlm.nih.gov/16762697/',doi='10.1016/j.arthro.2006.04.001',pmid='16762697',lecture='resume',donnees_exploitables='20 pièces anatomiques, longueur × largeur : subscapulaire 40 × 20 mm, infra-épineux 29 × 19, supra-épineux 23 × 16, petit rond 29 × 21',limites='Résumé seulement',cohorte=None),
 S(id='mochizuki_2008',reference='Mochizuki T, Sugaya H, Uomizu M, et al. Humeral insertion of the supraspinatus and infraspinatus. New anatomical findings regarding the footprint of the rotator cuff. J Bone Joint Surg Am. 2008;90(5):962-9.',acces='https://pubmed.ncbi.nlm.nih.gov/18451386/',doi='10.2106/JBJS.G.00427',pmid='18451386',lecture='resume',donnees_exploitables='Insertion du supra-épineux 6,9 × 12,6 mm ; de l’infra-épineux 10,2 × 32,7 mm',limites='Résumé seulement',cohorte=None)]
ecrire(d/'sources.json',o)
j=lire(d/'module.json');u=' Coiffe des rotateurs : dessinée sur les os, sans relevé (reconstruction/loges/README.md).';t=' Coiffe des rotateurs, grand rond, coracobrachial, biceps, brachial et triceps : dessinés sur les os, sans relevé (reconstruction/loges/README.md).';w=t.replace('brachial et triceps','brachial et chef long du triceps');j['population_et_methode']=j['population_et_methode'].replace(u,'').replace(w,'')
if t not in j['population_et_methode']:j['population_et_methode']+=t
ecrire(d/'module.json',j)
if len(sys.argv)>3:
    p=lire(d/'parametres-muscles.json');p['muscles']=[x for x in p['muscles'] if x['id'] not in ids+ids2]+[dict(id=n,famille='dessiné sur les os',construction='loges/muscles.py' if n in ids else 'loges/groupe2.py',facteur_de_volume_vise=None,volume_final_cm3=FI[n]) for n in ids+ids2];ecrire(d/'parametres-muscles.json',p)
