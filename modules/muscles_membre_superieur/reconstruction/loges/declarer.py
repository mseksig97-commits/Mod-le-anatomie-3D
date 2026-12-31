"""Déclare la coiffe refaite dans structures, sources, incertitudes et paramètres. declarer.py <dépôt> <finis.json>. Peut être relancé."""
import sys,json
from pathlib import Path
R=Path(sys.argv[1])/'modules';FI=json.load(open(sys.argv[2]));lire=lambda p:json.loads(p.read_text())
def ecrire(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=1)+'\n')
C={'supraspinatus':'De la fosse supra-épineuse à la facette supérieure du tubercule majeur.','infraspinatus':'De la fosse infra-épineuse à la facette moyenne du tubercule majeur.','teres_minor':'Du bord latéral de la scapula, face dorsale, à la facette inférieure du tubercule majeur.','subscapularis':'De la fosse subscapulaire au tubercule mineur.'}
ids=[f'musculus_{c}_{s}' for c in C for s in('dx','sn')]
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
    ecrire(d/'structures.json',s)
d=R/'muscles_membre_superieur'
i=[x for x in lire(d/'incertitudes.json') if x['id'] not in('coiffe_dessinee','coiffe_voisins','limite_petit_rond')]
for x in i:
    if x['id'] in('limites_tracees_a_l_oeil','masse_idealisee','extremites_prolongees'):x['structures']=[y for y in x['structures'] if y not in ids]
N=lambda **k:dict(k,bloquante=True,etat='ouverte',resolution=None)
v=lambda c:round(FI[f'musculus_{c}_dx'])
i+=[N(id='coiffe_dessinee',structures=ids,description=f'Coiffe des rotateurs dessinée sur les os, sans relevé. Volumes : supra-épineux {v("supraspinatus")} cm³, infra-épineux et petit rond {round(FI["musculus_infraspinatus_dx"]+FI["musculus_teres_minor_dx"])} cm³, subscapulaire {v("subscapularis")} cm³ ; témoins masculins publiés (akgun_2024) : 62, 182 et 194 cm³.',impact='Forme, épaisseur et limite entre infra-épineux et petit rond non mesurées.'),
 N(id='coiffe_voisins',structures=[f'musculus_{c}_{s}' for c in('teres_minor','triceps_brachii_caput_longum','subscapularis','supraspinatus','biceps_brachii') for s in('dx','sn')],description='Les muscles voisins, pas encore refaits, ont été écartés de la nouvelle coiffe. Le chef long du triceps entre encore dans le petit rond (8,9 mm au plus) et le dentelé antérieur dans le subscapulaire (5,4 mm au plus).',impact='Rapports de ces muscles provisoires.')]
ecrire(d/'incertitudes.json',i)
S=lambda **k:dict(k,fiabilite='moyenne',structures_concernees=ids,licence='Droits réservés ; seules des valeurs numériques sont citées',reutilisation='interdite')
o=[x for x in lire(d/'sources.json') if x['id'] not in('akgun_2024','curtis_2006','mochizuki_2008')]
o+=[S(id='akgun_2024',reference='Akgün D, Gebauer H, Paksoy A, Schafer F, Herbst E, Karczewski D, Pastor MF, Moroder P. Differences in Osseous Shoulder Morphology, Scapulothoracic Orientation, and Muscle Volume in Patients With Constitutional Static Posterior Shoulder Instability (Type C1) Compared With Healthy Controls. Am J Sports Med. 2024;52(5):1299-1307.',acces='https://pmc.ncbi.nlm.nih.gov/articles/PMC10986147/',doi='10.1177/03635465241233706',pmid='38488401',lecture='texte-integral',donnees_exploitables='Volumes par IRM de 34 épaules saines de 20 hommes : supra-épineux 62 ± 8,6 ; subscapulaire 194,3 ± 30,1 ; infra-épineux et petit rond 181,7 ± 28 cm³',limites='Témoins tirés d’examens TEP-IRM ; infra-épineux et petit rond non séparés',cohorte=None),
 S(id='curtis_2006',reference='Curtis AS, Burbank KM, Tierney JJ, Scheller AD, Curran AR. The insertional footprint of the rotator cuff: an anatomic study. Arthroscopy. 2006;22(6):609.e1.',acces='https://pubmed.ncbi.nlm.nih.gov/16762697/',doi='10.1016/j.arthro.2006.04.001',pmid='16762697',lecture='resume',donnees_exploitables='20 pièces anatomiques, longueur × largeur : subscapulaire 40 × 20 mm, infra-épineux 29 × 19, supra-épineux 23 × 16, petit rond 29 × 21',limites='Résumé seulement',cohorte=None),
 S(id='mochizuki_2008',reference='Mochizuki T, Sugaya H, Uomizu M, et al. Humeral insertion of the supraspinatus and infraspinatus. New anatomical findings regarding the footprint of the rotator cuff. J Bone Joint Surg Am. 2008;90(5):962-9.',acces='https://pubmed.ncbi.nlm.nih.gov/18451386/',doi='10.2106/JBJS.G.00427',pmid='18451386',lecture='resume',donnees_exploitables='Insertion du supra-épineux 6,9 × 12,6 mm ; de l’infra-épineux 10,2 × 32,7 mm',limites='Résumé seulement',cohorte=None)]
ecrire(d/'sources.json',o)
j=lire(d/'module.json');t=' Coiffe des rotateurs : dessinée sur les os, sans relevé (reconstruction/loges/README.md).'
if t not in j['population_et_methode']:j['population_et_methode']+=t
ecrire(d/'module.json',j)
if len(sys.argv)>3:
    p=lire(d/'parametres-muscles.json');p['muscles']=[x for x in p['muscles'] if x['id'] not in ids]+[dict(id=n,famille='dessiné sur les os',construction='loges/muscles.py',facteur_de_volume_vise=None,volume_final_cm3=FI[n]) for n in ids];ecrire(d/'parametres-muscles.json',p)
