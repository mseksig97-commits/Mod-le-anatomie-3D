# Reliefs des os

Zones nommées (tubercules, crêtes, fosses, foramens, surfaces articulaires) que la visionneuse montre quand un os est isolé : 1318 reliefs sur 200 os.

**Niveau V2, non relus par un anatomiste.** Ce sont des repères de lecture, pas des mesures : ne pas y prendre une aire, une distance ou une limite d'insertion.

## Méthode

1. `vues.py` rend chaque os sous six angles, avec des axes gradués de 0 à 100.
2. `d/*.txt` place chaque relief à l'œil sur ces vues, sur l'os droit ou sur un os type : numéro TA2, nom français, position, rayon en millimètres. Les surfaces articulaires et les sutures (`J`) sont calculées : points de l'os les plus proches de l'os voisin.
3. `reliefs.py` lit le nom latin dans la Terminologia Anatomica 2 (partie 2, FIPAT) à partir du numéro, et rend des planches de contrôle.
4. `transfert.py` reporte les reliefs sur l'os gauche par recalage en miroir, et de C5, T6, L3 et la sixième côte vers les autres vertèbres et côtes.
5. `donnees.py` écrit `reliefs.json`, à servir à côté de `index.html`.

    MAILLAGES=maillages-260.npz TA2=ta2-partie-2.txt python transfert.py r.pkl
    MAILLAGES=maillages-260.npz TA2=ta2-partie-2.txt python donnees.py r.pkl reliefs.json

`ta2-partie-2.txt` est le texte du PDF officiel extrait par `pdftotext -layout` ; il n'est pas versé ici.

## Limites

- Les étendues sont approximatives, faites de cercles et de tranches. Deux reliefs voisins peuvent se recouvrir.
- Les os types ont été regardés un par un. Les os gauches et en série ont été contrôlés à l'image sur un échantillon seulement.
- Les surfaces entre petits os du carpe et du tarse n'ont pas de terme TA2 propre : le nom latin est `null`.
- Sur l'os compact, la limite entre corps, base et tête (métacarpiens, métatarsiens, phalanges) est une hauteur choisie, pas une mesure.
- Absents parce que non distingués sur ce modèle : sillon du nerf radial de l'humérus, tubercule du trapèze, processus styloïde du troisième métacarpien, foramens ovale, rond et épineux du sphénoïde, canal carotidien, canal de l'hypoglosse, sillon du tendon du long fibulaire sur le cuboïde, entre autres.
- Aucun relief sur les os sésamoïdes. Ethmoïde, vomer, os lacrymal et os nasal sont incomplets sur ce modèle : leurs repères sont grossiers.
- Le crâne de ce modèle a des sutures en partie placées d'après l'anatomie usuelle : les bords qui en dépendent le sont aussi.

## Comparaison

Les reliefs des os du membre supérieur ont été comparés au texte d'un cours universitaire d'anatomie (2017), fourni pour le projet et non redistribué ici. Aucune contradiction relevée. Il cite deux reliefs absents de ce modèle : le sillon du nerf radial et le tubercule du trapèze.
