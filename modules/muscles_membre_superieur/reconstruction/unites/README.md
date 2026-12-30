# Muscles unis à leurs tendons, et symétrie des deux côtés

Étape commune aux cinq modules de muscles, faite le 30 décembre 2026. Elle remplace les ventres et les tendons séparés de la première version par une seule pièce par muscle, ou par groupe de muscles non séparés.

## Ce qui vient des coupes, ce qui est calculé, ce qui est choisi

| Élément | Origine |
|---|---|
| Forme et place du ventre, côté droit | Relevé sur les coupes anatomiques du sujet |
| Extrémités du ventre jusqu'à l'os | Calculées, vers l'insertion décrite dans les traités et les cours cités par chaque module |
| Trajet et section des tendons | Construits par calcul, comme dans la première version |
| Longueur de la partie tendineuse à la surface du muscle | Choisie d'après les descriptions, sans mesure publiée |
| Direction des fibres | Calculée de l'origine à la terminaison, non observée |
| Écart de 0,5 mm entre muscles voisins | Choisi |
| Côté gauche | Report du côté droit sur les os gauches |
| Hauteur des intersections du droit de l'abdomen | Lue sur les coupes, à droite ; largeur de bande et zigzag dessinés |

## Ordre des scripts

1. `unite.py` : réunit ventre et tendons sur une grille de 0,8 mm, calcule une direction de fibres (champ harmonique entre l'origine et la terminaison), lisse le long des fibres, relie les morceaux de tendon isolés et garde l'axe des tendons fins. Donne, pour chaque point, une teinte (chair ou tendon) et la fibre à laquelle il appartient.
2. `corps.py` : table des muscles, avec leurs insertions et leurs réglages. `corps.py <sortie> <filtre> <dx,sn> <processus>` ; `tout.sh` lance l'ensemble.
3. `sym.py` : report de droite à gauche. Près d'un os (moins de 6 mm), un point suit cet os. Loin de tout os, il suit un déplacement rigide local appuyé sur tous les os voisins à la fois. Un muscle ne suit que les os des régions où il s'attache.
4. `compris.py` : liste des tendons et aponévroses fondus dans chaque muscle. `porter.py` : même report pour les pièces non refaites (fascias, intercostaux, visage).
5. `finir.py` : écarte les muscles voisins, refait les maillages. Dans la paroi du tronc, la lame la plus superficielle garde son épaisseur et la profonde s'écarte.
6. `paquet.py` et `retouches.py` : réunissent les pièces, refont la ligne blanche entre les deux aponévroses et sortent des os les pièces reportées à gauche.
7. `rayons_u.py` : points situés dans un os, arêtes, volumes des deux côtés. `touche.py` : os touchés par chaque muscle, à droite et à gauche. `fidelite.py` : écart entre le relevé de droite et la surface finale.
8. `modules_npz.py` : maillages allégés de chaque module, donnés à `exporter.py`. `fiches_unites.py` : met à jour `structures.json`, `incertitudes.json`, `sources.json` et `variations.json`. `vm.py` : vues.
9. `portions.py` : portions du deltoïde, du trapèze, du grand pectoral et du sterno-cléido-mastoïdien, d'après l'os où s'attache chaque fibre calculée ; stries obliques de la partie acromiale. `fiches_standard.py` : écrit `fiches-muscles.json` dans chaque module.

## Limites

- Quand plusieurs chefs partagent un tendon (quadriceps, biceps fémoral, triceps sural), chacun garde ce tendon jusqu'à l'os. Les volumes de ces pièces ne s'additionnent donc pas.
- L'aponévrose du grand dorsal comprend la lame postérieure du fascia thoracolombaire ; celle de l'oblique externe comprend la lame antérieure de la gaine du droit.
- La membrane montrée par la page web est un effet d'affichage. Aucun épimysium n'est modélisé.
- Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`).
