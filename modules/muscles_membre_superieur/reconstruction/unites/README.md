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

## Forme idéalisée d'un homme musclé

Ajoutée le 30 décembre 2026, à la demande du responsable du projet. Le squelette reste celui de la femme du Visible Human. **La forme et le volume des muscles ne sont plus ceux du sujet.** Les étapes 1 à 4 ci-dessus donnent le point de départ ; la suite remplace les étapes 5 et 6.

| Étape | Script | Ce qu'elle fait |
|---|---|---|
| 1 | `galbe.py` | Lisse la surface de chaque muscle, fort le long des fibres et moins en travers, volume gardé, points proches de l'os retenus |
| 2 | `pans.py` | Comble les trous de l'oblique externe et du grand dorsal, prolonge le droit de l'abdomen et sa gaine jusqu'aux cartilages 5 à 7 |
| 3 | `masse.py` | Calcule un seul champ de déplacement pour tout le corps : chaque muscle grossit en travers de ses fibres, os et ligaments fixes |
| 4 | `galbe.py`, `blanche.py` | Second lissage ; ligne blanche resserrée, ventre moins saillant |
| 5 | `volumiser.py`, `ames.py`, `ponts.py`, `finir.py` | Écarte les voisins de 0,5 mm ; la chair s'écarte autour des tendons, un tendon coupé est relié |
| 6 | `rattacher.py`, `sortir.py` | Remet les attaches au contact de l'os, puis sort des os les points entrés |
| 7 | `suivre_u.py`, `gaines.py`, `assembler.py` | Reposent fascias et intercostaux, refont la ligne blanche, réunissent les pièces |
| 8 | `tendons.py`, `restituer.py` | Cherchent les morceaux de tendon perdus pendant l'agrandissement et les réunissent au muscle par union de solides |
| 9 | `ecarter.py`, `appliquer.py` | Écartent les voisins qui se chevauchent encore, la chair cédant plus que les tendons et les attaches, et réparent les faces qui se recoupent, de 0,8 mm au plus par retouche ; puis `gaines.py` et `assembler.py` à nouveau |
| 9 bis | `larges.py`, `integrer.py` | Refont en nappes continues et superposées l'oblique externe, l'oblique interne et le transverse de l'abdomen ; prolongent le dentelé antérieur, comblent le dentelé postéro-inférieur, reculent le fascia transversalis ; puis `ecarter.py` sur le tronc |
| 9 ter | `larges.py`, `integrer.py`, `assembler.py` | Paroi tendue : la ligne blanche est la droite qui va de la pointe du processus xiphoïde au bord supérieur de la symphyse pubienne ; une nappe moyenne est tendue (équation de Laplace sur les coordonnées, galbe `GONFLE` = 0,25 choisi) entre cette droite, le rebord costal, la crête iliaque et la ligne inguinale ; le muscle droit y est reposé à largeur d'arc égale, les trois muscles larges s'empilent autour d'elle ; la lame postérieure de la gaine et le fascia transversalis suivent |
| 10 | `grille.py`, `grille_modules.py`, `declarer_masse.py` | Contrôlent les maillages sans rendu ; écrivent `grille-controle.json`, `parametres-muscles.json` et les déclarations |

Volumes visés : pour les fessiers, la cuisse et une partie de la jambe, moyennes de 31 sprinteurs (Miller 2024, doi:10.1152/japplphysiol.00009.2023), par groupe, multipliées par (1,70 / 1,78)³. Pour tous les autres muscles, facteurs choisis, de 1,15 à 1,9. Creux aux intersections tendineuses du droit de l'abdomen : profondeur choisie, hauteur lue sur les coupes. Des planches d'atlas ont été regardées pour l'aspect général ; aucune n'a été décalquée ni versée ici.

`raccrocher.py`, qui tirait les points les plus proches vers une attache perdue, a déformé le splénius et le court fléchisseur des orteils : essai gardé pour mémoire, corrections remplacées par `restituer.py`. Les autres muscles qu'il a touchés (oblique externe, court fléchisseur du pouce) gardent sa correction.

Régénération : deux lissages de trois muscles à partir des mêmes données donnent le même maillage. La chaîne entière n'a pas été relancée deux fois. `pages.py` ne change que la couleur sur la page web : la gaine du droit y prend la teinte du muscle qu'elle recouvre.

## Limites

- Quand plusieurs chefs partagent un tendon (quadriceps, biceps fémoral, triceps sural), chacun garde ce tendon jusqu'à l'os. Les volumes de ces pièces ne s'additionnent donc pas.
- L'aponévrose du grand dorsal comprend la lame postérieure du fascia thoracolombaire ; celle de l'oblique externe comprend la lame antérieure de la gaine du droit.
- La membrane montrée par la page web est un effet d'affichage. Aucun épimysium n'est modélisé.
- Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`).
