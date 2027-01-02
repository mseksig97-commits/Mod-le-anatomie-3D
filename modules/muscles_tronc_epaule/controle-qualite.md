# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles du tronc et des membres supérieurs, de face, de dos et de côté](modele/apercu.jpg)

## Dentelé antérieur prolongé (30 décembre 2026, nuit)

- Le dentelé antérieur relevé s’arrêtait vers la 6e côte. Des digitations basses sont ajoutées par calcul, des côtes 5 à 9 vers l’angle inférieur de la scapula, en face de celles de l’oblique externe, puis réunies à la pièce relevée. Place, forme et épaisseur (7 mm, médiane du relevé) non observées.

## Forme idéalisée d’un homme musclé (30 décembre 2026)

16 muscles de ce module ont été lissés le long de leurs fibres et agrandis ou déplacés ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les volumes et écarts donnés dans les sections suivantes sont ceux d’avant cette étape.** Détail par muscle : [grille-controle.json](grille-controle.json) et [parametres-muscles.json](parametres-muscles.json).

- Maillages : aucune arête ouverte, aucune face en double, aucune normale vers l’intérieur. Aucune auto-intersection.
- Os : aucun muscle n’entre de plus de 0,5 mm dans un os.
- Muscles voisins, après écartement : 2 recouvrements de plus de 0,5 mm, dont 0 de plus de 1 mm, 0,8 mm au plus. Les chefs qui partagent un tendon sont exclus et se recouvrent davantage. Une même paire peut compter deux fois.
- Attaches : os touchés par chaque muscle comparés à ceux d’avant l’étape. L’étendue des surfaces d’attache n’est pas validée.
- Non validé : volumes, contours et architecture, faute de comparaison avec un homme musclé réel.

## Muscles unis à leurs tendons (30 décembre 2026)

Les 16 muscles relevés de ce module sont maintenant d'une seule pièce avec leurs tendons ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les sections suivantes décrivent le relevé d'avant cette étape** : leurs volumes sont ceux des ventres seuls.

- Lancer de rayons sur un échantillon de points de chaque pièce et de chaque os : aucune pièce refaite ou reportée n'entre de plus de 1 mm dans un os.
- Os touchés par chaque muscle, à droite et à gauche, comparés à l'insertion attendue : les tendons coupés avant l'os ont été repris.
- Surface finale comparée au relevé de droite, 8 muscles : pour la moitié d'entre eux, 95 % des points du relevé sont à moins de 2,7 mm. Plus grands écarts : muscle grand dorsal (13 mm au plus) et dentelé antérieur (12 mm).
- Volume gauche par rapport au droit : de −12 à 4 %, médiane −1 %. Le plus grand écart concerne : muscle petit pectoral. Il vient du report sur des os un peu différents, pas d'une observation.
- L'écart de 0,5 mm entre voisins n'a pas été mesuré après l'allègement des maillages.
- L'aponévrose du grand dorsal comprend la lame postérieure du fascia thoracolombaire. Elle garde deux petits trous près de la crête iliaque.
- Fiche standard de chaque muscle : [fiches-muscles.json](fiches-muscles.json), 16 fiches, dont 10 avec une architecture publiée. Mesures prises sur le modèle ; rubriques sans donnée à `null`.
- Non contrôlé : superposition directe des nouvelles pièces aux coupes, angles de pennation, longueurs de fibre et de tendon.

## Calage et limites

- Côtes, vertèbres C3 à L5, sternum, sacrum et os coxaux calés un par un sur les coupes : contours superposés aux os visibles, à l'œil. **Erreur corrigée le même jour** : C3 à C7 étaient calées environ 13 à 15 mm trop haut ou trop bas, soit un étage de vertèbre. Elles ont été recalées avec le module `muscles_tete_cou`, et le trapèze, l'élévateur, les rhomboïdes et leurs attaches ont été refaits.
- Contours des muscles regardés sur une trentaine de coupes à droite et une trentaine à gauche. À gauche, les repères reportés en miroir étaient faux pour l'élévateur, les rhomboïdes, une partie du dentelé antérieur et du grand dorsal ; ils ont été relus et repris.
- Le lissage final éloigne la surface de 0,8 mm au plus sur 95 % des points d'un ventre, 4,2 mm au maximum.

## Contacts avec l'os

Lancer de rayons : aucune pièce n'entre de plus de 1 mm dans un os ou un cartilage costal, après un recalage plus précis des côtes et des vertèbres.

## Volumes des ventres, en cm³

| Muscle | Droite | Gauche |
|---|---|---|
| Trapèze | 157,5 | 174,1 |
| Élévateur de la scapula | 32,3 | 32,7 |
| Rhomboïdes, ensemble | 57,7 | 67,7 |
| Dentelé antérieur | 149,4 | 172,7 |
| Grand dorsal | 261,8 | 337,2 |
| Grand pectoral | 245,5 | 243,6 |
| Petit pectoral | 37,4 | 41,0 |
| Subclavier | 1,8 | 4,0 |

**Correction du 30 décembre 2026.** En relevant la paroi du ventre et le dos, deux erreurs ont été trouvées : le grand dorsal englobait un coin de l'iliocostal, et le grand pectoral une partie de l'oblique externe. Les limites et les volumes ci-dessus sont ceux d'après correction. L'écart entre les deux grands dorsaux (29 %) n'est pas expliqué.

Aucune valeur publiée par muscle n'a pu être lue en entier, donc ces volumes ne sont pas contrôlés un à un.

**Part du deltoïde.** Le résumé de `holzbaur_2007` donne 15,2 ± 1 % du volume des 32 muscles du membre supérieur. Ici : 14,0 % à droite et 13,9 % à gauche, en comptant les muscles de l'épaule, du bras et de l'avant-bras avec le grand pectoral et le grand dorsal, sans ceux de la main. La liste exacte des 32 muscles n'a pas été lue, donc la comparaison est indicative.

## Mesures comparées à des études

| Pièce | Modèle, droite et gauche | Étude |
|---|---|---|
| Grand pectoral, hauteur de l'insertion | 74,5 et 74,7 mm | 72,3 ± 12,3 mm (`carey_2010`) ; 73,3 ± 10,0 mm (`dannenbaum_2018`) |
| Grand dorsal, largeur du tendon à l'humérus | 51,8 et 50,0 mm | 48,4 mm (`kwon_2026`) |

Ces valeurs ont servi à construire les pièces. Leur accord ne prouve donc rien. L'épaisseur des tendons est choisie et dépasse par endroits celle des études pour le grand pectoral.

## Non contrôlé

- Trajet des tendons et bords des fascias sur les coupes.
- Recouvrement entre muscles voisins, et entre tendons, ligaments et capsules.
- Reproductibilité du tracé.
- Direction des fibres : celle qu'on voit sur la page web est un dessin.
