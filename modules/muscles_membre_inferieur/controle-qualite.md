# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles et tendons des membres inférieurs, de face, de dos et de côté](modele/apercu.jpg)

## Forme idéalisée d’un homme musclé (30 décembre 2026)

96 muscles de ce module ont été lissés le long de leurs fibres et agrandis ou déplacés ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les volumes et écarts donnés dans les sections suivantes sont ceux d’avant cette étape.** Détail par muscle : [grille-controle.json](grille-controle.json) et [parametres-muscles.json](parametres-muscles.json).

- Maillages : aucune arête ouverte, aucune face en double, aucune normale vers l’intérieur. Aucune auto-intersection.
- Os : aucun muscle n’entre de plus de 0,5 mm dans un os.
- Muscles voisins, après écartement : 19 recouvrements de plus de 0,5 mm, dont 0 de plus de 1 mm, 0,8 mm au plus. Les chefs qui partagent un tendon sont exclus et se recouvrent davantage. Une même paire peut compter deux fois.
- Attaches : os touchés par chaque muscle comparés à ceux d’avant l’étape. L’étendue des surfaces d’attache n’est pas validée.
- Tendons du court fléchisseur des orteils et haut du long extenseur de l’hallux droit, coupés pendant l’agrandissement : remis.
- Non validé : volumes, contours et architecture, faute de comparaison avec un homme musclé réel.

## Muscles unis à leurs tendons (30 décembre 2026)

Les 96 muscles relevés de ce module sont maintenant d'une seule pièce avec leurs tendons ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les sections suivantes décrivent le relevé d'avant cette étape** : leurs volumes sont ceux des ventres seuls.

- Lancer de rayons sur un échantillon de points de chaque pièce et de chaque os : aucune pièce refaite ou reportée n'entre de plus de 1 mm dans un os.
- Os touchés par chaque muscle, à droite et à gauche, comparés à l'insertion attendue : les tendons coupés avant l'os ont été repris.
- Surface finale comparée au relevé de droite, 48 muscles : pour la moitié d'entre eux, 95 % des points du relevé sont à moins de 2,2 mm. Plus grands écarts : muscle grand adducteur (12 mm au plus).
- Volume gauche par rapport au droit : de −8 à 17 %, médiane 0 %. Le plus grand écart concerne : muscle tenseur du fascia lata. Il vient du report sur des os un peu différents, pas d'une observation.
- L'écart de 0,5 mm entre voisins n'a pas été mesuré après l'allègement des maillages.
- Quadriceps, biceps fémoral et triceps sural : chaque chef garde le tendon commun jusqu'à l'os, donc leurs volumes ne s'additionnent pas.
- Fiche standard de chaque muscle : [fiches-muscles.json](fiches-muscles.json), 96 fiches, dont 70 avec une architecture publiée. Mesures prises sur le modèle ; rubriques sans donnée à `null`.
- Non contrôlé : superposition directe des nouvelles pièces aux coupes, angles de pennation, longueurs de fibre et de tendon.

## Calage et limites

- Vertèbres, sacrum, os coxaux, fémurs, tibias, fibulas, talus, calcanéus, os du tarse et métatarsiens calés un par un sur les coupes : contours superposés aux os visibles, à l'œil. La patella et les phalanges des orteils n'ont pas été calées.
- Contours des muscles regardés à droite et à gauche, de la hanche au pied. À gauche, le grand psoas, les ischio-jambiers et le pied ont été repris, car le report en miroir y était faux.
- Coupes 1970 à 1988 et 2320 à 2342 : limites interpolées, à cause de coupes abîmées ou absentes à la source.
- Le lissage final et le retrait hors des os éloignent la surface de 2,5 mm au plus sur 95 % des points d'un ventre, sauf pour le vaste intermédiaire droit (3,3 mm). Maximum : 5,8 mm, vaste latéral droit.

## Contacts avec l'os

Lancer de rayons : aucun ventre et aucun tendon n'entre de plus de 1 mm dans un os. L'aponévrose plantaire entre de 1,4 mm au plus dans le premier métatarsien et un os sésamoïde. Aucune arête non raccordée.

## Volumes des ventres, en cm³

| Muscle | Droite | Gauche |
|---|---|---|
| Grand fessier | 733,8 | 724,8 |
| Vaste latéral | 477,2 | 490,1 |
| Grand adducteur | 399,0 | 395,9 |
| Moyen fessier | 323,7 | 361,1 |
| Soléaire | 311,4 | 305,0 |
| Vaste médial | 239,9 | 241,2 |
| Semi-membraneux | 204,6 | 229,8 |
| Gastrocnémien, chef médial | 177,7 | 207,9 |
| Biceps fémoral, chef long | 177,0 | 188,9 |
| Vaste intermédiaire | 146,6 | 174,2 |
| Grand psoas | 139,6 | 134,2 |
| Iliaque | 123,4 | 131,6 |
| Droit fémoral | 123,3 | 126,1 |
| Long adducteur | 109,0 | 94,1 |
| Court adducteur | 90,1 | 96,3 |
| Sartorius | 101,9 | 83,0 |
| Tibial antérieur | 91,8 | 80,1 |
| Semi-tendineux | 89,7 | 81,3 |
| Gastrocnémien, chef latéral | 75,5 | 81,0 |
| Petit fessier | 78,1 | 75,4 |
| Long fléchisseur de l’hallux | 75,2 | 69,7 |
| Gracile | 67,0 | 65,5 |
| Tenseur du fascia lata | 60,0 | 56,9 |
| Biceps fémoral, chef court | 62,5 | 52,5 |
| Tibial postérieur | 59,5 | 50,7 |
| Court fibulaire | 52,9 | 54,8 |
| Long extenseur des orteils et troisième fibulaire | 44,6 | 41,8 |
| Pectiné | 39,0 | 47,3 |
| Obturateur interne | 43,6 | 37,3 |
| Piriforme | 38,5 | 35,1 |
| Carré fémoral | 34,0 | 36,3 |
| Obturateur externe | 33,9 | 33,7 |
| Long fléchisseur des orteils | 21,0 | 23,0 |
| Long fibulaire | 19,8 | 20,1 |
| Poplité | 15,3 | 13,3 |
| Abducteur de l’hallux | 15,0 | 11,9 |
| Court fléchisseur des orteils | 9,4 | 13,4 |
| Abducteur du petit orteil | 10,4 | 7,9 |
| Interosseux du pied | 9,7 | 8,0 |
| Carré plantaire | 10,1 | 7,2 |
| Plantaire | 8,6 | 7,5 |
| Long extenseur de l’hallux | 8,3 | 7,2 |
| Adducteur de l’hallux | 7,1 | 8,1 |
| Jumeaux supérieur et inférieur | 6,4 | 6,1 |
| Court fléchisseur de l’hallux | 6,1 | 6,0 |
| Court extenseur des orteils et court extenseur de l’hallux | 3,2 | 3,6 |
| Court fléchisseur du petit orteil | 1,8 | 2,3 |
| Lombricaux du pied | 1,1 | 0,5 |

Aucune valeur publiée par muscle n'a pu être lue : le résumé de Handsfield et al. (2014, PMID 24368144), sur 35 muscles du membre inférieur, ne les donne pas. Ces volumes ne sont donc pas contrôlés un à un. Les écarts entre côtés dépassent 20 % pour plusieurs petits muscles du pied, ce qui montre l'imprécision du tracé à cet endroit.

## Mesures comparées à des études

| Pièce | Modèle, droite et gauche | Étude |
|---|---|---|
| Tendon calcanéen, hauteur du point le plus étroit au-dessus du bas de l'insertion | environ 40 mm des deux côtés | environ 4 cm au-dessus de l'insertion (`gray_1918_jambe`) |
| Tendon calcanéen, largeur la plus faible | 14 et 14 mm | non donnée par le traité |
| Tendon du plantaire, largeur | 2,6 mm, choisie | 3,68 ± 1,37 mm (`yammine_2019`) |
| Tractus iliotibial au genou, épaisseur | 1,9 mm, choisie | 2,61 ± 0,36 mm (`zhu_2017`) |

La forme du tendon calcanéen a été réglée en connaissant la description de Gray. Son accord ne prouve donc rien.

Maria Francis et al. (2022, PMID 36605058) ont été lus en entier, puis écartés : les largeurs du tendon calcanéen y sont données en millimètres (3 à 4 mm), ce qui ne s'accorde ni avec leur tableau de comparaison, en centimètres, ni avec les coupes.

## Défauts connus

- Bord médial du grand fessier irrégulier, surtout à gauche près du sacrum.
- Fascia lata coupé net sous la hanche et au-dessus du genou ; fascia crural coupé sous le genou.
- Limite irrégulière entre long extenseur des orteils et long fibulaire à gauche.
- Face latérale du grand trochanter nue : l'attache du grand fessier au tractus iliotibial n'est pas construite.

## Non contrôlé

- Trajet des tendons construits et bords des fascias sur les coupes.
- Trajets des longs tendons du côté gauche.
- Recouvrement entre muscles voisins, et entre tendons, ligaments et capsules.
- Reproductibilité du tracé.
- Direction des fibres : celle qu'on voit sur la page web est un dessin.
