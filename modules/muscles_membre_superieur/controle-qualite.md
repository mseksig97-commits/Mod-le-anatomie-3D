# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles et tendons de l'avant-bras et de la main](modele/apercu.jpg)

## Forme idéalisée d’un homme musclé (30 décembre 2026)

96 muscles de ce module ont été lissés le long de leurs fibres et agrandis ou déplacés ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les volumes et écarts donnés dans les sections suivantes sont ceux d’avant cette étape.** Détail par muscle : [grille-controle.json](grille-controle.json) et [parametres-muscles.json](parametres-muscles.json).

- Maillages : aucune arête ouverte, aucune face en double, aucune normale vers l’intérieur. Aucune auto-intersection.
- Os : 2 contacts de plus de 0,5 mm, 0,8 mm au plus.
- Muscles voisins, après écartement : 12 recouvrements de plus de 0,5 mm, dont 2 de plus de 1 mm, 1,8 mm au plus. Les chefs qui partagent un tendon sont exclus et se recouvrent davantage. Une même paire peut compter deux fois.
- Attaches : os touchés par chaque muscle comparés à ceux d’avant l’étape. L’étendue des surfaces d’attache n’est pas validée.
- Remis après coupure : tendons du biceps, long abducteur et court extenseur du pouce à gauche. Reste à reprendre : creux à bords nets en haut du ventre du biceps, sous le grand pectoral et le deltoïde.
- Non validé : volumes, contours et architecture, faute de comparaison avec un homme musclé réel.

## Muscles unis à leurs tendons (30 décembre 2026)

Les 96 muscles relevés de ce module sont maintenant d'une seule pièce avec leurs tendons ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les sections suivantes décrivent le relevé d'avant cette étape** : leurs volumes sont ceux des ventres seuls.

- Lancer de rayons sur un échantillon de points de chaque pièce et de chaque os : aucune pièce refaite ou reportée n'entre de plus de 1 mm dans un os.
- Os touchés par chaque muscle, à droite et à gauche, comparés à l'insertion attendue : les tendons coupés avant l'os ont été repris.
- Surface finale comparée au relevé de droite, 48 muscles : pour la moitié d'entre eux, 95 % des points du relevé sont à moins de 2,1 mm. Plus grands écarts : muscle grand rond (10 mm au plus).
- Volume gauche par rapport au droit : de −11 à 9 %, médiane −2 %. Le plus grand écart concerne : muscle extenseur de l’index. Il vient du report sur des os un peu différents, pas d'une observation.
- L'écart de 0,5 mm entre voisins n'a pas été mesuré après l'allègement des maillages.
- Le court abducteur du pouce gauche s'arrête à environ 6 mm de la phalange proximale ; il atteint les sésamoïdes.
- Fiche standard de chaque muscle : [fiches-muscles.json](fiches-muscles.json), 97 fiches, dont 58 avec une architecture publiée. Mesures prises sur le modèle ; rubriques sans donnée à `null`.
- Non contrôlé : superposition directe des nouvelles pièces aux coupes, angles de pennation, longueurs de fibre et de tendon.

## Calage et limites

- Les os du modèle, placés sur les coupes anatomiques par recalage rigide os par os, suivent les os visibles, à l'œil.
- Contours des muscles regardés sur une trentaine de coupes par côté : ils suivent les cloisons visibles, sauf aux endroits déclarés dans `incertitudes.json`.
- Avant-bras et main : contours regardés sur les coupes des deux côtés ; les os du carpe et les métacarpiens suivent les os visibles.
- À l'épaule et au bras, le lissage final éloigne la surface de 0,6 à 0,7 mm au plus sur 95 % des points, 2,4 mm au maximum. À l'avant-bras et à la main, il l'éloigne de 1,5 mm au plus sur 95 % des points et de 4,0 mm au maximum (tendon du long abducteur du pouce droit, repoussé hors du trapèze).

## Contacts avec l'os

Aucun ventre n'entre de plus de 0,9 mm dans un os (subscapulaire droit). Les tendons y entrent de 1 à 3 mm à leur insertion, volontairement. Ailleurs, le tendon du subscapulaire gauche a d'abord traversé la tête de l'humérus ; il a été dévié devant elle. 

À l'avant-bras et à la main, un lancer de rayons sur un point sur trois ne trouve aucune nouvelle pièce à plus de 1 mm dans un os.

Le fascia de l'avant-bras a été écarté pour passer par-dessus les tendons superficiels. Le fascia brachial est percé par les épicondyles sur 3 mm au plus.

## Volumes des ventres, en cm³

| Muscle | Droite | Gauche |
|---|---|---|
| Deltoïde | 305,1 | 305,1 |
| Supra-épineux | 40,5 | 38,9 |
| Infra-épineux | 99,0 | 99,4 |
| Petit rond | 16,0 | 24,6 |
| Grand rond | 83,6 | 89,0 |
| Subscapulaire | 139,9 | 118,0 |
| Coracobrachial | 22,4 | 22,1 |
| Biceps brachial | 121,8 | 102,4 |
| Brachial | 127,9 | 120,9 |
| Triceps, chef long | 118,0 | 134,8 |
| Triceps, chef latéral | 102,1 | 110,1 |
| Triceps, chef médial | 33,5 | 45,0 |
| Anconé | 13,3 | 9,4 |
| Rond pronateur | 27,5 | 24,2 |
| Fléchisseur radial du carpe | 19,6 | 21,1 |
| Fléchisseur ulnaire du carpe | 36,0 | 28,0 |
| Fléchisseur superficiel des doigts | 79,5 | 71,9 |
| Fléchisseur profond des doigts | 62,8 | 64,6 |
| Long fléchisseur du pouce | 16,6 | 17,0 |
| Carré pronateur | 7,6 | 5,4 |
| Brachioradial | 43,9 | 40,9 |
| Long extenseur radial du carpe | 27,5 | 21,1 |
| Court extenseur radial du carpe | 22,4 | 19,0 |
| Extenseur des doigts | 31,1 | 23,6 |
| Extenseur du petit doigt | 8,1 | 8,3 |
| Extenseur ulnaire du carpe | 14,3 | 13,4 |
| Supinateur | 18,7 | 17,7 |
| Long abducteur et court extenseur du pouce | 22,3 | 17,6 |
| Long extenseur du pouce | 6,1 | 5,2 |
| Extenseur de l’index | 2,1 | 1,1 |
| Court abducteur du pouce | 7,1 | 7,6 |
| Court fléchisseur du pouce | 4,3 | 4,0 |
| Opposant du pouce | 2,5 | 2,5 |
| Adducteur du pouce | 13,7 | 13,9 |
| Abducteur du petit doigt | 3,5 | 3,9 |
| Court fléchisseur du petit doigt | 3,6 | 2,7 |
| Opposant du petit doigt | 4,0 | 4,5 |
| Court palmaire | 0,17 | 0,17 |
| Premier muscle lombrical de la main | 1,0 | 0,87 |
| Deuxième muscle lombrical de la main | 0,97 | 0,69 |
| Troisième muscle lombrical de la main | 0,54 | 0,38 |
| Quatrième muscle lombrical de la main | 0,18 | 0,25 |
| Premier muscle interosseux dorsal de la main | 8,6 | 8,4 |
| Deuxième muscle interosseux dorsal de la main | 4,4 | 4,5 |
| Troisième muscle interosseux dorsal de la main | 2,6 | 2,3 |
| Quatrième muscle interosseux dorsal de la main | 1,4 | 1,2 |
| Premier muscle interosseux palmaire | 1,9 | 1,7 |
| Deuxième muscle interosseux palmaire | 2,4 | 2,4 |
| Troisième muscle interosseux palmaire | 3,2 | 3,6 |

Aucune valeur publiée par muscle n'a pu être lue en entier, donc ces volumes ne sont pas contrôlés. Le résumé de `holzbaur_2007` donne la part du deltoïde dans le volume total (15,2 ± 1 %) ; comparaison indicative dans le module `muscles_tronc_epaule`.

Les volumes sous 1 cm³ (lombricaux, court palmaire) approchent la résolution des images et sont peu sûrs.

## Mesures comparées à des études

| Pièce | Modèle, droite et gauche | Étude |
|---|---|---|
| Aponévrose bicipitale, largeur moyenne | 11,5 et 10,9 mm | 11,17 ± 5,84 mm, 50 coudes (`blasi_2019`) |
| Aponévrose bicipitale, épaisseur | 0,85 mm | 0,85 ± 0,28 mm (`blasi_2019`) |
| Rétinaculum des extenseurs, largeur | 14 mm | 13,56 mm, 10 membres (`massaki_2013`) |
| Rétinaculum des extenseurs, épaisseur | 1,7 mm | 1,67 mm (`massaki_2013`) |

Ces valeurs ont servi à construire les pièces. Leur accord ne prouve donc rien.

## Non contrôlé

- Trajet de chaque tendon des doigts sur les coupes.
- Recouvrement entre muscles voisins, et entre tendons, ligaments et capsules.
- Reproductibilité du tracé.
- Direction des fibres : celle qu'on voit sur la page web est un dessin.
