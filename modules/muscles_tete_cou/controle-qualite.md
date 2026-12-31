# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles de la tête et du cou, de face, de côté, de dos et de trois quarts](modele/apercu.jpg)

## Forme idéalisée d’un homme musclé (30 décembre 2026)

46 muscles de ce module ont été lissés le long de leurs fibres et agrandis ou déplacés ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les volumes et écarts donnés dans les sections suivantes sont ceux d’avant cette étape.** Détail par muscle : [grille-controle.json](grille-controle.json) et [parametres-muscles.json](parametres-muscles.json).

- Maillages : aucune arête ouverte, aucune face en double, aucune normale vers l’intérieur. Aucune auto-intersection.
- Os : 6 contacts de plus de 0,5 mm, 0,7 mm au plus. S’y ajoutent des points isolés comptés dans l’os alvéolaire (9,9 mm au plus), déjà signalés et non expliqués.
- Muscles voisins, après écartement : 10 recouvrements de plus de 0,5 mm, dont 2 de plus de 1 mm, 1,4 mm au plus. Les chefs qui partagent un tendon sont exclus et se recouvrent davantage. Une même paire peut compter deux fois.
- Attaches : os touchés par chaque muscle comparés à ceux d’avant l’étape. L’étendue des surfaces d’attache n’est pas validée.
- Attache occipitale du splénius : contact perdu au lissage, non repris. Reste à reprendre : creux en bas du sterno-cléido-mastoïdien gauche, au croisement de l’omohyoïdien.
- Non validé : volumes, contours et architecture, faute de comparaison avec un homme musclé réel.

## Muscles unis à leurs tendons (30 décembre 2026)

Les 46 muscles relevés de ce module sont maintenant d'une seule pièce avec leurs tendons ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les sections suivantes décrivent le relevé d'avant cette étape** : leurs volumes sont ceux des ventres seuls.

- Lancer de rayons sur un échantillon de points de chaque pièce et de chaque os : aucune pièce refaite ou reportée n'entre de plus de 1 mm dans un os, sauf le point signalé plus bas.
- Os touchés par chaque muscle, à droite et à gauche, comparés à l'insertion attendue : les tendons coupés avant l'os ont été repris.
- Surface finale comparée au relevé de droite, 23 muscles : pour la moitié d'entre eux, 95 % des points du relevé sont à moins de 1,8 mm. Plus grands écarts : muscles splénius (16 mm au plus), sur leur bord médial.
- Volume gauche par rapport au droit : de −24 à 5 %, médiane −3 %. Le plus grand écart concerne : ventre inférieur du muscle omo-hyoïdien. Il vient du report sur des os un peu différents, pas d'une observation.
- L'écart de 0,5 mm entre voisins n'a pas été mesuré après l'allègement des maillages.
- Le mylo-hyoïdien droit a un point isolé compté dans l'os alvéolaire (7 mm au plus, un sommet sur mille). Non expliqué.
- Le temporal gauche, incomplet au relevé, est remplacé par le report du droit.
- Fiche standard de chaque muscle : [fiches-muscles.json](fiches-muscles.json), 57 fiches, dont 0 avec une architecture publiée. Mesures prises sur le modèle ; rubriques sans donnée à `null`.
- Non contrôlé : superposition directe des nouvelles pièces aux coupes, angles de pennation, longueurs de fibre et de tendon.

## Calage et limites

- Crâne calé d'un bloc, mandibule, os hyoïde et vertèbres C1 à T2 un par un : contours superposés aux os visibles sur les coupes, à l'œil. L'os hyoïde a été ajusté à la main.
- **Erreur trouvée et corrigée** : un ancien calage plaçait les vertèbres C3 à C7 à 13 à 15 mm de leur place, soit un étage. Le trapèze, l'élévateur de la scapula et les rhomboïdes de `muscles_tronc_epaule` ont été refaits avec le nouveau calage.
- Contours des muscles regardés sur une vingtaine de coupes entre 1092 et 1286.

## Contacts et maillages

- Lancer de rayons : aucune pièce n'entre de plus de 1 mm dans un os ou une dent.
- Larynx : la lame prévertébrale entre de 1,9 mm dans le cartilage cricoïde, les constricteurs de 1,5 mm dans le cartilage thyroïde, un tendon du long de la tête de 1,3 mm dans un cartilage triticé. Non corrigé.
- Aucune arête ouverte ou partagée par plus de deux faces.
- Le lissage et l'allègement éloignent la surface de 1,9 mm au plus sur 95 % des points d'une pièce, 4,1 mm au maximum (langue, écartée des dents).

## Volumes, en cm³

| Muscle | Droite | Gauche |
|---|---|---|
| Sterno-cléido-mastoïdien | 52,8 | 52,4 |
| Semi-épineux de la tête | 46,9 | 46,4 |
| Splénius de la tête et du cou | 38,9 | 40,5 |
| Temporal | 28,5 | 21,9 |
| Masséter | 23,0 | 23,3 |
| Sterno-hyoïdien et sterno-thyroïdien | 11,8 | 12,7 |
| Scalènes moyen et postérieur | 10,8 | 12,5 |
| Scalène antérieur | 10,2 | 8,8 |
| Longissimus de la tête et du cou | 10,2 | 7,6 |
| Ptérygoïdien médial | 8,3 | 8,7 |
| Ptérygoïdien latéral | 7,7 | 6,9 |
| Long de la tête | 6,0 | 6,7 |
| Oblique inférieur de la tête | 6,5 | 6,8 |
| Platysma (épaisseur choisie) | 6,5 | 6,3 |
| Digastrique, ventre postérieur | 4,2 | 4,2 |
| Orbiculaire de l’œil | 4,0 | 4,2 |
| Grand droit postérieur de la tête | 3,7 | 3,9 |
| Buccinateur | 2,7 | 2,1 |
| Mylo-hyoïdien | 1,5 | 3,4 |

Langue et génio-glosse : 79,0 cm³. Constricteurs du pharynx, muqueuse comprise en partie : 26,3 cm³. Aucune valeur publiée n'a été lue pour contrôler ces volumes.

## Défauts visibles

- Muscles du visage en bandes séparées : les raccords avec la peau et entre eux manquent.
- Ventre frontal étroit, et ventre occipital absent.
- Muscles de l'œil réduits à un court segment.
- Muscle temporal plus petit à gauche, bord arrière sans doute incomplet des deux côtés.
- Attaches du masséter et des muscles de la nuque en blocs courts, d'aspect artificiel de près.
- Splénius et semi-épineux de la tête coupés à plat en haut, sous la ligne nuchale, puis prolongés par une attache construite.

## Non contrôlé

- Recouvrement entre muscles voisins, et entre muscles, ligaments et fascias.
- Bords des fascias sur les coupes.
- Reproductibilité du tracé.
- Direction des fibres : celle qu'on voit sur la page web est un dessin.
