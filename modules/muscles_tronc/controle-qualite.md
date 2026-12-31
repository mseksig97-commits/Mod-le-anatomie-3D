# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles du tronc, de face, de dos et de côté](modele/apercu.jpg)

## Paroi de l’abdomen refaite (30 décembre 2026, nuit)

À la demande du responsable du projet, qui jugeait la paroi mal faite (muscles discontinus, mal superposés). Constat : l’oblique interne et le transverse relevés ne couvraient qu’un lambeau du flanc, l’oblique externe était troué vers les côtes.

- Oblique externe, oblique interne et transverse sont refaits en trois nappes continues, superposées dans cet ordre, à 0,5 mm l’une de l’autre ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md), `larges.py`). **Leurs limites sont calculées sur les os du modèle et d’après des descriptions, elles ne sont plus relevées sur les coupes.** Des planches d’atlas ont été regardées, aucune n’a été décalquée.
- Oblique externe : digitations schématiques sur les côtes 5 à 12. Contact vérifié avec les côtes 5 à 10, la crête iliaque ; non établi avec les côtes 11 et 12.
- Oblique interne et transverse : s’arrêtent à la ligne semi-lunaire. La partie charnue du transverse derrière le muscle droit et le dédoublement de l’aponévrose de l’oblique interne ne sont pas modélisés.
- Épaisseurs : médiane de chaque pièce relevée (oblique externe 4,9 mm sur le flanc, oblique interne 8,7 mm, transverse 5,4 mm à droite). Les volumes de ces muscles changent donc fortement ; ceux des sections suivantes ne valent plus.
- Dentelé postéro-inférieur : trous comblés dans son contour ; son contact avec la 12e côte est perdu.
- Fascia transversalis reculé derrière le transverse, de 31 mm au plus.
- Non validé : limite entre chair et aponévrose, direction des fibres, étendue en arrière.

## Forme idéalisée d’un homme musclé (30 décembre 2026)

24 muscles de ce module ont été lissés le long de leurs fibres et agrandis ou déplacés ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les volumes et écarts donnés dans les sections suivantes sont ceux d’avant cette étape.** Détail par muscle : [grille-controle.json](grille-controle.json) et [parametres-muscles.json](parametres-muscles.json).

- Maillages : aucune arête ouverte, aucune face en double, aucune normale vers l’intérieur. Auto-intersections dans 8 muscles sur 68.
- Os : 5 contacts de plus de 0,5 mm, 1,0 mm au plus.
- Muscles voisins, après écartement : 76 recouvrements de plus de 0,5 mm, dont 8 de plus de 1 mm, 1,7 mm au plus. Les chefs qui partagent un tendon sont exclus et se recouvrent davantage. Une même paire peut compter deux fois.
- Attaches : os touchés par chaque muscle comparés à ceux d’avant l’étape. L’étendue des surfaces d’attache n’est pas validée.
- Ligne blanche de 4 à 9 mm de large selon la hauteur, choisie. Le relevé du sujet donnait 9 à 48 mm.
- Non validé : volumes, contours et architecture, faute de comparaison avec un homme musclé réel.

## Muscles unis à leurs tendons (30 décembre 2026)

Les 24 muscles relevés de ce module sont maintenant d'une seule pièce avec leurs tendons ([méthode](../muscles_membre_superieur/reconstruction/unites/README.md)). **Les sections suivantes décrivent le relevé d'avant cette étape** : leurs volumes sont ceux des ventres seuls.

- Lancer de rayons sur un échantillon de points de chaque pièce et de chaque os : aucune pièce refaite ou reportée n'entre de plus de 1 mm dans un os.
- Os touchés par chaque muscle, à droite et à gauche, comparés à l'insertion attendue : les tendons coupés avant l'os ont été repris.
- Surface finale comparée au relevé de droite, 12 muscles : pour la moitié d'entre eux, 95 % des points du relevé sont à moins de 3,0 mm. Plus grands écarts : transverse de l'abdomen (18 mm au plus), dentelé postéro-inférieur (16 mm) et oblique interne (25 mm), sur leurs bords libres.
- Volume gauche par rapport au droit : de −6 à 10 %, médiane 0 %. Le plus grand écart concerne : muscle carré des lombes. Il vient du report sur des os un peu différents, pas d'une observation.
- L'écart de 0,5 mm entre voisins n'a pas été mesuré après l'allègement des maillages.
- Avant la forme idéalisée : ligne blanche refaite entre les deux aponévroses, de 9 à 48 mm de large selon la hauteur. Cette largeur vient du relevé des droits, elle reste bien plus grande que dans l'étude citée plus bas.
- L'aponévrose de l'oblique externe comprend la lame antérieure de la gaine du droit.
- Droit de l'abdomen : quatre intersections, à la hauteur lue sur les coupes à droite. Bandes et zigzag dessinés.
- Intercostaux et nappes de gauche : portés du côté droit, puis sortis des côtes par un déplacement de 2,8 mm au plus.
- Fiche standard de chaque muscle : [fiches-muscles.json](fiches-muscles.json), 46 fiches, dont 0 avec une architecture publiée. Mesures prises sur le modèle ; rubriques sans donnée à `null`.
- Non contrôlé : superposition directe des nouvelles pièces aux coupes, angles de pennation, longueurs de fibre et de tendon.

## Calage et limites

- Côtes et vertèbres recalées une par une sur les coupes, avec un calage revu pour ce module.
- Contours regardés sur les coupes, à droite et à gauche. Les repères de gauche ont été lus pour eux-mêmes.
- **Intercostaux** : 70 à 96 % de la surface moyenne des lames tombe sur une couleur de muscle, selon l'espace. Le onzième espace n'a pas été comparé, le dixième en partie seulement.
- **Erreur corrigée dans `muscles_tronc_epaule`** : le grand dorsal englobait un coin de l'iliocostal, et le grand pectoral une partie de l'oblique externe.

## Contacts et maillages

- Lancer de rayons : aucune pièce n'entre de plus de 1 mm dans un os ou un cartilage costal.
- Aucune arête ouverte ou partagée par plus de deux faces.
- Le lissage et l'allègement éloignent la surface de 1,8 mm au plus sur 95 % des points d'une pièce, 4,3 mm au maximum (diaphragme).
- Le diaphragme, ramené sur les os, touchait les côtes. Il a été glissé en dedans de 3 mm en moyenne, 7 mm au plus.

## Volumes, en cm³

| Muscle | Droite | Gauche |
|---|---|---|
| Longissimus du thorax | 277,7 | 272,9 |
| Oblique externe | 189,7 | 178,5 |
| Transversaires épineux, de C2 au sacrum | 195,5 | 185,6 |
| Iliocostal | 124,6 | 117,3 |
| Droit de l'abdomen, parties charnues | 121,4 | 115,2 |
| Oblique interne | 94,9 | 107,2 |
| Transverse de l'abdomen | 58,8 | 48,6 |
| Carré des lombes | 43,8 | 41,3 |
| Dentelé postéro-inférieur | 21,2 | 18,8 |
| Élévateur de l'anus | 11,8 | 11,0 |
| Épineux du thorax | 7,5 | 8,6 |
| Coccygien | 4,5 | 4,9 |

Diaphragme : 283,6 cm³, valeur qui dépend de l'épaisseur choisie. Aucune valeur publiée n'a été lue pour contrôler ces volumes.

## Mesures comparées à des études

| Mesure | Modèle | Étude |
|---|---|---|
| Ligne blanche, 3 cm au-dessus de l'ombilic | 38,4 mm | 13 ± 7 mm, femmes nullipares de 20 à 45 ans (`beer_2009`) |
| Ligne arquée, part de la distance de la symphyse à l'ombilic | 70 % | 70,2 % (`loukas_2008`) |

Avant la forme idéalisée, la ligne blanche était nettement plus large que dans l'étude. L'écart est lu sur les coupes, mais sa cause n'est pas établie. La hauteur de la ligne arquée a été réglée sur l'étude : son accord ne prouve rien.

## Défauts visibles

- Petits trous dans l'oblique externe gauche.
- Extrémités hautes de l'iliocostal et du longissimus coupées à plat vers T2.
- Dentelé postéro-inférieur droit commençant environ 5 cm plus haut que le gauche.
- Élévateur de l'anus : forme simplifiée, bords nets, muscle qui ne rejoint pas partout la paroi du bassin.
- Intervalle entre la crête iliaque et le bas du carré des lombes et de l'oblique interne.

## Non contrôlé

- Recouvrement entre muscles voisins, et entre muscles, ligaments et nappes.
- Bords des aponévroses et des fascias sur les coupes.
- Reproductibilité du tracé.
- Direction des fibres : celle qu'on voit sur la page web est un dessin.

## Paroi tendue de l'abdomen (31 décembre 2026)

Demande : ventre trop bombé, ligne blanche posée à la surface des couches. Mesure avant correction : sur la ligne médiane, la paroi passait de 36 à 73 mm en avant de la droite qui joint la pointe du processus xiphoïde au bord supérieur de la symphyse pubienne.

Correction : la ligne blanche est cette droite. Les muscles droits (déplacés de 41 mm au plus, largeur et épaisseur gardées) et les trois muscles larges sont posés sur une nappe tendue entre cette droite, le rebord costal, la crête iliaque et la ligne inguinale.

Contrôles faits sur le modèle :

- coupes sagittales et horizontales regardées : ligne blanche rectiligne, dans le plan moyen des deux muscles droits ; profil plat ;
- largeur de la ligne blanche : 4 à 9 mm ; épaisseur 2,5 mm, choisie ;
- contacts osseux : muscle droit sur les cartilages 5 à 8, le processus xiphoïde et le pubis ; oblique externe sur les côtes 5 à 11 et l'os coxal ;
- voisins : après écartement, 10 recouvrements de plus de 1 mm dans le module, 1,6 mm au plus ; 8 muscles (intercostaux) se recoupent encore eux-mêmes ;
- volumes des pièces : oblique externe 168 et 178 cm³, oblique interne 132 et 144 cm³, transverse 85 et 96 cm³.

Limites : profil choisi, non mesuré ; plis de l'aponévrose de l'oblique externe sous le rebord costal et au-dessus du pli de l'aine ; pas de relecture par un anatomiste.
