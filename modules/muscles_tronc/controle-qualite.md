# Rapport de contrôle qualité

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles du tronc, de face, de dos et de côté](modele/apercu.jpg)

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

La ligne blanche est nettement plus large que dans l'étude. L'écart est lu sur les coupes, mais sa cause n'est pas établie. La hauteur de la ligne arquée a été réglée sur l'étude : son accord ne prouve rien.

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
