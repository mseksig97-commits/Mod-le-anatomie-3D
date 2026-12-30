# Rapport de contrôle qualité

Contrôles du 30 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Muscles de l'épaule et du bras](modele/apercu.jpg)

## Calage et limites

- Les os du modèle, placés sur les coupes anatomiques par recalage rigide os par os, suivent les os visibles, à l'œil.
- Contours des muscles regardés sur une trentaine de coupes par côté : ils suivent les cloisons visibles, sauf aux endroits déclarés dans `incertitudes.json`.
- Le lissage final éloigne la surface de 0,6 à 0,7 mm au plus sur 95 % des points, 2,4 mm au maximum (grand rond droit).

## Contacts avec l'os

Aucun ventre n'entre de plus de 0,9 mm dans un os (subscapulaire droit). Les tendons y entrent de 1 à 3 mm à leur insertion, volontairement. Ailleurs, le tendon du subscapulaire gauche a d'abord traversé la tête de l'humérus ; il a été dévié devant elle. Le fascia brachial est percé par les épicondyles sur 3 mm au plus.

## Volumes des ventres, en cm³

| Muscle | Droite | Gauche |
|---|---|---|
| Deltoïde | 305,1 | 305,1 |
| Supra-épineux | 40,5 | 38,9 |
| Infra-épineux | 99,0 | 99,4 |
| Petit rond | 16,0 | 24,6 |
| Grand rond | 82,4 | 94,2 |
| Subscapulaire | 139,9 | 118,0 |
| Coracobrachial | 22,4 | 22,1 |
| Biceps brachial | 121,8 | 102,4 |
| Brachial | 127,9 | 120,9 |
| Triceps, chef long | 118,0 | 134,8 |
| Triceps, chef latéral | 102,1 | 110,1 |
| Triceps, chef médial | 33,5 | 45,0 |
| Anconé | 13,3 | 9,4 |

Aucune valeur publiée par muscle n'a pu être lue en entier, donc ces volumes ne sont pas contrôlés. Le résumé de `holzbaur_2007` donne la part du deltoïde dans le volume total (15,2 ± 1 %) ; la comparaison attend les muscles de l'avant-bras et ceux du tronc.

## Non contrôlé

- Recouvrement entre muscles voisins, et entre tendons, ligaments et capsules.
- Reproductibilité du tracé.
- Direction des fibres : celle qu'on voit sur la page web est un dessin.
