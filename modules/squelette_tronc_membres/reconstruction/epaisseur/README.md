# Épaisseur des os

Le seuil de 200 UH place la surface trop en dehors quand la corticale est dense. Cette étape la ramène au bord réel, puis vérifie le résultat sur les coupes anatomiques du même sujet. *Courtesy of the U.S. National Library of Medicine.*

Scripts conservés tels qu'ils ont servi, avec des chemins de travail en `/tmp`.

1. `amincir.py` : le long de chaque normale, bord à mi-hauteur entre la corticale et zéro (seuil borné entre 250 et 700 UH). Le déplacement n'est complet que si la corticale dépasse 700 à 1000 UH. En dessous, il est borné à 0,3 mm pour les os où l'excès est confirmé, et nul pour les autres. Au plus un quart de l'épaisseur locale par face.
2. `c23.py` : sépare l'axis et C3, qui se chevauchaient, à mi-distance. Déplacement local maximal : 1,5 mm.
3. `cont.py` : contacts et chevauchements entre os voisins.
4. `acq*.py`, `crop.py`, `fit*.py` : contrôle sur 142 cryosections. Le contour du modèle est recalé dans le plan de la coupe, avec un décalage normal libre ; ce décalage est l'écart entre le modèle et le bord visible.

## Écart au bord visible sur les coupes

Médiane en mm. Négatif : modèle trop gros.

| Os | Sections | Avant | Après |
|---|---|---|---|
| Clavicule | 6 | −1,06 | −0,12 |
| Fémur | 6 | −0,69 | 0,18 |
| Fibula | 19 | −0,57 | 0,21 |
| Métacarpiens | 31 | −0,60 | 0,06 |
| Scapula | 18 | −0,53 | −0,14 |
| Os coxal | 7 | −0,27 | 0,23 |
| Tibia | 10 | −0,59 | −0,32 |
| Métatarsiens | 13 | −1,27 | −0,35 |
| Côtes | 121 | 0,10 | non modifiées |

Pour les côtes, l'intervalle à 95 % de la médiane va de 0,03 à 0,18 mm (rééchantillonnage) : pas d'excès, donc pas de correction.

## Limites

- Le recalage est fait dans le plan de la coupe : une inclinaison différente entre scanner et coupe n'est pas corrigée.
- Tibia et métatarsiens : la peau et la graisse proches du bord rendent la mesure dispersée.
- Vertèbres, sacrum, patella, carpe, tarse et phalanges : contraste ou nombre de sections insuffisants, contrôle non concluant. Seules leurs zones de corticale dense sont corrigées.
