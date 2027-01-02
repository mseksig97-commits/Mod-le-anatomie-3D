# Cahier des charges : crâne

## Objet

Os du crâne, mandibule, os hyoïde et sept dents présentes, chez le même sujet que les deux autres modules : femme du Visible Human. S'y ajoutent 21 dents d'un autre individu, à la demande du responsable du projet. L'os alvéolaire disparu est reconstitué autour des racines, en pièces séparées. Modèle **composite**. La bouche est ouverte, comme sur le scanner.

## Structures attendues

52 pièces : 6 os du neurocrâne en 8 pièces, les os de la face, la mandibule, l'os hyoïde, 7 dents du sujet, 21 dents ajoutées et 3 pièces d'os alvéolaire reconstitué. Les noms et identifiants sont dans `structures.json`.

Non modélisés, et déclarés : cornets nasaux inférieurs, osselets de l'ouïe, canaux nerveux de moins de 1 mm.

## Limites entre les os

Chez l'adulte, beaucoup de sutures sont trop serrées pour un scanner de 1 mm. Chaque limite tracée porte donc un statut. Seules les limites « visibles » suivent un trait reconnaissable sur l'image.

| Limite | Statut |
|---|---|
| `coronale_dx` | Visible |
| `coronale_sn` | En partie visible |
| `sagittale` | En partie visible |
| `lambdoide_dx` | En partie visible |
| `lambdoide_sn` | En partie visible |
| `squameuse_dx` | En partie visible |
| `squameuse_sn` | En partie visible |
| `sphenosquameuse_dx` | Extrapolée |
| `sphenosquameuse_sn` | Extrapolée |
| `sphenosquameuse_base_dx` | Extrapolée |
| `sphenosquameuse_base_sn` | Extrapolée |
| `sphenopetreuse_dx` | Visible |
| `sphenopetreuse_sn` | Visible |
| `petrooccipitale_dx` | Visible |
| `petrooccipitale_bas_dx` | Visible |
| `petrooccipitale_sn` | Visible |
| `petrooccipitale_bas_sn` | Visible |
| `apex_dx` | Extrapolée |
| `apex_sn` | Extrapolée |
| `occipitomastoidienne_dx` | En partie visible |
| `occipitomastoidienne_sn` | En partie visible |
| `spheno_occipitale` | Convention |
| `sphenofrontale_dx` | En partie visible |
| `sphenofrontale_sn` | En partie visible |
| `spheno_front_orbite_dx` | Extrapolée |
| `spheno_front_orbite_sn` | Extrapolée |
| `sphenoethmoidale` | Visible |
| `frontoethmoidale` | Extrapolée |
| `frontozygomatique_dx` | Extrapolée |
| `frontozygomatique_sn` | Visible |
| `sphenozygomatique_dx` | En partie visible |
| `sphenozygomatique_dx2` | En partie visible |
| `sphenozygomatique_sn` | En partie visible |
| `sphenozygomatique_sn2` | En partie visible |
| `zygomaticomaxillaire_dx` | Extrapolée |
| `zygomaticomaxillaire_sn` | Extrapolée |
| `zygomaticotemporale_dx` | Extrapolée |
| `zygomaticotemporale_sn` | Extrapolée |
| `frontonasale` | Extrapolée |
| `nasomaxillaire_dx` | Extrapolée |
| `nasomaxillaire_sn` | Extrapolée |
| `internasale` | Extrapolée |
| `lacrymomaxillaire_dx` | Extrapolée |
| `lacrymoethmoidale_dx` | Extrapolée |
| `lacrymo_bas_dx` | Extrapolée |
| `lacrymomaxillaire_sn` | Extrapolée |
| `lacrymoethmoidale_sn` | Extrapolée |
| `lacrymo_bas_sn` | Extrapolée |
| `ethmoidomaxillaire_dx` | Extrapolée |
| `ethmoidomaxillaire_sn` | Extrapolée |
| `intermaxillaire` | En partie visible |
| `palatomaxillaire` | Extrapolée |
| `palatomaxillaire_dx` | Extrapolée |
| `palatomaxillaire_sn` | Extrapolée |
| `pterygopalatine_dx` | Extrapolée |
| `pterygopalatine_sn` | Extrapolée |
| `vomer_palais` | Extrapolée |
| `vomer_ethmoide` | Extrapolée |
| `vomer_sphenoide` | Extrapolée |

## Tolérances

- Surface externe : écart au scanner inférieur à un pixel (0,49 mm).
- Aucune interpénétration entre pièces voisines au-delà de 0,5 mm.
- Sinus, foramen magnum et grands foramens de la base ouverts.
