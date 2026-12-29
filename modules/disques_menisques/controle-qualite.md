# Rapport de contrôle qualité

Contrôles du 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

## Vérification multidirectionnelle

- Disques : chacun superposé au scanner dans son plan et sur la ligne médiane.
- Ménisques : contours superposés aux cryosections, vues de dessus et de face.

## Hauteur des disques

Moyenne des bords antérieur et postérieur et du centre, comparée à 131 femmes (`bach_2019`, lu en résumé).

| Disque | Modèle | Référence |
|---|---|---|
| T12-L1 | 4,8 mm | 4,8 ± 0,8 |
| L1-L2 | 6,7 mm | 5,8 ± 0,9 |
| L2-L3 | 7,3 mm | 6,9 ± 1,1 |
| L3-L4 | 8,2 mm | 7,6 ± 1,2 |
| L4-L5 | 7,9 mm | 8,5 ± 1,6 |
| L5-L6 | 8,6 mm | pas d'équivalent |
| L6-S1 | 7,9 mm | 8,6 ± 1,8 (L5-S1) |

Tous à un écart type ou moins. Le modèle prend la médiane d'une zone, l'étude des points du plan médian. **Les disques cervicaux et thoraciques n'ont pas été comparés.** Entre T2 et T7, l'interligne est presque fermé en avant par des ponts osseux : le disque y est très mince.

## Ménisques

| | Médial droit / gauche | Latéral droit / gauche |
|---|---|---|
| Volume | 1,73 / 2,29 cm³ | 1,07 / 1,32 cm³ |
| Hauteur au bord externe, médiane | 6,4 / 6,9 mm | 4,0 / 4,1 mm |
| Largeur, médiane | 8,8 / 7,1 mm | 8,5 / 9,1 mm |

Hauteurs et largeurs relevées avant l'écartement des os. **Longueur du bord externe : 79 et 81 mm au ménisque médial, 72 et 84 mm au latéral (droite, gauche), contre 111 ± 11 et 110 ± 13 mm dans une étude de 92 genoux (kohn_1994). Les ménisques du modèle sont trop courts : leurs cornes sont probablement incomplètes.** Écart médian entre l'os des cryosections et le modèle après recalage : 0,1 à 0,2 mm au fémur et au tibia, quartiles de -0,7 à +0,8 mm. La flexion diffère d'environ 4° entre les deux images.

## Contacts

- Ménisques : écartés des os de 0,1 mm là où ils s'y enfonçaient (1,2 mm au plus). Reste 0,06 mm au plus au ménisque médial droit.
- Disques dans l'os : 3,3 % des points d'un disque au plus dépassent 0,3 mm. Maximum local de 2,6 mm (T12-L1), au bord.
- Ligaments longitudinaux dans les disques : 1,3 % des points au plus dépassent 0,3 mm ; maximum 1,8 mm.
- Ligaments radiés des têtes costales et intertransversaires : recouvrement local avec les disques non corrigé, 2,8 mm au plus lors du premier relevé.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Disques C2-C3 et C3-C4 | Débord derrière l'uncus gauche | Contour coupé | Corrigé, bord approximatif |
| Disque L6-S1 | Cornes postérolatérales sur le sacrum | Contour coupé | Corrigé, bord approximatif |
| Disque L5-L6 et disques thoraciques | Bord remontant sur le pédicule | Marches locales exclues | Corrigé |
| Tibias et fémurs | Os débordant de 1 à 5 mm dans le cartilage, découvert en plaçant les ménisques | Voir `squelette_tronc_membres/reconstruction/surepaisseurs` | Corrigé |

## Maillages et exports

28 pièces. OBJ, FBX, USD et GLB rouverts : 28 pièces, dimensions identiques. STL : 28 fichiers écrits, non rouverts. Version allégée : écart maximal de 0,04 mm.

## Conclusion

Niveau **V2** pour les 28 pièces. Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
