# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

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
| Volume | 2,09 / 2,54 cm³ | 1,11 / 1,29 cm³ |
| Hauteur au bord externe, médiane | 6,6 / 7,2 mm | 3,9 / 4,1 mm |
| Largeur, médiane | 5,5 / 6,5 mm | 8,2 / 11,0 mm |
| **Longueur du bord externe** | **103 / 100 mm** | **78 / 83 mm** |
| Référence `aggad_2022`, 12 femmes | 65,9 ± 8,8 / 74,2 ± 8,1 mm | 71,8 ± 9,5 / 65,8 ± 9,2 mm |
| Référence `kohn_1994`, 92 genoux | 111 ± 11 mm | 110 ± 13 mm |

Hauteurs et largeurs relevées avant l'écartement des os, à intervalles réguliers le long du ménisque, cornes comprises.

**Les deux références se contredisent**, sans doute parce qu'elles ne mesurent pas la même chose : `aggad_2022` mesure au fil des ménisques excisés, attaches coupées ; la méthode de `kohn_1994` n'est pas précisée dans son résumé. Le ménisque médial est à un écart type de `kohn_1994` et bien plus long que chez `aggad_2022` ; le latéral est à moins de deux écarts types d'`aggad_2022` et plus de deux sous `kohn_1994`. La longueur ne permet donc pas de conclure. Le contour a été vérifié par superposition sur les coupes axiales (`axv.py`).

Écart médian entre l'os des cryosections et le modèle après recalage : 0,1 à 0,2 mm au fémur et au tibia, quartiles de -0,7 à +0,8 mm. La flexion diffère d'environ 4° entre les deux images.

![Ménisques droits avant et après](modele/menisques-cornes.jpg)

## Disques articulaires et disque interpubien

![Disques ajoutés](modele/disques-articulaires.jpg)

| Disque | Étendue, mm | Épaisseur au centre, mm | Près du bord, mm | Entrée maximale dans l'os, mm |
|---|---|---|---|---|
| Disque de l’articulation temporomandibulaire, côté droit | 17,4 × 13,1 | 0,96 | 0,84 | 0,7 |
| Disque de l’articulation sternoclaviculaire, côté droit | 24,5 × 21,8 | 1,41 | 1,99 | 0,0 |
| Disque de l’articulation acromioclaviculaire, côté droit | 10,2 × 4,8 | 1,11 | 0,91 | 0,0 |
| Disque de l’articulation radio-ulnaire distale, côté droit | 11,9 × 12,6 | 0,94 | 1,4 | 0,0 |
| Disque de l’articulation temporomandibulaire, côté gauche | 20,0 × 11,9 | 0,95 | 0,78 | 1,27 |
| Disque de l’articulation sternoclaviculaire, côté gauche | 17,1 × 15,6 | 1,41 | 1,99 | 0,0 |
| Disque de l’articulation acromioclaviculaire, côté gauche | 9,6 × 4,1 | 1,11 | 0,91 | 0,0 |
| Disque de l’articulation radio-ulnaire distale, côté gauche | 10,5 × 13,6 | 0,98 | 1,41 | 0,0 |
| Disque interpubien | 32,1 × 24,4 | 3,57 | 3,14 | 0,32 |

Coupes contrôlées dans deux plans par articulation, à droite et à gauche, **sur le modèle seulement**. Les images du sujet n'ont pas été examinées pour ces disques. Mâchoire : l'épaisseur au centre reprend la moyenne publiée, 0,94 ± 0,51 mm (`savignat_2025`), et n'est donc pas un contrôle indépendant.

Recouvrement avec les ligaments : 1,0 mm au plus, au ligament sternoclaviculaire postérieur. Recouvrement avec les capsules : non mesuré.

## Contacts

- Ménisques : écartés des os de 0,1 mm là où ils s'y enfonçaient (1,5 mm au plus). Reste 0,2 mm au plus au ménisque médial droit.
- Disques dans l'os : 3,3 % des points d'un disque au plus dépassent 0,3 mm. Maximum local de 2,6 mm (T12-L1), au bord.
- Ligament longitudinal antérieur, élargi depuis : aucune entrée de plus de 0,3 mm dans les disques. Ligament postérieur : 1,8 mm au plus lors du contrôle précédent.
- Ligaments radiés des têtes costales et intertransversaires : recouvrement local avec les disques non corrigé, 2,8 mm au plus lors du premier relevé.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Disques C2-C3 et C3-C4 | Débord derrière l'uncus gauche | Contour coupé | Corrigé, bord approximatif |
| Disque L6-S1 | Cornes postérolatérales sur le sacrum | Contour coupé | Corrigé, bord approximatif |
| Disque L5-L6 et disques thoraciques | Bord remontant sur le pédicule | Marches locales exclues | Corrigé |
| Ménisques | Cornes antérieures arrêtées trop tôt : 20 mm environ manquaient aux ménisques médiaux, 6 mm au latéral droit | Relevées sur les coupes axiales | Corrigé ; cornes postérieures non suivies jusqu'au tibia |
| Tibias et fémurs | Os débordant de 1 à 5 mm dans le cartilage, découvert en plaçant les ménisques | Voir `squelette_tronc_membres/reconstruction/surepaisseurs` | Corrigé |

## Maillages et exports

37 pièces. OBJ, FBX, USD et GLB rouverts : 37 pièces, dimensions identiques. STL : 37 fichiers écrits, non rouverts. Version allégée : écart maximal de 0,04 mm.

## Conclusion

Niveau **V2** pour les 37 pièces. Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
