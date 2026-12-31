# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

## Vérification multidirectionnelle

Vues antérieure, latérales, inférieure et oblique, coupes axiales, coronales et sagittales superposées au scanner : 29 décembre 2026, examen par l'auteur du modèle seulement. **Aucune relecture par un autre rôle.**

## Comparaison aux références (femmes)

| Mesure | Modèle | Référence | Source | Écart |
|---|---|---|---|---|
| Longueur maximale | 181,8 mm | 170,4 ± 6,5 | hoshioka_2025 | +1,8 écart type |
| Largeur bizygomatique | 124,4 mm | 130,3 ± 4,2 | hoshioka_2025 | -1,4 écart type |
| Hauteur basion-bregma | 142,5 mm | 136,8 ± 5,2 | hoshioka_2025 | +1,1 écart type |
| Longueur basion-nasion | 100,7 mm | 96,8 ± 4,3 | hoshioka_2025 | +0,9 écart type |
| Foramen magnum, longueur | 31,2 mm | 36,7 ± 2,4 | hoshioka_2025 | -2,3 écart type |
| Foramen magnum, largeur | 27,9 mm | 28,87 ± 2,7 | uthman_2024 | -0,4 écart type |

Les références portent sur d'autres populations que celle du sujet. Points placés par calcul sur la surface : ils peuvent différer de ceux des articles. Largeur maximale de la voûte 140,3 mm et largeur bicondylienne 120,0 mm, sans référence retenue.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Condyles et tête de la mandibule | Étiquettes débordant sur l'atlas et le temporal | Séparation par l'interligne | Corrigé |
| Paroi du sinus maxillaire | Perforée : os trop mince pour le scanner | Complétée le long de l'air, sommets marqués | Corrigé, extrapolé |
| Ethmoïde, cornets | Lamelles absentes | Aucune | **Ouvert** |
| Os hyoïde | Grandes cornes tronquées et fragment de cartilage thyroïde soudé, découverts le 29 décembre 2026 | Refait sur le scanner | Corrigé |
| Limites du visage et de la base | En partie invisibles au scanner | Placées d'après l'anatomie habituelle, statut déclaré | **Ouvert** |

## Maillages et exports

- 28 pièces. Pièces à arêtes anormales : aucune.
- Chevauchement entre pièces voisines : 0,5 mm au plus (sphénoïde et ethmoïde). La tolérance du cahier des charges est tenue.
- Version allégée : 95 % des points à 0,09 mm ou moins de l'original ; maximum 0,16 mm.

## Conclusion

Niveau **V2** pour les 28 pièces. Le modèle n'est pas validé : aucune relecture, et des incertitudes bloquantes sont ouvertes.

## Dents ajoutées (2026-12-29)

- 21 dents d'un donneur, statut « extrapolé », teinte bleutée, regroupées à part dans la visionneuse. Les 7 dents du sujet ne sont pas modifiées.
- Maillages fermés ; contacts entre voisines réglés, sauf recouvrement résiduel mesuré à la pose.
- Largeurs mésiodistales : au plus 1,7 écart type au-dessus de la moyenne des femmes (soundarya_2021).
- Bouche fermée, chevauchement maximal de 2,0 mm (dents 24 et 34) : occlusion non réglée.
- Os alvéolaire reconstitué en trois pièces séparées, statut « extrapolé ». Les os du sujet ne sont pas modifiés.
- Surface de racine visible, mesurée plus de 2,5 mm sous le collet : 0,5 % au plus. Couronnes couvertes par l'os : 0 à 3 %, sauf la dent 47 (26 %), qui entre dans la branche réelle de la mandibule.
- Rien n'est ajouté dans les fosses nasales et les sinus, sauf une lame d'environ 0,9 mm autour des racines qui y pénètrent.
- Relecture par un anatomiste ou un dentiste : non faite.
