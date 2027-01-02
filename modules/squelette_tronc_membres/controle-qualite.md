# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

## Vérification multidirectionnelle

Vues antérieure, latérale gauche et postérieure, vues rapprochées du bassin, des épaules, d'une main et des pieds, et plan propre de chaque doigt et orteil : 28 et 29 décembre 2026, examen par l'auteur du modèle seulement. **Aucune relecture par un autre rôle.**

## Comparaison aux références (femmes)

| Os | Modèle, droite et gauche | Référence | Source | Décision |
|---|---|---|---|---|
| Fémur | 426,5 et 424,4 mm | 430,6 ± 43,1 | simon_2023 | Cohérent |
| Tibia | 348,9 et 345,2 mm | 350,2 ± 27,8 | simon_2023 | Cohérent |
| Os coxal, hauteur | 223,5 et 225,0 mm | 203,5 ± 9,3 | collu_2026 | **Plus de 2 écarts types**, non expliqué |
| Métacarpien 1 | 44,9 et 45,6 mm | 42,9 ± 3,0 | rodriguez_2027 | Environ 1 écart type |
| Métacarpien 2 | 69,1 et 68,2 mm | 64,0 ± 4,5 | rodriguez_2027 | 1,1 à 1,3 écart type |
| Métacarpien 3 | 66,5 et 69,1 mm | 62,6 ± 4,4 | rodriguez_2027 | 1,2 à 1,8 écart type |
| Métacarpien 4 | 56,2 et 57,2 mm | 53,4 ± 3,6 | rodriguez_2027 | 1,1 à 1,4 écart type |
| Métacarpien 5 | 55,9 et 56,1 mm | 49,1 ± 3,4 | rodriguez_2027 | **Plus de 2 écarts types**, non expliqué |

Le modèle est mesuré par la plus grande distance entre deux points, ce qui peut dépasser la définition des articles. L'échelle n'est pas en cause : une sphère ajustée aux têtes fémorales donne le même diamètre dans les coupes et en hauteur, à 0,2 % près. Les autres os n'ont pas de référence retenue.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Rachis lombal | Vertèbre oubliée : le réseau n'en connaît que cinq | Six niveaux séparés | Corrigé |
| Phalanges des mains et des pieds | Limites décalées de quelques millimètres, longueurs invraisemblables | 36 interlignes relus dans le plan de chaque rayon (`interlignes.json`) | Corrigé |
| Têtes des 4es métacarpien droit et métatarsiens | Fragment attribué à la phalange | Idem | Corrigé |
| Bassin, scapulas, fémurs, petits os | Perforations là où la corticale est trop mince | Seuil local, fermeture, lissage | Corrigé, en partie extrapolé |
| Coudes | Coupés par le bord du champ | Reconstruits sur les cryosections du même sujet | Corrigé, position à 1 ou 2 mm près |
| Humérus, radius, ulna | Diaphyses trop épaisses : seuil trop bas, aggravé par le bord du champ | Bord repris à mi-hauteur du signal | Corrigé |
| Fémur, tibia, fibula, clavicule, scapula, os coxal, métacarpiens, métatarsiens | Même excès, confirmé sur les cryosections (médiane de 0,3 à 1,3 mm par face selon l'os) | Bord à mi-hauteur du signal ; écart médian restant de 0,06 à 0,35 mm | Corrigé |
| Vertèbres, sacrum, patella, carpe, tarse, phalanges | Excès possible, contrôle non concluant | Correction limitée à la corticale dense | **Ouvert** |
| Fémurs, tibias, os coxaux, talus, calcanéus | Os trop épais de 1 à 5 mm près des articulations, crêtes inexistantes sur les tibias, fosse acétabulaire et sinus du tarse comblés à tort | Bord osseux du scanner rétabli ([détail](reconstruction/surepaisseurs/README.md)) | Corrigé ; cuboïde, sacrum, ulna, radius et clavicules non recontrôlés |
| Fémurs et os coxaux, hanche | Acétabulum trop épais jusqu'à environ 3 mm, surfaces en escalier, rebord antérieur gauche attribué au fémur | Interligne relu sur le scanner ([détail](reconstruction/hanches/README.md)) | Corrigé ; crête d'environ 1 mm sur la tête gauche |
| Atlas et axis | Atlas tronqué en haut et empiétant de 2,7 mm sur l'occipital | Refaits sur le scanner de la tête à 0,49 mm | Corrigé |
| Axis et troisième vertèbre cervicale | Chevauchement local allant jusqu'à 1,35 mm | Surfaces séparées à mi-distance, déplacement local de 1,5 mm au plus | Corrigé, contact approximatif |
| Vertèbres, petits os, extrémités des os longs | Ostéophytes et petites excroissances du sujet (débord jusqu’à 10 mm entre L2 et L3, à droite) | Effacés pour un aspect jeune, à la demande du commanditaire ([détail](reconstruction/osteophytes/README.md)) | Modifié volontairement : la forme réelle du sujet est conservée à part |
| Trapézoïde, trapèze, cunéiforme latéral | Volumes différents à droite et à gauche | Aucune | **Ouvert** |

## Coudes

Les deux coudes viennent des cryosections de la même femme, pas d'un autre sujet ni d'une symétrie.

| Contrôle | Droite | Gauche |
|---|---|---|
| Écart médian entre coupes et scanner à la jonction, humérus / ulna / radius | 0,12 / 0,35 / 0,18 mm | 0,15 / 0,26 / 0,21 mm |
| Même écart, 90e centile | 0,31 / 0,87 / 0,45 mm | 0,36 / 0,80 / 0,55 mm |
| Interligne huméro-ulnaire le plus étroit, coupes puis modèle | 0,5 puis 0,1 mm | 1,5 puis 2,2 mm |
| Interligne huméro-radial le plus étroit, coupes puis modèle | 2,2 puis 2,4 mm | 2,1 puis 2,1 mm |
| Tête du radius, diamètres | 20,7 × 19,5 mm | 20,8 × 19,5 mm |
| Largeur épicondylienne | 59,8 mm | 59,1 mm |
| Longueur du radius | 220,1 mm | 220,3 mm |

L'écart à la jonction est mesuré sur la diaphyse, là où les deux images voient l'os. Il ne mesure pas la précision de l'extrémité articulaire elle-même. À droite, l'ulna a été glissée de 0,9 mm et le radius de 1,9 mm le long de leur axe pour retrouver les interlignes des coupes : l'interligne huméro-radial droit n'est donc pas un contrôle indépendant.

## Maillages et exports

- 149 pièces, surfaces fermées. Chacune est d'un seul tenant.
- Chevauchement entre pièces voisines, thorax compris : 0,45 mm au plus (C7 et T1, T12 et L1). La tolérance « aucune interpénétration » n'est pas tenue.
- Version allégée : 95 % des points à 0,14 mm ou moins de l'original ; maximum 0,25 mm.
- BLEND, GLB, OBJ, FBX, USD et STL rouverts : 149 objets et dimensions identiques.

## Conclusion

Niveau **V2** pour les 149 pièces. Le modèle n'est pas validé : aucune relecture, et des incertitudes bloquantes sont ouvertes.
