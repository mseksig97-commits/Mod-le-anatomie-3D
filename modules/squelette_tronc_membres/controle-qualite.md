# Rapport de contrôle qualité

## Vérification multidirectionnelle

Vues antérieure, latérale gauche et postérieure, vues rapprochées du bassin, des épaules, d'une main et des pieds, et plan propre de chaque doigt et orteil : 28 décembre 2026, examen par l'auteur du modèle seulement. **Aucune relecture par un autre rôle.**

## Comparaison aux références (femmes)

| Os | Modèle, droite et gauche | Référence | Source | Décision |
|---|---|---|---|---|
| Fémur | 430,4 et 429,0 mm | 430,6 ± 43,1 | simon_2023 | Cohérent |
| Tibia | 351,6 et 346,0 mm | 350,2 ± 27,8 | simon_2023 | Cohérent |
| Os coxal, hauteur | 224,0 et 225,6 mm | 203,5 ± 9,3 | collu_2026 | **Plus de 2 écarts types**, non expliqué |
| Métacarpien 1 | 45,7 et 46,3 mm | 42,9 ± 3,0 | rodriguez_2027 | Environ 1 écart type |
| Métacarpien 2 | 69,9 et 69,0 mm | 64,0 ± 4,5 | rodriguez_2027 | 1,1 à 1,3 écart type |
| Métacarpien 3 | 67,8 et 70,4 mm | 62,6 ± 4,4 | rodriguez_2027 | 1,2 à 1,8 écart type |
| Métacarpien 4 | 57,4 et 58,4 mm | 53,4 ± 3,6 | rodriguez_2027 | 1,1 à 1,4 écart type |
| Métacarpien 5 | 56,8 et 56,8 mm | 49,1 ± 3,4 | rodriguez_2027 | **Plus de 2 écarts types**, non expliqué |

Le modèle est mesuré par la plus grande distance entre deux points, ce qui peut dépasser la définition des articles. L'échelle n'est pas en cause : une sphère ajustée aux têtes fémorales donne le même diamètre dans les coupes et en hauteur, à 0,2 % près. Les autres os n'ont pas de référence retenue.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Rachis lombal | Vertèbre oubliée : le réseau n'en connaît que cinq | Six niveaux séparés | Corrigé |
| Phalanges des mains et des pieds | Limites décalées de quelques millimètres, longueurs invraisemblables | 36 interlignes relus dans le plan de chaque rayon (`interlignes.json`) | Corrigé |
| Têtes des 4es métacarpien droit et métatarsiens | Fragment attribué à la phalange | Idem | Corrigé |
| Bassin, scapulas, fémurs, petits os | Perforations là où la corticale est trop mince | Seuil local, fermeture, lissage | Corrigé, en partie extrapolé |
| Coudes | Coupés par le bord du champ | Aucune | **Ouvert** |
| Trapézoïde, trapèze, cunéiforme latéral | Volumes différents à droite et à gauche | Aucune | **Ouvert** |

## Maillages et exports

- 149 pièces, surfaces fermées. Chacune est d'un seul tenant, sauf l'ulna droite, en deux fragments au coude.
- Chevauchement entre pièces voisines, thorax compris : 0,45 mm au plus (C7 et T1, T12 et L1). La tolérance « aucune interpénétration » n'est pas tenue.
- Version allégée : 95 % des points à 0,14 mm ou moins de l'original ; maximum 0,25 mm.
- BLEND, GLB, OBJ, FBX, USD et STL rouverts : 149 objets et dimensions identiques.

## Conclusion

Niveau **V2** pour les 149 pièces. Le modèle n'est pas validé : aucune relecture, et des incertitudes bloquantes sont ouvertes.
