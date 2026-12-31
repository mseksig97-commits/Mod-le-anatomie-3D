# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

## Vérification multidirectionnelle
| Vue ou coupe | Date | Relecteur | Constats |
|---|---|---|---|
| Antérieure, oblique gauche, latérale gauche, postérieure | 28 décembre 2026 | Aucun : examen par l'auteur du modèle | Têtes et cols costaux absents au premier passage, rétablis |
| Axiales à six niveaux | 28 décembre 2026 | Aucun : examen par l'auteur du modèle | Côtes et vertèbres distinctes aux articulations sur ces coupes |

Restent à faire : vues latérale droite, supérieure et inférieure, coupes coronales et sagittales complètes, et relecture par un autre rôle.

## Comparaison aux références
| Structure | Mesure | Modèle | Référence | Écart | Source | Décision |
|---|---|---|---|---|---|---|
| Manubrium | Longueur médiane | 45,1 mm | 45,13 ± 4,45 (femmes) | 0 mm | vatzia_2025 | Cohérent |
| Corps du sternum | Longueur médiane | 90,4 mm | 88,18 ± 10,05 (femmes) | +2,2 mm | vatzia_2025 | Cohérent |
| Côte 4, droite et gauche | Longueur | 283,0 et 294,3 mm | 288,9 ± 12,2 | -5,9 et +5,4 mm | park_2015 | Cohérent |
| Côte 5, droite et gauche | Longueur | 291,8 et 300,2 mm | 303,2 ± 12,7 | -11,4 et -3,0 mm | park_2015 | Cohérent |
| Côte 6, droite et gauche | Longueur | 300,9 et 299,7 mm | 309,4 ± 12,3 | -8,5 et -9,7 mm | park_2015 | Cohérent |
| Cartilage 4, droit et gauche | Longueur | 56,4 et 50,6 mm | 52,9 ± 5,2 | +3,5 et -2,3 mm | park_2015 | Cohérent |
| Cartilage 5, droit et gauche | Longueur | 66,9 et 61,4 mm | 69,2 ± 7,1 | -2,3 et -7,8 mm | park_2015 | À gauche, un peu plus d'un écart type |
| Cartilage 6, droit et gauche | Longueur | 88,7 et 87,6 mm | 99,1 ± 9,1 | -10,4 et -11,5 mm | park_2015 | Un peu plus d'un écart type ; limite extrapolée |
| Cartilage 10, droit et gauche | Longueur curviligne | 60,3 et 62,0 mm | 69,6 ± 21,0 | -9,3 et -7,6 mm | hwang_2015 | Cohérent |

Ligne moyenne calculée automatiquement pour les côtes et cartilages. Les définitions exactes des articles n'ont pas été comparées, et le sexe des témoins de Park 2015 n'est pas connu. Les vertèbres ne sont pas encore mesurées.

## Erreurs et corrections
| Structure | Écart constaté | Source | Correction | État |
|---|---|---|---|---|
| Côtes 1 à 12 | Têtes, cols et tubercules absents ; côtes 4 à 6 trop courtes de 30 à 50 mm | park_2015 | Suivi de l'os non étiqueté | Corrigé |
| Côtes 2 à 4 | Extrémité antérieure tronquée | park_2015 | Continuité maintenue par le repérage du réseau | Corrigé |
| Côtes 7 et 8 droites | Extrémité étiquetée avec la côte voisine | Contact des pièces | Fragments rendus à la bonne côte | Corrigé |
| Vertèbres voisines | Chevauchement jusqu'à 0,9 mm | Contrôle géométrique | Surface de contact à mi-distance | Corrigé |
| Vertèbres, côtes, sternum | Ostéophytes et petites excroissances du sujet (débord d’environ 7 mm entre T3 et T4) | Effacés pour un aspect jeune, à la demande du commanditaire ([détail](../squelette_tronc_membres/reconstruction/osteophytes/README.md)) | Modifié volontairement : la forme réelle du sujet est conservée à part |
| Côtes, partie antérieure | Trous et stries, jusqu'à 14 perforations sur une côte | Examen visuel, demande de Martin, comptage des perforations | Seuil local, fermeture et lissage des seules zones trouées ; volume des côtes augmenté de 3 à 22 % | Corrigé, en partie extrapolé ; une perforation reste sur la 8e côte gauche |

## Divergences arbitrées
| Donnée | Valeurs en présence | Valeur retenue | Motif |
|---|---|---|---|
| Longueur du corps du sternum, hommes | 108,13 mm (Vatzia 2025, n = 50) ; 102,4 (Ateşoğlu 2018, n = 97) | Aucune pour l'instant | Écart inférieur à un écart type ; populations et points de mesure à comparer |
| Largeur du pédicule gauche, T2 à T3 | 6,1 et 4,8 mm (Tan 2004) ; 5,6 et 4,1 mm (Lien 2007) | Aucune pour l'instant | Petits effectifs, méthodes différentes |
| Fréquence de la côte cervicale | 1,43 % (Oner 2024) ; 0,94 % (Al Subhi 2022) | Les deux conservées | Populations différentes |

## Contrôle des maillages et des exports

- 59 pièces, chacune fermée et d'un seul tenant ; côtés droit et gauche et ordre des vertèbres vérifiés (`modele/controle.json`).
- Chevauchement résiduel entre pièces : 0,45 mm au plus, mesuré par une nouvelle méthode sur le squelette entier. La tolérance « aucune interpénétration » n'est pas tenue.
- Version allégée : 95 % des points à 0,10 mm ou moins de l'original ; maximum 0,253 mm. La tolérance de 0,25 mm est dépassée ponctuellement sur T10 (`modele/allegement.json`).
- BLEND, GLB, OBJ, FBX, USD et STL réimportés : 59 objets, dimensions conservées.

## Conclusion

Les 59 pièces modélisées sont au niveau **V2**. Quatre cartilages (côtes 11 et 12) restent en V0. Aucune relecture croisée n'a eu lieu, et plusieurs incertitudes bloquantes sont ouvertes : le modèle n'est pas validé.
