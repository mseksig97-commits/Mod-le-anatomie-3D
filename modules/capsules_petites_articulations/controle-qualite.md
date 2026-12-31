# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste. Aucune superposition aux coupes anatomiques.**

![Capsules des petites articulations](modele/apercu.jpg)

## Contacts

- **Axe de la nappe dans l'os** : aucun point pour 109 capsules sur 167. Au plus 2,5 mm (tête de la huitième côte droite) et 14 % de la surface (C6-C7 à gauche).
- **Volume partagé avec les os** : 22 % en médiane, 38 % au plus (C4-C5 à droite). La face profonde de la nappe est posée sur l'os.
- **Os voisins** : sept capsules touchent un os qu'elles ne relient pas, 10 % de leur volume au plus. Il s'agit surtout des os sésamoïdes, qui sont en réalité pris dans la capsule.
- **Ligaments voisins** : recouvrement non mesuré.

## Dimensions

Aucune mesure publiée n'a servi de contrôle. Les deux distances de l'acromioclaviculaire sont reprises d'une étude pour placer les insertions.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Atlantoaxiale latérale droite | La dent de l'axis était prise pour une surface articulaire | Recherche limitée aux surfaces latérales | Corrigé |
| Temporomandibulaires | Méthode automatique inadaptée, bouche ouverte | Insertions placées à la main | Corrigé, échancrure latérale à gauche |
| Têtes des côtes 1 et 2 | Nappe étalée sur le col | Recherche limitée à la tête | Corrigé |
| Costotransversaires 1, T1-T2 à gauche | Surface articulaire non trouvée | Critère de recherche adapté | Corrigé |
| 27 capsules du rachis et des côtes | Nappe étirée par endroits à plus de trois fois sa longueur médiane, car l'insertion était placée en dedans du rebord articulaire | Insertion ramenée au rebord ; 53 capsules modifiées | Corrigé pour 26. Reste l'atlantooccipitale droite. L'axe entre davantage dans l'os, voir `axe_dans_os` |

## Maillages et exports

167 surfaces fermées, allégées en gardant un point de grille sur deux : écart de 0,63 mm au plus et volume réduit de 2,7 % au plus. Le GLB est réduit une seconde fois (0,10 mm au plus). OBJ, FBX, USD et GLB rouverts : 167 pièces. STL : fichiers écrits, non rouverts.

## Aspect

Depuis le 29 décembre 2026, les pièces fibreuses portent une texture de fibres dessinée par calcul, sans valeur anatomique. Elle suit la direction générale de la pièce. Exports refaits et rouverts (OBJ, FBX, USD).

## Raccord des insertions

Le 30 décembre 2026, les extrémités ont été refaites pour épouser l'os et s'y enfoncer (`ligaments/reconstruction/epouser.py`). Mesure sur les 167 capsules : 16 extrémités sur 334 dépassent l'os de plus de 0,2 mm, au plus 0,8 mm. Surfaces toutes fermées. Exports refaits et rouverts (OBJ, FBX, USD, GLB). C'est un choix de forme, pas une donnée anatomique.

## Conclusion

Niveau **V2** pour les 167 pièces. Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
