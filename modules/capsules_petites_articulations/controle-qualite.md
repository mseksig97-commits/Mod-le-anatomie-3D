# Rapport de contrôle qualité

Contrôles du 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste. Aucune superposition aux coupes anatomiques.**

![Capsules des petites articulations](modele/apercu.jpg)

## Contacts

- **Axe de la nappe dans l'os** : aucun point pour 128 capsules sur 167. Au plus 2,4 mm (tête de la septième côte droite) et 3 % de la surface (C3-C4 à droite).
- **Volume partagé avec les os** : 23 % en médiane, 40 % au plus (C4-C5 à droite). La face profonde de la nappe est posée sur l'os.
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
| Une quinzaine de capsules du rachis et des côtes | Nappe étirée par endroits | Non corrigé | Ouvert, voir `longueur_irreguliere` |

## Maillages et exports

167 surfaces fermées, allégées en gardant un point de grille sur deux : écart de 0,74 mm au plus et volume réduit de 6,5 % au plus. Le GLB est réduit une seconde fois (0,18 mm au plus). OBJ, FBX, USD et GLB rouverts : 167 pièces. STL : fichiers écrits, non rouverts.

## Conclusion

Niveau **V2** pour les 167 pièces. Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
