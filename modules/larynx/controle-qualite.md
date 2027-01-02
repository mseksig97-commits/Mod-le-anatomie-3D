# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Larynx](modele/apercu.jpg)

## Superposition aux images

- Cartilages : contours conformes aux cryosections. Le cône élastique, le ligament cricothyroïdien et la membrane thyrohyoïdienne suivent les lignes pâles visibles.
- Placement sur le scanner : thyroïde et cricoïde, recalés séparément, diffèrent de 0,46 mm en moyenne. Le haut du cou a bougé entre les deux séries : 2 à 3 mm au cartilage triticé gauche.

## Dimensions

| Mesure | Modèle | Référence |
|---|---|---|
| Angle du cartilage thyroïde | **77,5°** | 98,6 ± 5,8° (`anglitoiu_2026`) ; 103,0 ± 14,8° (`sahin_2023`) |
| Hauteur médiane du thyroïde | **16,1 mm** | 22,6 ± 2,5 (`anglitoiu_2026`) |
| Longueur antéropostérieure du thyroïde | 33,6 mm | 36,4 ± 2,6 (`anglitoiu_2026`) |
| Commissure antérieure au bord inférieur | 5,8 mm | 7,7 ± 1,9 (`anglitoiu_2026`) |
| Épiglotte, hauteur × largeur | 33,9 × 22,3 mm | 29,1 ± 0,5 × 22,2 ± 0,6, sexes mêlés (`vadgaonkar_2024`) |
| Ligament cricothyroïdien médian, hauteur × largeur | 9,6 × 9,3 mm | 10,4 × 8,2 (`dover_1996`) |

**Deux valeurs s'écartent nettement** : l'angle du thyroïde et sa hauteur médiane, à plus de deux écarts types des femmes d'`anglitoiu_2026`. Les contours suivent pourtant les coupes. Particularité du sujet, différence de méthode de mesure ou erreur : non tranché.

Sans référence comparée : lame du cricoïde 22,2 mm, arc 7,0 mm ; aryténoïdes 14,9 mm ; ligaments vocaux 12,8 mm ; ligaments vestibulaires 16,8 et 16,4 mm.

## Contacts

- Aucun contact de plus de 1 mm³ avec les vertèbres, la mandibule ou les autres ligaments.
- Entre cartilages : 3,6 mm³ au plus (triticé gauche et os hyoïde).

## Constats sur le sujet

- Corne supérieure gauche du thyroïde absente, avec un corps calcifié isolé de 12 mm : grand cartilage triticé ou corne détachée.
- Formation arrondie brune d'environ 10 × 13 mm en avant de l'épiglotte. **Nature non établie, non modélisée**, à montrer à un spécialiste.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Lames minces | Bords en dents de scie | Contours lissés d'une coupe à l'autre | Corrigé |
| Cartilage cricoïde | Deux fausses anses | Lissage du volume élargi | Corrigé |
| Cône élastique | Attaché à la lame du cricoïde, traversant le muscle | Attaché à l'arc, guidé par la ligne visible | Corrigé |
| Cartilage triticé gauche | Soudé à l'os hyoïde et à une vertèbre | Séparé | Corrigé |
| Os hyoïde (module `crane`) | Grandes cornes tronquées, fragment de thyroïde soudé | Refait sur le scanner | Corrigé |

## Maillages et exports

32 pièces. OBJ, FBX, USD et GLB rouverts : 32 pièces. STL : fichiers écrits, non rouverts. Version allégée : écart maximal de 0,057 mm.

## Aspect

Depuis le 29 décembre 2026, les pièces fibreuses portent une texture de fibres dessinée par calcul, sans valeur anatomique. Elle suit la direction générale de la pièce. Exports refaits et rouverts (OBJ, FBX, USD).

## Raccord des insertions

Le 30 décembre 2026, les extrémités ont été refaites pour épouser l'os et s'y enfoncer (`ligaments/reconstruction/epouser.py`). L'écart aux cartilages n'a pas été remesuré après le raccord. Surfaces toutes fermées. Exports refaits et rouverts (OBJ, FBX, USD, GLB). C'est un choix de forme, pas une donnée anatomique.

## Conclusion

Niveau **V2** pour les 32 pièces. Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
