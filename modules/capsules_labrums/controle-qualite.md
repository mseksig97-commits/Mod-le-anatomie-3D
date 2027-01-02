# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

Contrôles du 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

![Capsules et labrums](modele/apercu.jpg)

## Superposition aux images

- **Hanche** : la capsule suit la couche pâle visible sur les coupes anatomiques ; le labrum repose sur le rebord.
- **Épaule** : trajet plausible ; l'extrémité humérale postérieure s'incurve un peu trop.
- **Coude, genou, cheville : non superposés aux coupes.**

## Dimensions

| Mesure | Droite | Gauche | Référence, femmes |
|---|---|---|---|
| Diamètre au rebord acétabulaire | 53,8 mm | 53,9 mm | 50,3 ± 5,0 (`capurro_soler_2026`) |
| Hauteur de la glène | 33,5 mm | 34,2 mm | 34,8 ± 2,2 (`mathews_2017`) |
| Largeur de la glène | 25,4 mm | 25,4 mm | 26,2 ± 1,6 (`mathews_2017`) |
| Pointe du coronoïde à l'insertion | 4,4 mm | 4,8 mm | 2,36 ± 0,39 (`ablove_2006`) ; 5,9 (`weber_2009`), sexe non précisé |

Les trois premières lignes contrôlent l'os, pas les pièces construites. La hauteur du labrum acétabulaire est reprise d'une publication : elle ne constitue pas un contrôle.

Longueur médiane des capsules, sans référence comparée :

| Capsule | Droite | Gauche |
|---|---|---|
| Hanche | 46 mm | 47 mm |
| Épaule | 28 mm | 30 mm |
| Coude | 37 mm | 32 mm |
| Cheville | 15 mm | 15 mm |
| Genou | 56 mm | 53 mm |

## Contacts

- **Axe de la nappe dans l'os** : nul à la hanche, à l'épaule et à la cheville droite. Cheville gauche 0,6 % de la surface (0,5 mm). Genoux 0,7 et 0,8 % (2,1 mm). Coude droit 0,4 % (3,7 mm) et gauche moins de 0,1 % (0,9 mm).
- **Volume partagé avec l'os** : le plus grand est celui du coude droit avec l'humérus, 0,43 cm³ sur 6,67 cm³.
- **Ligaments voisins** : beaucoup traversent en partie la capsule, jusqu'à 83 % de leur volume. Dans la réalité, ils l'épaississent. Le ligament croisé postérieur est recouvert à 19 % près du tibia.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Fémurs et os coxaux (module `squelette_tronc_membres`) | Surface de l'acétabulum trop épaisse et en escalier ; à gauche, rebord antérieur attribué au fémur | [Interligne relu sur le scanner](../squelette_tronc_membres/reconstruction/hanches/README.md) | Corrigé, petite crête restante à gauche |
| Labrum glénoïdal | Rebord confondu avec l'acromion et le coracoïde | Recherche limitée au bord continu de la glène | Corrigé |
| Capsules du coude | Bord médial déchiqueté | Insertion replacée sous l'épicondyle, nappe lissée | Corrigé, contact local restant |
| Capsules du genou | Bords patellaires en dents de scie | Bords fixés avant la mise en tension | Corrigé |

## Maillages et exports

16 surfaces fermées. OBJ, FBX, USD et GLB rouverts : 16 pièces. STL : fichiers écrits, non rouverts.

## Aspect

Depuis le 29 décembre 2026, les pièces fibreuses portent une texture de fibres dessinée par calcul, sans valeur anatomique. Elle suit la direction générale de la pièce. Exports refaits et rouverts (OBJ, FBX, USD).

## Raccord des insertions

Le 30 décembre 2026, les extrémités ont été refaites pour épouser l'os et s'y enfoncer (`ligaments/reconstruction/epouser.py`). Mesure sur les 10 capsules : 3 extrémités sur 20 dépassent l'os de plus de 0,2 mm, au plus 0,7 mm. Les labrums et les zones orbiculaires ne sont pas modifiés. Surfaces toutes fermées. Exports refaits et rouverts (OBJ, FBX, USD, GLB). C'est un choix de forme, pas une donnée anatomique.

## Conclusion

Niveau **V2** pour les 16 pièces. Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
