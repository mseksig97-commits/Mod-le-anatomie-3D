# Processus par module

Chaque étape est relue par un autre rôle que celui qui la produit. Une étape refusée retourne à son auteur, avec le motif consigné dans `controle-qualite.md`.

| # | Étape | Produit par | Relu par | Terminée quand |
|---|---|---|---|---|
| 1 | Recherche des sources | Documentaliste | Anatomiste | Les sept champs de chaque source sont remplis dans `sources.json`, licence comprise |
| 2 | Cahier des charges | Anatomiste | Coordinateur | Le périmètre, les structures incluses et exclues et les tolérances sont écrits dans `cahier-des-charges.md` |
| 3 | Analyse morphométrique | Documentaliste et anatomiste | Coordinateur | Chaque mesure retenue a une valeur, une dispersion, un effectif et une source, ou une incertitude ouverte |
| 4 | Reconstruction 3D | Modélisateur | Anatomiste | Chaque structure est un objet séparé, nommé par son identifiant |
| 5 | Vérification multidirectionnelle | Anatomiste | Coordinateur | Vues antérieure, postérieure, latérales, supérieure et inférieure examinées, plus les coupes axiales, coronales et sagittales |
| 6 | Comparaison aux références | Anatomiste et documentaliste | Coordinateur | Les mesures du modèle sont comparées aux valeurs publiées, et les coupes à une imagerie de référence |
| 7 | Corrections | Modélisateur | Auteur de la remarque | Chaque erreur est corrigée ou devient une incertitude déclarée |
| 8 | Validation croisée | Coordinateur | Les trois autres rôles | Le contrôle automatique passe et les niveaux de validation sont attribués |

## Arbitrage des divergences

Quand deux sources se contredisent, le coordinateur retient l'une d'elles d'après la méthode, l'effectif et l'adéquation à la population modélisée, et jamais d'après le rendu. Il consigne les deux valeurs et le motif du choix. Si les preuves ne départagent pas les sources, la donnée est `incertain`.

## Indépendance des relectures

Deux agents fondés sur le même modèle d'IA peuvent partager les mêmes erreurs. Leur accord ne constitue donc pas une preuve : une relecture doit citer une source ou une mesure, et la validation finale (V4) revient à un expert humain.
