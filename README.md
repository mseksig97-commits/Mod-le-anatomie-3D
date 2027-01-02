# Modélisation anatomique 3D de haute précision

Modèles anatomiques humains en 3D destinés aux professionnels de santé, anatomistes et chirurgiens. Chaque modèle doit être anatomiquement justifiable, documenté et reproductible, et pas seulement réaliste.

**État : squelette complet, ligaments, disques, ménisques, larynx, capsules et labrums, plus les muscles, tendons et fascias de tout le corps, 1704 pièces, non validé. Les 261 pièces osseuses et dentaires comprennent 237 pièces issues du même sujet, 21 dents venues d'un autre individu et 3 pièces d'os alvéolaire reconstitué. Depuis le 31 décembre 2026, le squelette est rendu [symétrique](modules/squelette_tronc_membres/reconstruction/symetrie/README.md), en position anatomique et à cinq vertèbres lombales : il ne décrit plus l'anatomie du sujet. Les 770 [ligaments](modules/ligaments/) sont construits d'après des descriptions anatomiques, pas observés sur le sujet. Les 36 [disques et ménisques](modules/disques_menisques/) comprennent 4 ménisques relevés sur le sujet, 23 disques intervertébraux au contour déduit et 9 autres disques construits par calcul. Le [larynx](modules/larynx/) compte 11 cartilages relevés sur ses coupes et 22 ligaments et membranes construits. Les 16 [capsules et labrums](modules/capsules_labrums/) des grandes articulations et les 166 [capsules des petites articulations](modules/capsules_petites_articulations/) sont construits par calcul. Les cinq modules de muscles comptent 422 pièces : [membre supérieur](modules/muscles_membre_superieur/) (118), [tronc vers l'épaule](modules/muscles_tronc_epaule/) (20), [membre inférieur](modules/muscles_membre_inferieur/) (126), [tronc](modules/muscles_tronc/) (75), [tête et cou](modules/muscles_tete_cou/) (83). Les ventres du côté droit sont relevés sur les coupes du sujet. Chaque muscle forme une seule pièce avec ses tendons et ses aponévroses, prolongée par calcul jusqu'à l'os. Le côté gauche est le report du côté droit ([méthode et limites](modules/muscles_membre_superieur/reconstruction/unites/README.md)). Fascias, cloisons et intercostaux sont construits par calcul. Une partie des petits muscles du visage, de l'œil et du larynx manque encore. Autres modules : la [cage thoracique osseuse](modules/thorax_squelette/) (59 pièces), le [tronc et les membres](modules/squelette_tronc_membres/) (150) et le [crâne](modules/crane/) (52, dents et os hyoïde compris).**

| Où | Quoi |
|---|---|
| [docs/charte.md](docs/charte.md) | Mission, rôles, exigences et livrables définis par Martin |
| [docs/processus.md](docs/processus.md) | Les 8 étapes, ce que chacune produit, et qui la relit |
| [docs/regles-de-donnees.md](docs/regles-de-donnees.md) | Statuts de preuve, niveaux de validation, nommage, repère, licences |
| [docs/sources.md](docs/sources.md) | Jeux de données généraux examinés, avec limites et droits |
| [.claude/agents/](.claude/agents/) | Les quatre rôles, utilisables comme agents Claude Code |
| [gabarits/module/](gabarits/module/) | Point de départ d'un module |
| [outils/verifier_module.py](outils/verifier_module.py) | Contrôle automatique de la traçabilité |

## Commencer un module

```sh
cp -r gabarits/module modules/<region>
# compléter modules/<region>/module.json, puis suivre docs/processus.md
python3 outils/verifier_module.py modules/<region>
```

Le contrôle ne demande que Python 3.10 ou plus. Il vérifie la traçabilité et la cohérence des fichiers ; **il ne juge pas l'exactitude anatomique**, qui relève de la relecture.

## Avertissement

Ces modèles ne sont pas un dispositif médical et ne doivent pas servir à planifier ou à guider un acte sur un patient.
