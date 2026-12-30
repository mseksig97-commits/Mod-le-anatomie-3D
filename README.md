# Modélisation anatomique 3D de haute précision

Modèles anatomiques humains en 3D destinés aux professionnels de santé, anatomistes et chirurgiens. Chaque modèle doit être anatomiquement justifiable, documenté et reproductible, et pas seulement réaliste.

**État : squelette complet, ligaments, disques, ménisques, larynx, capsules et labrums, plus les muscles, tendons et fascias de tout le corps, 1985 pièces, non validé. Les 260 pièces osseuses et dentaires comprennent 236 pièces du même sujet, 21 dents venues d'un autre individu et 3 pièces d'os alvéolaire reconstitué. Les 772 [ligaments](modules/ligaments/) sont construits d'après des descriptions anatomiques, pas observés sur le sujet. Les 37 [disques et ménisques](modules/disques_menisques/) comprennent 4 ménisques relevés sur le sujet, 24 disques intervertébraux au contour déduit et 9 autres disques construits par calcul. Le [larynx](modules/larynx/) compte 11 cartilages relevés sur ses coupes et 21 ligaments et membranes construits. Les 16 [capsules et labrums](modules/capsules_labrums/) des grandes articulations et les 167 [capsules des petites articulations](modules/capsules_petites_articulations/) sont construits par calcul. Le module [muscles du membre supérieur](modules/muscles_membre_superieur/) compte 98 ventres relevés sur les coupes du sujet, 110 tendons et 20 fascias, aponévroses et rétinaculums construits par calcul. Le module [muscles du tronc vers l'épaule](modules/muscles_tronc_epaule/) compte 16 ventres relevés de la même façon, 12 tendons et 8 fascias et lames construits. Le module [muscles du membre inférieur](modules/muscles_membre_inferieur/) compte 96 ventres ou groupes de ventres, 92 pièces de tendon et 30 fascias, cloisons et rétinaculums. Le module [muscles du tronc](modules/muscles_tronc/) compte 91 pièces : paroi du ventre, dos profond, diaphragme, intercostaux, plancher pelvien, leurs tendons, aponévroses et fascias. Le module [muscles de la tête et du cou](modules/muscles_tete_cou/) compte 74 ventres relevés sur les coupes, 47 tendons et 7 fascias construits par calcul. Une partie des petits muscles du visage, de l'œil et du larynx manque encore. Autres modules : la [cage thoracique osseuse](modules/thorax_squelette/) (59 pièces), le [tronc et les membres](modules/squelette_tronc_membres/) (149) et le [crâne](modules/crane/) (52, dents et os hyoïde compris).**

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
