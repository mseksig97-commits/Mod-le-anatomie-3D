# Modélisation anatomique 3D de haute précision

Modèles anatomiques humains en 3D destinés aux professionnels de santé, anatomistes et chirurgiens. Chaque modèle doit être anatomiquement justifiable, documenté et reproductible, et pas seulement réaliste.

**État : région en cours, le [thorax](docs/thorax.md). Premier module : la [cage thoracique osseuse](modules/thorax_squelette/), premier modèle 3D de 59 pièces, non validé.**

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
