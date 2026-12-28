# Charte du projet

Établie par Martin le 28 décembre 2026. Ce document reprend ses exigences ; seul Martin les modifie.

## Mission

Développer des modèles anatomiques humains en 3D d'une fidélité scientifique, morphologique, topographique et clinique élevée, au niveau d'une anatomie médicale et chirurgicale avancée.

## Rôles

| Rôle | Responsabilité | Agent |
|---|---|---|
| Modélisation 3D | Maillages, segmentation, isolation et superposition des structures, exports | [modelisateur-3d](../.claude/agents/modelisateur-3d.md) |
| Anatomie médicale et chirurgicale | Cahier des charges, rapports, insertions, trajets, plans de dissection, relecture du modèle | [anatomiste](../.claude/agents/anatomiste.md) |
| Recherche et documentation | Sources, mesures, licences, divergences | [documentaliste](../.claude/agents/documentaliste.md) |
| Coordination et contrôle qualité | Répartition, validations croisées, arbitrages, traçabilité | [coordinateur-qualite](../.claude/agents/coordinateur-qualite.md) |

## Exigences scientifiques

- Ne jamais préférer une approximation visuelle à une donnée vérifiée. L'esthétique ne prime jamais sur l'exactitude.
- Distinguer les données établies, extrapolées et incertaines.
- Documenter les simplifications.
- Ne pas fusionner silencieusement des données d'individus différents.
- Différencier les modèles individuels des modèles de référence.
- Signaler les variations anatomiques, avec leur fréquence si elle est documentée.
- Associer les décisions importantes à des références vérifiables.
- Ne jamais inventer une référence, une mesure ou une donnée manquante.
- Suivre la Terminologia Anatomica.

## Livrables d'un module

| Livrable | Fichier |
|---|---|
| Modèle 3D détaillé et éditable | `modele/*.blend` et exports GLB, OBJ, FBX, STL, USD |
| Structures nommées, hiérarchie, mesures, niveau de validation | `structures.json` |
| Rapports anatomiques | `rapports-anatomiques.md` |
| Bibliographie | `sources.json` |
| Registre des variations | `variations.json` |
| Rapport de contrôle qualité | `controle-qualite.md` |
| Incertitudes résiduelles | `incertitudes.json` |

## Règle fondamentale

L'objectif n'est pas de créer un modèle qui paraît réaliste, mais un modèle anatomiquement justifiable, scientifiquement documenté et reproductible.
