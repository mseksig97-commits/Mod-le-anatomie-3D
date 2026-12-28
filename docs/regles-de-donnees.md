# Règles de données

## Statut de preuve

| Statut | Condition |
|---|---|
| `etabli` | Au moins deux sources indépendantes concordantes. Deux publications issues de la même cohorte comptent pour une. |
| `extrapole` | Déduit d'une source ou d'une structure voisine ; la justification est obligatoire |
| `incertain` | Source unique non confirmée, sources divergentes ou donnée absente ; une incertitude doit être ouverte |

## Niveau de validation d'une structure

| Niveau | Signification |
|---|---|
| `V0` | Ébauche |
| `V1` | Documentée : sources rattachées |
| `V2` | Modélisée : objet 3D présent, origine de la géométrie et individu déclarés |
| `V3` | Relue par l'anatomiste et le coordinateur, sans incertitude bloquante ouverte |
| `V4` | Validée par un expert humain nommé, avec sa qualité et la date |

Ces niveaux et la règle des deux sources sont des conventions de ce projet, pas une norme publiée.

## Type de modèle

- `individuel` : un seul sujet, avec ses particularités.
- `reference` : construit pour représenter une population ; la population et la méthode sont décrites.
- `composite` : géométries de plusieurs sujets ; le recalage est décrit et chaque structure indique son individu.

## Nommage

- Identifiant de structure : latin TA2 simplifié en minuscules avec tirets bas, suivi de `_dx` (droit) ou `_sn` (gauche) si la structure est paire. Exemple : `os_scaphoideum_dx`.
- L'objet 3D porte exactement cet identifiant.
- `ta2_id` contient le numéro de la [TA2](https://libraries.dal.ca/Fipat/ta2.html). Pour une structure absente de la TA2, il vaut `null` et `hors_ta2` explique pourquoi.
- Les termes français ne figurent pas dans la TA2 officielle : ils sont donnés pour l'usage et n'ont pas valeur normative.

## Unités et repère

- Source éditable : millimètres, repère patient LPS (+X vers la gauche du sujet, +Y vers l'arrière, +Z vers le haut), celui de DICOM.
- glTF/GLB impose le mètre et l'axe Y vers le haut : la conversion se fait à l'export.
- Le STL ne transporte ni unité, ni nom d'objet, ni hiérarchie : exporter un fichier par structure, en millimètres.

## Licences

Le champ `reutilisation` d'une source décide de ce qu'on peut faire de sa géométrie :

| Valeur | Géométrie importable |
|---|---|
| `libre`, `attribution` | Oui |
| `partage-identique` | Oui, mais le modèle dérivé doit garder la même licence |
| `non-commercial` | Oui seulement si `module.json` déclare `usage_commercial: false` |
| `interdite`, `a-verifier` | Non |

Une source non importable peut être citée pour ses mesures. Ne pas décalquer les planches d'un atlas protégé.
