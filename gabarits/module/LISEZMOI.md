# Remplir un module

Les listes JSON sont vides au départ. Forme attendue d'une entrée (les valeurs entre chevrons sont à remplacer) :

## `module.json`, liste `individus`
```json
{"id": "<sujet>", "sexe": null, "age": null, "source": "<id de source>"}
```

## `sources.json`
```json
{
  "id": "<auteur_annee>",
  "reference": "<référence complète>",
  "acces": "<https://…>",
  "doi": null,
  "pmid": null,
  "lecture": "texte-integral | resume | page",
  "fiabilite": "elevee | moyenne | faible",
  "structures_concernees": ["<structure>"],
  "donnees_exploitables": "<…>",
  "limites": "<…>",
  "licence": "<…>",
  "reutilisation": "libre | attribution | partage-identique | non-commercial | interdite | a-verifier",
  "cohorte": null
}
```
Donner la même valeur de `cohorte` aux sources qui reposent sur les mêmes sujets : elles compteront pour une seule.

## `structures.json`
```json
{
  "id": "<latin_simplifie_dx>",
  "terme_latin": "<TA2>",
  "terme_francais": "<…>",
  "ta2_id": null,
  "hors_ta2": null,
  "parent": null,
  "statut": "etabli | extrapole | incertain",
  "justification": null,
  "sources": ["<id de source>"],
  "simplifications": [],
  "mesures": [
    {"nom": "<…>", "valeur": 0, "unite": "mm", "dispersion": null, "effectif": null,
     "statut": "etabli | extrapole | incertain", "sources": ["<id>"], "justification": null, "valeur_modele": null}
  ],
  "geometrie": {"source": "<id>", "individu": "<sujet>", "methode": "<…>"},
  "validation": "V0",
  "relectures": [
    {"role": "anatomiste | coordinateur-qualite | expert-humain", "date": "AAAA-MM-JJ", "nom": null, "qualite": null}
  ]
}
```
`geometrie` vaut `null` tant que la structure n'est pas modélisée. Une structure qui sert seulement de regroupement a `"groupe": true` et ne demande ni statut, ni source, ni géométrie, mais peut porter des mesures d'ensemble.

## `variations.json`
```json
{"id": "<…>", "structures": ["<id>"], "description": "<…>", "frequence": null, "population": null, "sources": ["<id>"]}
```
`frequence` est un texte (« 12 %, n = 200 ») ou `null` si elle n'est pas documentée.

## `incertitudes.json`
```json
{"id": "<…>", "structures": ["<id>"], "description": "<…>", "impact": "<…>", "bloquante": true, "etat": "ouverte | levee", "resolution": null}
```
