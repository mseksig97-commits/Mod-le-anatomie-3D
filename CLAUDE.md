# Consignes pour tout travail dans ce dépôt

- Écrire en français. Noms de structures en latin selon la Terminologia Anatomica (TA2), avec le terme français.
- Lire `docs/charte.md`, `docs/processus.md` et `docs/regles-de-donnees.md` avant de toucher à un module.
- Ne jamais inventer une référence, une mesure, une fréquence de variation, un DOI, un PMID ou un identifiant TA2. Une donnée introuvable s'écrit `null` et devient une entrée de `incertitudes.json`.
- N'enregistrer une source qu'après l'avoir ouverte. Indiquer dans `lecture` si le texte intégral ou seulement le résumé a été lu.
- Ne pas mélanger des individus sans le déclarer dans `module.json` (`type_modele: composite`).
- Ne pas importer de géométrie dont la licence n'est pas vérifiée. Le dépôt est public : tout fichier poussé est redistribué.
- Ne pas committer de DICOM ni de volumes bruts. Consigner leur origine, leur version et leur somme de contrôle.
- Un agent ne peut pas attribuer le niveau V4, réservé à un expert humain nommé.
- Avant tout commit : `python3 outils/verifier_module.py modules/*/` et `python3 -m unittest discover tests`.
