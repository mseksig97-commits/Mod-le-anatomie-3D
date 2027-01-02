# Construction des capsules des petites articulations

1. `petites.py` cherche les surfaces en regard, trace leurs pourtours et tend les capsules avec les fonctions de `capsules.py` (module `capsules_labrums`). La mâchoire est placée à la main dans `atm`.
2. `mes.py` mesure les volumes partagés avec les os ; `vp.py` donne des vues graduées.
3. `alleger.py` réduit les maillages, `fiche.py` écrit les fiches, `exporter.py` les exports, `rendu.py` et `planches.py` les vues.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`) et importent `lig.py` et `vue.py` du module `ligaments`. Les maillages détaillés ne sont pas versés dans le dépôt.
