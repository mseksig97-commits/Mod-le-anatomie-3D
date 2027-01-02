# Construction des capsules et des labrums

1. Les hanches sont d'abord corrigées ([`hanches/`](../../squelette_tronc_membres/reconstruction/hanches/)).
2. `capsules.py` cherche les rebords articulaires, construit les labrums, place les insertions et tend les capsules autour des os.
3. `recal.py` place les os sur les cryosections ; `sup.py` y superpose les pièces ; `vcap.py` donne des vues graduées.
4. `mes.py` mesure les volumes partagés avec les os, `lg_h.py` ceux partagés avec les ligaments.
5. `fiche.py` écrit les fiches avec `sources_mesures.json`, `exporter.py` les exports, `rendu_cp.py` et `planches.py` les vues.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`) et importent des fonctions du module `ligaments` (`lig.py`, `vue.py`). Images et maillages détaillés ne sont pas versés dans le dépôt.
