# Relevé des muscles, construction des tendons et des fascias

1. `tel.py` et `vol.py` chargent les coupes anatomiques (non versées dans le dépôt ; origine dans `sources.json`, sommes de contrôle des images réduites dans `reperes/coupes_reduites.sha256`).
2. `recal.py` cale chaque os sur les coupes ; résultats dans `reperes/rec_*.json`.
3. `reperes/epaule_bras_*.txt` : repères posés à la main dans chaque muscle. `seg.py` cherche les limites à droite ; `miroir.py` reporte les repères à gauche et `seg_g.py` y refait la recherche, avec corrections manuelles.
4. `mailler.py` donne les ventres dans le repère du modèle ; les coupes abîmées sont comblées depuis leurs voisines.
5. `tendons.py` construit les tendons, `fascias.py` les nappes.
6. `assembler.py` lisse, allège, nomme et mesure ; `controle.py` vérifie l'écart et les contacts avec l'os.
7. `fiche.py` écrit les fiches, `exporter.py` les exports ; `voir.py`, `ovl.py`, `vs.py` et `vues*.py` donnent les vues de contrôle.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`) et importent `vue.py` du module `ligaments`.
