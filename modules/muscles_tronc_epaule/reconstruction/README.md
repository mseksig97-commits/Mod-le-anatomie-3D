# Relevé des muscles du tronc, construction des tendons et des fascias

Suite de la méthode du module `muscles_membre_superieur`, dont ces scripts importent `ovl.py`, `seg.py`, `miroir.py`, `mailler.py`, `tendons.py`, `fascias.py`, `assembler_av.py` et `tendons_ma.py`.

1. `vtr.py` charge les coupes 1001 à 1760 (non versées ; origine dans `sources.json`, sommes de contrôle des images réduites dans `reperes/coupes_reduites.sha256`).
2. `recal_grp.py` cale un groupe d'os d'un bloc, puis os par os ; résultats dans `reperes/rec_*.json`. `ovt.py` montre les os calés sur les coupes. Pour le sacrum et les os coxaux, une copie des scripts lit les coupes 1690 à 1889.
3. `reperes/tronc_dx.txt` : repères lus à l'œil, y compris ceux des muscles voisins (`!`). `seg_tr.py` cherche les limites à droite, `miroir.py` reporte à gauche, `reperes/tronc_sn.txt` corrige, `seg_trg.py` refait la recherche à gauche.
4. `net_tr.py` borne chaque muscle autour de ses repères et de la ligne médiane, et comble les coupes 1488 à 1499, abîmées. `ovl_w.py` montre les contours.
5. `mailler_tr.py` donne les ventres dans le repère du modèle.
6. `tendons_tr.py` construit les tendons, `fascias_tr.py` les nappes.
7. `assembler_tr.py` lisse, allège, nomme et mesure ; `rayons_tr.py` cherche les points situés dans un os ; `vtm.py` donne les vues.
8. `fiche.py` écrit les fiches, `exporter.py` les exports.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`).

## Dernière étape : muscles unis à leurs tendons

Les ventres et les tendons obtenus ici ne sont plus les pièces finales. Ils sont réunis, prolongés jusqu’à l’os et reportés à gauche par les scripts communs aux cinq modules ([méthode et limites](../../muscles_membre_superieur/reconstruction/unites/README.md)).
