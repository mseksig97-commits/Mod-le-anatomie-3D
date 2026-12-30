# Relevé des muscles du membre inférieur, construction des tendons et des fascias

Suite de la méthode des modules `muscles_membre_superieur` et `muscles_tronc_epaule`, dont ces scripts importent `seg.py`, `mailler_tr.py`, `tendons.py`, `fascias.py`, `assembler_av.py` et `ovl_w.py`.

1. `vj.py` et `vj2.py` chargent les coupes 1480 à 2730 (non versées ; origine dans `sources.json`, sommes de contrôle des images réduites dans `reperes/coupes_reduites.sha256`). Les coupes 2100 et 2329 manquent à la source ; 1976 à 1981 et 2328 à 2332 sont remplacées par un mélange des coupes voisines.
2. `recal_grp.py` cale les os, `pied.py` ceux du pied ; résultats dans `reperes/rec_*.json`.
3. `reperes/cuisse_*.txt`, `jambe_dx.txt`, `pied_*.txt` : repères lus à l'œil avec `lire.py`, y compris ceux des structures voisines (`!`). `seg_j.py` cherche les limites à droite, `mir_j.py` reporte à gauche, `seg_jg.py` refait la recherche à gauche avec les corrections.
4. `net_j.py` borne chaque muscle autour de ses repères.
5. `mailler_mi.py` donne les ventres dans le repère du modèle, et interpole la forme entre les coupes 1970 et 1988, puis 2320 et 2342.
6. `tendons_mi.py` construit les tendons de la hanche, de la cuisse et du genou ; `tendons_pi.py` ceux de la jambe et du pied, sur les trajets lus à droite ; `fascias_mi.py` les nappes.
7. `assembler_mi.py` lisse, allège, nomme et mesure ; `rayons_mi.py` cherche les points situés dans un os ; `vtj.py` donne les vues.
8. `fiche.py` écrit les fiches, `exporter.py` les exports.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`).

## Dernière étape : muscles unis à leurs tendons

Les ventres et les tendons obtenus ici ne sont plus les pièces finales. Ils sont réunis, prolongés jusqu’à l’os et reportés à gauche par les scripts communs aux cinq modules ([méthode et limites](../../muscles_membre_superieur/reconstruction/unites/README.md)).
