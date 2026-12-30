# Relevé des muscles, construction des tendons et des fascias

1. `tel.py` et `vol.py` chargent les coupes anatomiques (non versées dans le dépôt ; origine dans `sources.json`, sommes de contrôle des images réduites dans `reperes/coupes_reduites.sha256`).
2. `recal.py` cale chaque os sur les coupes ; résultats dans `reperes/rec_*.json`.
3. `reperes/epaule_bras_*.txt` : repères posés à la main dans chaque muscle. `seg.py` cherche les limites à droite ; `miroir.py` reporte les repères à gauche et `seg_g.py` y refait la recherche, avec corrections manuelles.
4. `mailler.py` donne les ventres dans le repère du modèle ; les coupes abîmées sont comblées depuis leurs voisines.
5. `tendons.py` construit les tendons, `fascias.py` les nappes.
6. `assembler.py` lisse, allège, nomme et mesure ; `controle.py` vérifie l'écart et les contacts avec l'os.
7. Avant-bras et main : `reperes/avantbras_*.txt` et `reperes/main_*.txt` ; `recal_main.py` et `repli.py` calent les os de la main, `vote.py` régularise les limites, `mailler_av.py` et `mailler_ma.py` donnent les ventres, `tendons_ma.py` les tendons, `fascias_av.py` les nappes, `assembler_av.py` l'ensemble de 228 pièces. `controle_av.py` compte les morceaux ; `rayons.py` cherche les points situés dans un os.
8. `fiche.py` écrit les fiches, `exporter.py` les exports ; `voir.py`, `ovl.py`, `vs.py`, `vam.py`, `zoom.py` et `vues*.py` donnent les vues de contrôle.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`) et importent `vue.py` du module `ligaments`.

## Dernière étape : muscles unis à leurs tendons

Les ventres et les tendons obtenus ici ne sont plus les pièces finales. Ils sont réunis, prolongés jusqu’à l’os et reportés à gauche par les scripts communs aux cinq modules ([méthode et limites](unites/README.md)).
