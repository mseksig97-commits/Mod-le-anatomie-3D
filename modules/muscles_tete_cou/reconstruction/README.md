# Relevé des muscles de la tête et du cou

Suite de la méthode de `muscles_tronc`, dont ces scripts reprennent les outils.

1. `rec_tete.py` cale le crâne, la mandibule, l'os hyoïde et les vertèbres C1 à T2 sur les coupes ; résultats dans `reperes/rec_*.json`. Images réduites et sommes de contrôle : `coupes_reduites.sha256` des modules voisins. `vt.py` montre les coupes, les os calés et les contours.
2. `reperes/nuque.txt`, `cou.txt`, `temporal.txt`, `face.txt` : repères lus à l'œil, à droite (`_d`) et à gauche (`_s`).
3. `seg_c.py` cherche les limites de tous les muscles à la fois.
4. `trap.py` reprend le haut du trapèze ; `mailler_c.py` donne les ventres dans le repère du modèle, y compris les pièces rendues à `muscles_tronc_epaule` et `muscles_tronc`.
5. `tendons_c.py` construit les attaches, `lames_c.py` le platysma, le ventre frontal et les fascias, `fascias_tr2.py` les lames du trapèze.
6. `assembler_c.py` lisse, allège, nomme et mesure ; `rayons_c.py` cherche les points situés dans un os ; `vtc.py` donne les vues.
7. `fiche.py` écrit les fiches, `exporter.py` les exports. `chaine.sh` enchaîne les étapes 4 à 6.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`).

## Dernière étape : muscles unis à leurs tendons

Les ventres et les tendons obtenus ici ne sont plus les pièces finales. Ils sont réunis, prolongés jusqu’à l’os et reportés à gauche par les scripts communs aux cinq modules ([méthode et limites](../../muscles_membre_superieur/reconstruction/unites/README.md)).
