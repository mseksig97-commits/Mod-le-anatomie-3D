# Relevé des muscles du tronc

Suite de la méthode de `muscles_tronc_epaule`, dont ces scripts reprennent les outils.

1. `rc.py` et `epi.py` recalent côtes et vertèbres sur les coupes ; résultats dans les `reperes/rec_*.json` de `muscles_tronc_epaule`. Images réduites et sommes de contrôle : `coupes_reduites.sha256` des modules voisins.
2. `reperes/paroi_dx.txt`, `paroi_sn.txt`, `diaphragme.txt`, `plancher.txt` : repères lus à l'œil, à droite et à gauche.
3. `seg_p.py` cherche les limites des muscles de la paroi et du dos, `diaph.py` construit le diaphragme, `levat.py` le plancher pelvien, `interc.py` les intercostaux.
4. `corr.py` retire la cage intercostale de l'oblique externe et corrige le grand dorsal et le grand pectoral.
5. `mailler_p.py` donne les ventres dans le repère du modèle, `tendons_p.py` le tendon du muscle droit, `fascias_p.py` les nappes.
6. `assembler_p.py` lisse, allège, nomme et mesure ; `rayons_p.py` cherche les points situés dans un os ; `lire.py`, `vue3.py` et `vtp.py` donnent les vues.
7. `fiche.py` écrit les fiches, `exporter.py` les exports.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`).

## Dernière étape : muscles unis à leurs tendons

Les ventres et les tendons obtenus ici ne sont plus les pièces finales. Ils sont réunis, prolongés jusqu’à l’os et reportés à gauche par les scripts communs aux cinq modules ([méthode et limites](../../muscles_membre_superieur/reconstruction/unites/README.md)).
