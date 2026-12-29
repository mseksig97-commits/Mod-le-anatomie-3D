# Dents ajoutées

La femme du Visible Human n'avait plus que sept dents. Les 21 autres viennent d'un **autre individu** : le scan `Integrity_L_006` de STS-Tooth ([Zenodo 10597292](https://zenodo.org/records/10597292), CC BY 4.0, Wang et al. 2025, [doi](https://doi.org/10.1038/s41597-024-04306-9)). Géométries modifiées.

1. `telecharger.py` : récupère le scan et son masque.
2. `separer_donneur.py` : sépare les 32 dents.
3. `mailler.py` : surface de chaque dent.
4. `placer.py` : pose sur les arcades. Réglages en tête du fichier.
5. `largeurs.py` et `finaliser.py` : mesures, noms et fusion.
6. `os_alveolaire.py`, `controle_racines.py` et `integrer_os.py` : os reconstitué autour des racines, contrôle, fusion.

Les fichiers du donneur n'indiquent pas la taille des voxels. L'article donne 640 x 640 pixels ramenés à 512 x 512 et des coupes de 0,25 à 0,3 mm. On a supposé des voxels d'origine de 0,25 mm dans les trois directions, donc 0,3125 mm dans le plan après réduction. Les largeurs obtenues dépassent la moyenne publiée des femmes de moins de deux écarts types, et l'arcade s'accorde à celle du sujet sans changement d'échelle.

Dans tous les formats, ces dents gardent la mention de leur source quand le format le permet.
