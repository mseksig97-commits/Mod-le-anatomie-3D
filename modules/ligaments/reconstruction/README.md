# Construction des ligaments

Les ligaments sont calculés sur les os du modèle. Aucun n'est segmenté sur les images.

1. `d_*.py` : insertions de chaque région, relevées sur des vues graduées (`vue.py`) d'après Gray, 1918. Pour le rachis et les côtes (`d_axe.py`), elles sont repérées par calcul sur chaque vertèbre.
2. `lig.py` : place les insertions, tend les fibres au plus court en les repoussant hors des os, puis ferme la surface. À gauche, une insertion est reportée depuis la droite par superposition de l'os en miroir.
3. `tout.py <dossier>` : construit les 718 pièces et liste les asymétries.
   Les ligaments ajoutés du genou et du poignet (`d_genou2.py`, `d_main2.py`) sont construits par `nouveaux.py`, avec les ménisques comme appuis (`menisques.py`), puis réunis aux autres par `fusion.py`.
4. `fiche.py <brut.pkl> <dépôt> <maillages.npz>` : noms, fiches, sources et incertitudes. `noms_ta2.py` donne le terme et le numéro officiels ; les scripts de construction gardent les noms de travail.
Les ligaments longitudinaux sont ensuite déplacés autour des disques par `disques_menisques/reconstruction/contourner_disques.py`.
5. `exporter.py` : Blender et exports.

Les scripts lisent les maillages osseux dans le fichier indiqué par la variable `MAILLAGES`. Il n'est pas versé dans le dépôt. Dépendances : numpy, scipy, Pillow ; bpy pour l'export.

`dimensions.csv` donne pour chaque pièce les os reliés, la longueur, la largeur, l'épaisseur choisie et l'écart aux os.
