# Construction des ligaments

Les ligaments sont calculés sur les os du modèle. Aucun n'est segmenté sur les images.

1. `d_*.py` : insertions de chaque région, relevées sur des vues graduées (`vue.py`) d'après Gray, 1918. Pour le rachis et les côtes (`d_axe.py`), elles sont repérées par calcul sur chaque vertèbre.
2. `lig.py` : place les insertions, tend les fibres au plus court en les repoussant hors des os, puis ferme la surface. À gauche, une insertion est reportée depuis la droite par superposition de l'os en miroir.
3. `tout.py <dossier>` : construit les 718 pièces et liste les asymétries.
   Les ligaments ajoutés du genou et du poignet (`d_genou2.py`, `d_main2.py`) sont construits par `nouveaux.py`, avec les ménisques comme appuis (`menisques.py`), puis réunis aux autres par `fusion.py`.
4. `fiche.py <brut.pkl> <dépôt> <maillages.npz>` : noms, fiches, sources et incertitudes. `noms_ta2.py` donne le terme et le numéro officiels ; les scripts de construction gardent les noms de travail.
Les ligaments longitudinaux sont ensuite déplacés autour des disques par `disques_menisques/reconstruction/contourner_disques.py`.
5. `texture.py` dessine les textures de fibres (`textures/`), sans photo ni image d'un tiers. `aspect.py <maillages.npz> <sortie.npz>` retrouve la grille de chaque pièce (`det.py`), amincit ses bords et ses extrémités et pose les coordonnées de texture le long des fibres. Il sert aussi aux capsules, aux labrums, aux disques et au larynx.
6. `epouser.py <maillages.npz> <sortie.npz> [appuis.npz]` se lance entre `fiche.py` (ou les scripts des autres modules) et `aspect.py`. Il raccorde chaque extrémité à l'os : fibres rasantes prolongées sur la surface et amincies, fibres de face évasées, puis enfoncement d'environ 0,5 mm. `appuis.npz` contient les ménisques et cartilages qui reçoivent des ligaments.
7. `exporter.py` : Blender et exports.

Les scripts lisent les maillages osseux dans le fichier indiqué par la variable `MAILLAGES`. Il n'est pas versé dans le dépôt. Dépendances : numpy, scipy, Pillow ; bpy pour l'export.

`dimensions.csv` donne pour chaque pièce les os reliés, la longueur, la largeur, l'épaisseur choisie et l'écart aux os.
