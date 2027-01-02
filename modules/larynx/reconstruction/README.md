# Construction du larynx

1. `tel.py` télécharge les cryosections ; `ct.py` et `ct_h.py` rééchantillonnent le scanner.
2. `contours.py` contient les contours tracés à la main ; `masque.py` les transforme en volumes et lisse les lames minces d'une coupe à l'autre.
3. `recal.py` place le larynx d'un bloc sur le scanner ; `rh.py` et `voir.py` superposent le résultat aux images.
4. `os_lx.py` produit les surfaces dans le repère du modèle, avec l'os hyoïde et les cartilages triticés relevés sur le scanner ; `lisse_lx.py` puis `lisser_lx.py` les allègent et les lissent.
5. `lig_lx.py` construit les ligaments et membranes ; `verif_lig.py` les superpose aux coupes ; `mesures.py` donne les dimensions.
6. `fiche.py` écrit les fiches, `exporter.py` les exports, `rendu_lx.py` les vues.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`) et importent des fonctions du module `ligaments` (`lig.py`, `vue.py`). Images et maillages détaillés ne sont pas versés dans le dépôt.
