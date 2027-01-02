# Construction des disques et des ménisques

**Ménisques** : `tel.py` télécharge les cryosections des genoux ; `vol.py` et `rad.py` en tirent des sections radiaires ; `profils.py` contient les contours tracés à la main, `cornes.py` ceux des cornes antérieures, relevés sur les coupes axiales (`axial.py`, `zoom.py`) ; `recal.py` recale fémur et tibia sur les coupes et `verif.py` mesure l'écart ; `meniscus.py` construit les surfaces ; `vue.py` et `axv.py` les superposent aux coupes ; `perimetre.py` mesure le bord externe.

**Disques** : `disques.py` repère les deux plateaux, prend l'espace entre eux et le limite à leur contour commun ; `dv.py` superpose le résultat au scanner.

**Disques articulaires et disque interpubien** : `disques_art.py` repère les surfaces qui se font face (`facettes.py`), tend le disque dans l'espace libre et trace les coupes de contrôle (`coupes.py`) ; `fiche_art.py` ajoute les fiches, sources et incertitudes.

**Assemblage** : `pousser.py` écarte les ménisques des os ; `contourner_disques.py` fait passer les ligaments longitudinaux autour des disques ; `controle.py` mesure les recouvrements ; `fiche.py` écrit les fiches ; `exporter.py` produit les exports ; `rendu.py` les vues.

Les scripts gardent les chemins de travail de l'auteur (`/tmp/...`) et importent des fonctions du module `ligaments` (`d_axe.py`) et de `squelette_tronc_membres/reconstruction/surepaisseurs` (`retablir.py`). Images et maillages détaillés ne sont pas versés dans le dépôt.
