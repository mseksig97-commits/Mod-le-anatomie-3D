# Reconstruction du crâne

Sujet : femme du Visible Human, scanner post mortem de la tête, coupes `c_vf1001` à `c_vf1209` (0,49 mm dans le plan, 1 mm entre les coupes). *Courtesy of the U.S. National Library of Medicine.*

Les scripts sont ceux qui ont produit le modèle. Ils lisent et écrivent dans le dossier courant ; quelques chemins de travail en `/tmp` vers les autres modules restent à adapter.

1. `acquisition.py` : télécharge et assemble les coupes.
2. `surfaces.py` : cartes de la surface pour lire les sutures. Le volume est d'abord rééchantillonné à 0,49 mm dans les trois directions.
3. `prolonger.py` : ajoute le bas du volume (menton, os hyoïde) depuis la série du corps.
4. `separer.py` : sépare les os. Mandibule, vertèbres et os hyoïde par les interlignes ; os du crâne par des limites placées à la main, chacune avec son statut (`visible`, `partiel`, `extrapole`, `convention`).
5. `dents.py` : contours des 7 dents du sujet. Les 21 dents ajoutées sont décrites dans [`dents_ajoutees/`](dents_ajoutees/).
6. `assembler.py` et `lissage.py` : surfaces, seuil à mi-hauteur locale, paroi des sinus complétée.
7. `mesurer.py` : points craniométriques et mesures.
8. `atlas.py` : atlas et axis du module `squelette_tronc_membres`, refaits sur ce scanner plus fin.
9. `exporter.py` : Blender et exports.

Le fichier Blender détaillé (82 Mo) n'est pas versé dans le dépôt.

**Lissage final.** Voir [`lissage/`](../../squelette_tronc_membres/reconstruction/lissage/).
