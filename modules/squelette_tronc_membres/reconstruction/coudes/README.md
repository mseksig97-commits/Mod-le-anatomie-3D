# Coudes

Reconstruction des deux coudes sur les cryosections de la femme du Visible Human (0,33 mm). *Courtesy of the U.S. National Library of Medicine.*

Les scripts sont ceux qui ont produit le modèle, conservés tels quels : chemins de travail en `/tmp`, exécution dans l'ordre des numéros. `seedc.py` contient les germes posés à la main ; `dxb.py` est appelé par l'étape 9.

1. **Acquisition.** 720 images `avf1400a` à `avf1639c`, recadrées autour de chaque coude. SHA-256 des recadrages : droite `85e904779eb16b606161d053fec9fa3856d11f2657fd20937ee91439390fb5d3`, gauche `775bbc860d3009d465a94b838c715d3c1a2edc0d30e8ff8fd3212d4dd37b5fbf`. Les coupes affichent la droite du sujet à gauche de l'image.
2. **Contours.** Ligne de partage des eaux à partir des germes, puis retouches (étapes 2 à 4).
3. **Recalage.** Chaque os est recalé seul, car le coude a pu bouger entre le scanner et la coupe. Paramètres dans `recalage_*.json` : rotation (vecteur, radians), translation (mm), centre (mm).
4. **Raccord.** Coupes au coude, scanner au-delà, passage progressif sur 10 mm. Hors du champ du scanner, coupes seules.
5. **Zones marquées.** Interpolation entre blocs d'images, lame osseuse du fond des fosses de l'humérus, bord latéral de l'ulna droite sur 20 mm.
