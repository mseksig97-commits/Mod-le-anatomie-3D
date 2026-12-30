# Visionneuse

Page web qui affiche le squelette complet, ses ligaments, le larynx et les muscles de tout le corps en 3D, pièce par pièce. `preparer.py` allège les maillages et écrit `os.json` et les données en morceaux de 20 Mo (`squelette-1.bin`, `squelette-2.bin`), à servir à côté de `index.html`. Ces fichiers ne sont pas versés dans le dépôt. Les quatre images de `modules/ligaments/reconstruction/textures/` se servent au même endroit. `leger.py` allège les pièces fibreuses en gardant les lignes de leur grille. Près d'une insertion, la page fait passer la couleur du ligament à celle de l'os, selon la hauteur au-dessus de l'os calculée par `preparer.py`. Cet effet n'existe pas dans les fichiers exportés.

Chaque muscle est servi avec ses tendons. `preparer.py` joint à chaque point sa teinte (chair ou tendon) et la fibre à laquelle il appartient, calculées par `unites/`. La page en tire les stries, le passage du rouge au nacré et une membrane claire, plus dense de profil, que le bouton « Membrane des muscles » retire. Ce sont des effets d'affichage, sans valeur anatomique propre. Un fascia s'affiche comme une seule nappe translucide.

Quand un os est isolé, la page liste ses reliefs, pose un numéro sur chacun et colore celui qu'on choisit. Les données viennent de `reliefs/reliefs.json`, à servir à côté de `index.html` ([méthode et limites](reliefs/README.md)).

Quand un muscle est isolé, la page montre sa fiche (`fiches.json`, écrit par `fiches_standard.py`) et, pour quatre muscles, ses parties (`portions.json`, écrit par `preparer.py`). Dans la partie acromiale du deltoïde, les stries sont obliques entre quatre bandes : leur place et leur angle sont choisis.
