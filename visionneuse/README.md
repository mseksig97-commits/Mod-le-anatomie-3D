# Visionneuse

Page web qui affiche le squelette complet, ses ligaments, le larynx et les muscles des membres supérieurs et du haut du tronc en 3D, pièce par pièce. `preparer.py` allège les maillages et écrit `os.json` et `squelette.bin`, à servir à côté de `index.html`. Ces deux fichiers ne sont pas versés dans le dépôt. Les quatre images de `modules/ligaments/reconstruction/textures/` se servent au même endroit. `leger.py` allège les pièces fibreuses en gardant les lignes de leur grille. Près d'une insertion, la page fait passer la couleur du ligament à celle de l'os, selon la hauteur au-dessus de l'os calculée par `preparer.py`. Cet effet n'existe pas dans les fichiers exportés.

Les fibres des muscles et des tendons sont un dessin calculé par la page : des stries tendues vers l'insertion, sans valeur anatomique. Le rouge passe au nacré selon la distance au tendon. Un fascia s'affiche comme une seule nappe translucide.

Quand un os est isolé, la page liste ses reliefs, pose un numéro sur chacun et colore celui qu'on choisit. Les données viennent de `reliefs/reliefs.json`, à servir à côté de `index.html` ([méthode et limites](reliefs/README.md)).
