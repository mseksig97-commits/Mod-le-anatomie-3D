# Correction des hanches

**Erreur des modèles précédents**, trouvée le 29 décembre 2026 en construisant les capsules. La surface articulaire de l'acétabulum était trop épaisse, jusqu'à environ 3 mm, et en escalier, comme la tête du fémur. À gauche, le rebord antérieur de l'acétabulum était attribué au fémur.

![Avant et après](../../modele/hanches.jpg)

**Correction** : `hanche.py` et `hanche2.py` suivent la vallée de densité de l'interligne sur le scanner, rayon par rayon depuis le centre de la tête, puis séparent de nouveau les deux os. `alleger.py` allège les maillages, `cx.py` superpose les contours au scanner, `integrer.py` remplace les quatre pièces.

| Os | Volume avant | Après | Déplacement, 95e centile / maximum |
|---|---|---|---|
| Fémur droit | 482,2 cm³ | 482,3 | 0,5 / 2,5 mm |
| Fémur gauche | 472,7 cm³ | 471,8 | 0,5 / 5,4 mm |
| Os coxal droit | 340,6 cm³ | 337,7 | 0,6 / 3,9 mm |
| Os coxal gauche | 343,8 cm³ | 340,9 | 0,6 / 7,7 mm |

**Contrôle** : interligne médian de 3,6 mm à droite et 3,5 mm à gauche ; rayon des têtes de 23,4 et 23,5 mm. Les contours suivent le scanner et, de façon indépendante, les cryosections. Contrôle visuel, non chiffré.

**Reste** : une petite crête d'environ 1 mm sur l'avant de la tête gauche. Les ligaments de la hanche n'ont pas été reconstruits ; leur part dans l'os reste de 15 % au plus, pour le ligament transverse de l'acétabulum droit.
