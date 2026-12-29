# Surépaisseurs près des articulations

**Erreur du modèle précédent.** Le comblement des corticales minces avait rempli des zones qui ne sont pas de l'os. Elle a été découverte le 29 décembre 2026 en plaçant les ménisques.

| Zone | Excès |
|---|---|
| Condyles du fémur et plateaux du tibia | 1 à 5 mm |
| Diaphyses des tibias, crêtes inexistantes | 3 à 4 mm |
| Fosse acétabulaire, sinus du tarse | comblés à tort |

**Correction** (`retablir.py`) : le solide osseux est le scanner au-dessus de 140 UH, cavités comblées et os voisin exclu ; le cartilage est vers 80 UH. Seuls les sommets à plus de 0,4 mm au dehors sont ramenés au bord. Les deux talus ont été remaillés (`talus.py`). Déplacement maximal : 5 mm, et 8,8 mm sur le calcanéus gauche.

| Os | Volume avant, droite / gauche | Après |
|---|---|---|
| Tibia | 284,9 / 284,4 cm³ | 278,1 / 275,9 |
| Fémur | 488,1 / 480,1 cm³ | 482,2 / 472,7 |
| Os coxal | 342,7 / 345,1 cm³ | 340,6 / 343,8 |
| Talus | 38,2 / 37,0 cm³ | 37,6 / 37,8 |
| Calcanéus | 70,2 / 69,5 cm³ | 70,1 / 68,4 |

Aussi retouchés, de 0,2 cm³ au plus sauf l'humérus proximal (0,4) : fibula, patella, os naviculaire.

**Contrôle indépendant** : sur les cryosections du même sujet, l'écart médian avec le modèle corrigé est de 0,1 mm au fémur et de 0,1 à 0,2 mm au tibia.

**Non contrôlés de cette façon** : os cuboïde, sacrum, ulna, radius, clavicules, sternum et les autres petits os.

**Nodule du fémur gauche** : `nodule_femur.py` sépare du condyle latéral un nodule dense de 3 mm, soudé à tort.

`corr.py`, `tous.py`, `tous2.py` appliquent la correction, `os_nouveaux.py` remplace les os, `cx.py` et `cx3.py` superposent les contours au scanner, `longueurs.py` compare avant et après.
