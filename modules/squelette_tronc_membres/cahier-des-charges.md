# Cahier des charges : squelette du tronc et des membres

Ébauche du 28 décembre 2026, non relue. Demande de Martin : ajouter au thorax la fin de la colonne vertébrale, le bassin et les membres ; le crâne viendra plus tard.

## Périmètre

149 pièces séparées, dans le même repère que `thorax_squelette` :

- **Rachis** : 7 vertèbres cervicales, 6 lombales chez ce sujet, sacrum, coccyx.
- **Bassin** : 2 os coxaux.
- **Membres supérieurs** : scapulas, clavicules, humérus, radius, ulnas, os du carpe, métacarpiens, phalanges, 5 sésamoïdes.
- **Membres inférieurs** : fémurs, patellas, tibias, fibulas, os du tarse, métatarsiens, phalanges, 4 sésamoïdes.

Exclus : crâne, mandibule et os hyoïde ; thorax (module voisin) ; cartilages, disques, ligaments et muscles.

## Sujet

Modèle **individuel** : femme du Visible Human, scanner post mortem, coupes `c_vf1101` à `c_vf2734`. Les mains reposent sur le bassin et les coudes sont fléchis : la posture n'est pas la position anatomique de référence.

## Tolérances proposées

Celles du module `thorax_squelette`. Ce sont des propositions de projet, pas des valeurs publiées.

## Critères d'acceptation

- Pièces nommées, du bon côté et dans le bon ordre.
- Coudes complétés à partir des cryosections du même sujet, zones interpolées marquées.
- Toute mesure hors de la dispersion publiée est expliquée.
- Aucune incertitude bloquante ouverte.
