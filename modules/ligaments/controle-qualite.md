# Rapport de contrôle qualité

> **Modèle symétrisé le 31 décembre 2026.** Les mesures et contrôles datés d'avant portent sur le modèle d'avant : asymétrique, à six vertèbres lombales, coudes fléchis. Méthode, contrôles et limites : [squelette symétrique](../squelette_tronc_membres/reconstruction/symetrie/README.md). Le modèle ne décrit plus l'anatomie du sujet.

## Vérification multidirectionnelle

Vues graduées de chaque région, à droite puis à gauche, le 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

## Comparaison aux références

| Mesure | Modèle, droite / gauche | Référence | Source |
|---|---|---|---|
| Ligament croisé antérieur, longueur | 34,4 / 36,0 mm | 32,5 ± 4,33 | saxena_2012 |
| Ligament croisé antérieur, largeur | 8,1 / 7,7 mm | 9,38 ± 1,58 | saxena_2012 |
| Ligament collatéral tibial, longueur | 104,0 / 103,2 mm | 94,8 (8 genoux) | laprade_2007 |
| Ligament transverse du genou, longueur | 23,5 / 21,2 mm | 34,18 ± 4,34 à droite, 34,78 ± 4,89 à gauche (femmes) | tchekryguin_2025 |
| Ligament méniscotibial latéral, largeur | 11,3 / 11,2 mm | 12,8 ± 3,9 | aman_2019 |
| Ligament talofibulaire antérieur, longueur | 17,4 / 17,4 mm | 12 à 24,8 (16 études) | matsui_2017 |
| Ligament calcanéofibulaire, longueur | 26,6 / 26,2 mm | 18,5 à 35,8 ; 31,8 en moyenne | matsui_2017 ; kitsoulis_2011 |
| Ligament bifurqué, partie calcanéonaviculaire, longueur | 19,1 / 20,0 mm | 22,7 ± 4,12 | kafka_2019 |
| Ligament bifurqué, partie calcanéocuboïdienne, longueur | 16,0 / 14,5 mm | 10,9 ± 2,53 | kafka_2019 |
| Ligament coracoacromial, longueur | 26,0 / 36,3 mm | 34,94 ± 4,59 (bord latéral) | demir_2019 |
| Ligament patellaire, longueur | 56,7 / 55,3 mm | environ 80 | gray_1918 |

Hors dispersion : la partie calcanéocuboïdienne du ligament bifurqué (+1,4 à +2 écarts types) le ligament coracoacromial droit (-1,9 écart type) et le ligament transverse du genou (-2,5 à -2,8 écarts types). Le trajet de ce dernier suit une bande visible sur les coupes axiales ; sa partie accolée aux ménisques n'est pas représentée. Le ligament patellaire est plus court que la valeur de Gray, sans explication établie. Les références portent sur d'autres personnes ; elles ont été lues en résumé, sauf celle du ligament transverse. **Les autres ligaments n'ont pas été comparés à une mesure publiée.**

## Contrôle géométrique

- 772 pièces, maillages fermés.
- 757 pièces respectent la tolérance avec les os ; 15 exceptions, déclarées dans `incertitudes.json` (`dans_l_os`). Le détail est dans [`dimensions.csv`](reconstruction/dimensions.csv).
- Croisements entre ligaments : contrôlés seulement pour les 54 pièces ajoutées au genou et au poignet. Le ligament méniscofémoral postérieur mord encore sur le croisé postérieur (14 mm³ à droite, 39 à gauche), et les ligaments patellaires médiaux se confondent en partie avec le rétinaculum.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Doigts et orteils gauches | Plaques palmaires et plantaires posées sur la face dorsale | Repère gauche mis en miroir | Corrigé |
| Ligament longitudinal postérieur | S'enfonçait dans les disques et quittait le corps de L6 | Trajet refait sur l'enveloppe des corps | Corrigé |
| Ligament longitudinal antérieur | Percé par les ostéophytes entre L2 et L3 | Enveloppe étendue aux ostéophytes | Corrigé |
| Ligament sphénomandibulaire | Rejoignait la branche gauche de la mandibule | Insertion replacée près de la lingula droite | Corrigé |
| 64 ligaments, surtout du genou et de l'arrière-pied | Construits sur des os trop épais | Reconstruits sur les os corrigés (écart de 0,2 à 5,4 mm) | Corrigé |
| Ligaments longitudinaux | Traversaient les disques, jusqu'à 5 mm en L6-S1 | Passent devant et derrière les disques | Corrigé ; reste 1,8 mm au plus, localement |
| Ligament collatéral tibial | Traversait le plan profond et le ligament méniscotibial | Partie superficielle refaite, en dehors du plan profond | Corrigé |
| Ligament transverse du genou | Passait derrière la corne antérieure du ménisque médial, alors incomplète | Refait entre les deux cornes antérieures | Corrigé |
| Fémur gauche | Un nodule voisin de 3 mm était soudé au condyle latéral | Nodule séparé | Corrigé |
| Hallux gauche | Plaque plantaire interphalangienne en travers | Report du relevé de droite | Corrigé |

## Aspect et largeurs, 29 décembre 2026

![Avant et après](modele/aspect.jpg)

- Treize ligaments élargis pour couvrir la ligne d'insertion décrite : sacro-iliaques antérieurs (51 mm au lieu de 36), iliofémoraux, pubofémoraux, ischiofémoraux, iliolombaux, et le longitudinal antérieur (26 mm en médiane au lieu de 20). **Ces largeurs sont choisies**, sans mesure publiée lue. Les autres ligaments gardent leur largeur.
- Le ligament longitudinal antérieur ne pénètre aucun disque de plus de 0,3 mm. L'axe du pubofémoral droit entre de 0,3 mm dans l'os à un endroit.
- Bords et extrémités amincis sur toutes les pièces : le tracé et les insertions ne changent pas.
- Les fibres visibles sont une texture dessinée, sans valeur anatomique.

## Maillages et exports

- OBJ, FBX, USD, GLB : rouverts, 772 pièces. STL : 772 fichiers écrits, non rouverts pour cette version.
- Version allégée : 95 % des points à 0,22 mm ou moins de l'original ; maximum 0,24 mm.

## Nomenclature

Termes latins comparés un à un au PDF officiel de la TA2 : 754 pièces ont un numéro, 18 n'ont pas de terme propre. Les noms de travail qui différaient ont été corrigés, y compris dans les identifiants.

## Raccord des insertions

Le 30 décembre 2026, les extrémités ont été refaites pour épouser l'os et s'y enfoncer (`ligaments/reconstruction/epouser.py`). Mesure sur 757 pièces reliées à l'os (1 514 extrémités) : avant, le bord superficiel de l'extrémité dépassait l'os de 0,66 mm (médiane) et formait une marche. Après, il est sous la surface (médiane 0,39 mm) ; 6 extrémités dépassent encore l'os de plus de 0,2 mm, au plus 0,7 mm. À plus de 14 mm des extrémités, le trajet change de 0,6 mm au plus. Les extrémités posées sur un ménisque ou sur une capsule, et le bord libre du ligament nuchal, ne sont pas comptés. Surfaces toutes fermées. Exports refaits et rouverts (OBJ, FBX, USD, GLB). C'est un choix de forme, pas une donnée anatomique.

## Conclusion

Niveau **V2** pour les 772 pièces, toutes « extrapolées ». Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
