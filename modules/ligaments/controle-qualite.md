# Rapport de contrôle qualité

## Vérification multidirectionnelle

Vues graduées de chaque région, à droite puis à gauche, le 29 décembre 2026, par l'auteur du modèle seulement. **Aucune relecture par un anatomiste.**

## Comparaison aux références

| Mesure | Modèle, droite / gauche | Référence | Source |
|---|---|---|---|
| Ligament croisé antérieur, longueur | 34,4 / 36,0 mm | 32,5 ± 4,33 | saxena_2012 |
| Ligament croisé antérieur, largeur | 8,1 / 7,7 mm | 9,38 ± 1,58 | saxena_2012 |
| Ligament collatéral tibial, longueur | 100,2 / 99,6 mm | 94,8 (8 genoux) | laprade_2007 |
| Ligament talofibulaire antérieur, longueur | 17,4 / 17,4 mm | 12 à 24,8 (16 études) | matsui_2017 |
| Ligament calcanéofibulaire, longueur | 26,6 / 26,2 mm | 18,5 à 35,8 ; 31,8 en moyenne | matsui_2017 ; kitsoulis_2011 |
| Ligament bifurqué, partie calcanéonaviculaire, longueur | 19,1 / 20,0 mm | 22,7 ± 4,12 | kafka_2019 |
| Ligament bifurqué, partie calcanéocuboïdienne, longueur | 16,0 / 14,5 mm | 10,9 ± 2,53 | kafka_2019 |
| Ligament coracoacromial, longueur | 26,0 / 36,3 mm | 34,94 ± 4,59 (bord latéral) | demir_2019 |
| Ligament patellaire, longueur | 56,7 / 55,3 mm | environ 80 | gray_1918 |

Hors dispersion : la partie calcanéocuboïdienne du ligament bifurqué (+1,4 à +2 écarts types) et le ligament coracoacromial droit (-1,9 écart type). Le ligament patellaire est plus court que la valeur de Gray, sans explication établie. Les références portent sur d'autres personnes ; elles ont été lues en résumé. **Les autres ligaments n'ont pas été comparés à une mesure publiée.**

## Contrôle géométrique

- 718 pièces, maillages fermés.
- 703 pièces respectent la tolérance avec les os ; 15 exceptions, déclarées dans `incertitudes.json` (`dans_l_os`). Le détail est dans [`dimensions.csv`](reconstruction/dimensions.csv).
- Croisements entre ligaments : non contrôlés.

## Erreurs et corrections

| Structure | Écart constaté | Correction | État |
|---|---|---|---|
| Doigts et orteils gauches | Plaques palmaires et plantaires posées sur la face dorsale | Repère gauche mis en miroir | Corrigé |
| Ligament longitudinal postérieur | S'enfonçait dans les disques et quittait le corps de L6 | Trajet refait sur l'enveloppe des corps | Corrigé |
| Ligament longitudinal antérieur | Percé par les ostéophytes entre L2 et L3 | Enveloppe étendue aux ostéophytes | Corrigé |
| Ligament sphénomandibulaire | Rejoignait la branche gauche de la mandibule | Insertion replacée près de la lingula droite | Corrigé |
| 64 ligaments, surtout du genou et de l'arrière-pied | Construits sur des os trop épais | Reconstruits sur les os corrigés (écart de 0,2 à 5,4 mm) | Corrigé |
| Ligaments longitudinaux | Traversaient les disques, jusqu'à 5 mm en L6-S1 | Passent devant et derrière les disques | Corrigé ; reste 1,8 mm au plus, localement |
| Hallux gauche | Plaque plantaire interphalangienne en travers | Report du relevé de droite | Corrigé |

## Maillages et exports

- OBJ, FBX, USD, GLB : rouverts, 718 pièces. STL : 718 fichiers écrits, 80 rouverts.
- Version allégée : 95 % des points à 0,2 mm ou moins de l'original ; maximum 0,25 mm.

## Nomenclature

Termes latins comparés un à un au PDF officiel de la TA2 : 700 pièces ont un numéro, 18 n'ont pas de terme propre. Les noms de travail qui différaient ont été corrigés, y compris dans les identifiants.

## Conclusion

Niveau **V2** pour les 718 pièces, toutes « extrapolées ». Le module n'est pas validé et des incertitudes bloquantes sont ouvertes.
