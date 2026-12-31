# Squelette symétrique, en position anatomique, à cinq vertèbres lombales

À la demande du commanditaire (31 décembre 2026), le squelette est rendu symétrique, standardisé et placé en position anatomique. **Il ne décrit plus l'anatomie du sujet et ne doit pas servir à la mesurer.** Aucune relecture par un anatomiste.

## Ordre des scripts

Les scripts travaillent sur les maillages complets, conservés hors du dépôt, et contiennent des chemins propres à la machine de travail.

1. `sym1.py` : pour chaque paire d'os, demi-transformation rigide et demi-déformation lisse vers le miroir de l'autre côté. Crâne, sternum et mandibule sont recalés chacun d'un seul tenant. L'humérus, l'avant-bras et la main viennent du seul côté droit.
2. `sym2.py` : os médians coupés dans le plan médian et complétés par leur miroir ; côté gauche égal au miroir du droit. Les deux dernières phalanges du 5e orteil droit, soudées chez le sujet, reprennent celles du gauche.
3. `pose.py` : troisième vertèbre lombale retirée, bassin et jambes remontés de 35,8 mm. Coudes étendus (3° de flexion restante), avant-bras en supination, poignets et doigts redressés, pieds à plat. Les jambes sont écartées de 2,5° de chaque côté, choix du projet.
4. `suture.py` : suture sagittale refermée, car la moyenne des deux pariétaux l'avait ouverte (déplacement de 5 mm au plus).
5. `suivre_sym.py`, `reliefs_sym.py` : ligaments, disques, capsules, larynx, muscles et reliefs entraînés avec les os. La torsion de l'avant-bras est répartie sur sa longueur et le volume des muscles est rendu.
6. `prep_sym.sh`, `suite_sym.sh`, `suite2.sh`, avec `miroir.py`, `coller_sym.py` et `pli_coude.py` : paroi abdominale recalculée, tendons rattachés, plis du coude lissés, voisins écartés, miroir.
7. `depot_sym.py` : fiches et déclarations. `reunir11.py`, `glb_leger.py` et `../../../muscles_membre_superieur/reconstruction/unites/modifiable.py` : fichiers réunis.

## Contrôles du 31 décembre 2026

| Contrôle | Résultat |
|---|---|
| Symétrie des os | Écart nul entre chaque os et son miroir ; boîtes des 68 paires exportées identiques |
| Asymétrie du sujet, avant | Os pairs décalés de 26 mm et de 9,9° (médianes) ; coudes fléchis de 46° et 52° |
| Articulations déplacées, pénétration | Huméro-ulnaire 0,1 mm, radio-ulnaire 1,4 mm, radio-scaphoïdienne 1,4 mm, cheville 0 mm |
| Suture sagittale | Écart de 0,3 mm au plus par côté |
| Muscles, maillage | Aucun bord ouvert, face dupliquée ou normale inversée |
| Muscles qui se recoupent eux-mêmes | 34, contre 8 avant |
| Paires de muscles qui se pénètrent de plus de 1 mm | 112, contre 74 avant ; tendons communs compris |
| Muscles entrant dans un os de plus de 1 mm | 21, contre 8 avant |

## Limites

- La hanche n'a pas de contrôle de pénétration valable après l'écartement des jambes.
- Les pièces fibreuses médianes gardent une asymétrie de 2 mm au plus.
- Contacts perdus : attache occipitale du splénius et du longissimus, muscle droit de l'abdomen sur le processus xiphoïde.
- Le retrait d'une vertèbre raccourcit le tronc de 36 mm. Le choix de la troisième est celui du projet.
- Les contrôles et mesures datés d'avant le 31 décembre 2026, dans tous les modules, portent sur le modèle d'avant.
