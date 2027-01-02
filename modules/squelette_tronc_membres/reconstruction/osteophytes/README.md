# Aspect jeune : ostéophytes et petites excroissances effacés

Demande du commanditaire (30 décembre 2026) : un squelette d'apparence jeune, sans ostéophytes. **Cette étape s'écarte volontairement de l'anatomie réelle du sujet.** Les os d'origine sont conservés dans `maillages-260-avant-osteophytes.npz` (données de travail, hors dépôt).

## Méthode

1. `rajeunir.py <os> <disques> <sortie> [journal]`
   - Corps vertébraux de C3 à L6 : le débord des bords, mesuré depuis la taille de la vertèbre, est ramené à une valeur régulière. Valeurs choisies par le projet, sans mesure publiée : 1,0 et 1,2 mm au cou (bord supérieur, puis inférieur), 1,4 et 1,6 mm au thorax, 2,0 mm aux lombes. L'uncus, les facettes costales et les pédicules sont hors de la zone traitée.
   - Autres os : une saillie plus haute que la crête voisine est rabattue, puis un lissage borné est appliqué. Sur le fémur et l'os coxal, seules les épines étroites sont traitées.
   - Crâne, mandibule, os hyoïde, dents et cartilages costaux : non traités.
2. `contacts.py <os d'origine> <os lissés> <sortie>` (Blender) : un sommet qui entre dans un os voisin plus qu'à l'origine est repoussé vers l'intérieur de son os.
3. `suivre.py <os avant> <os après> <pièces> <sortie> [préfixe]` : les cartilages costaux, disques, ligaments et capsules suivent le déplacement de l'os. Le ligament longitudinal antérieur est ensuite retendu.
4. `ligaments/reconstruction/epouser.py`, puis `aspect.py`, sont relancés sur les os modifiés.

`deplacement.json` donne le déplacement maximal de chaque os, en millimètres.

## Contrôle

| Mesure | Résultat |
|---|---|
| Os déplacés de 0,3 mm ou plus en un point | 178 sur 260 |
| Os déplacés de plus de 1 mm en un point | 31 sur 260 |
| Plus grands déplacements | L2 7,6 mm ; L3 6,9 ; L6 6,0 ; T4 5,2 ; T3 4,2 |
| Volume | L2 -3,7 %, L3 -2,9 % ; autres os entre -3,5 et +2,5 % |
| Centre d'un os | 0,2 mm au plus (L2) |
| Pénétration entre os voisins | aggravée de 0,4 mm au plus (capitatum et hamatum droits), sur cinq paires au-delà de 0,1 mm |
| Extrémités des ligaments à plus de 0,2 mm au-dessus de l'os | 28 sur 1 544, dont les insertions sur les ménisques |

## Limites

- La distinction entre ostéophyte et relief normal est faite par calcul et à l'œil, sans relecture par un anatomiste.
- L'aspect jeune ne concerne que la forme extérieure : la hauteur des disques et les courbures restent celles du sujet.
- Petites aspérités restantes : grand trochanter gauche, surface auriculaire des os coxaux, coccyx, processus transverses gauches de T2 et T3.
- `modele/controle.json` des deux modules (volumes, dimensions, contacts) décrit les os avant cette étape.

![Avant et après](../../modele/osteophytes.jpg)
