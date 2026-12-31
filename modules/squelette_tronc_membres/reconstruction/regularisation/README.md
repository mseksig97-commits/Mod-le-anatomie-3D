# Os réguliers, côtes et cartilages costaux redessinés

Demande du commanditaire (31 décembre 2026) : côtes homogènes jusqu'à leur jonction, cartilages d'aspect régulier et net, petites excroissances et petites cavités retirées de tous les os. **Cette étape s'écarte volontairement du relevé.** Les os d'avant sont gardés hors dépôt (`os-avant-regularisation.npz`).

## Méthode

1. `cotes.py <os avant> <sortie> [os régularisés]` : la côte garde sa forme jusqu'à 45 mm environ de sa jonction. Au-delà, sa section devient un ovale régulier, réglé sur la partie saine. Le cartilage prolonge cette section d'un trait jusqu'au sternum (1 à 7) ou jusqu'au cartilage du dessus (8 à 10). Le trajet suit le relevé, simplifié ; les sections sont choisies.
2. `regul.py <entrée> <sortie>` : dans un volume, les creux plus étroits qu'une boule sont comblés et les saillies plus étroites qu'une autre boule sont retirées (rayons dans `rayon()`, de 1,1 à 3 mm, choisis). Les foramens connus de la carte des reliefs et les lames minces sont protégés. Le fond de la fosse de l'olécrâne est refermé.
3. `post.py` : dernier adoucissement de la surface.
4. `suivre_os.py <avant> <après> <dossier>` : muscles, ligaments, capsules, disques et reliefs suivent les os. Pour les muscles, le déplacement est moyenné dans un rayon de 10 mm, sinon les muscles minces se plissent ; ce qui entre encore dans un os est ensuite dégagé par petites poussées (`degager.py`).
5. `declarer_os.py` : fiches et incertitudes ; `ecarts.json` donne pour chaque os l'écart à la forme précédente (médiane, 99 % des points, maximum, en mm).

Le côté droit est traité, le gauche en est le miroir. `planche.py`, `os_os.py` et `ai.py` servent au contrôle. Les chemins `/tmp` sont ceux de l'atelier.

## Contrôles

| Mesure | Résultat |
|---|---|
| Os traités par `regul.py` | 110 (côté droit et os médians) |
| Creux de plus de 1 mm³ comblés, saillies de plus de 1 mm³ retirées | 59 et 587 |
| Écart médian à la forme précédente, os médian de la série | 0,3 mm |
| Changement de volume | moins de 0,4 % presque partout, os hyoïde 3 % |
| Arêtes ouvertes | 0 |
| Paires d'os qui se chevauchent de plus de 0,5 mm | 23, contre 51 avant |

## Limites

- Le tri se fait sur la taille seule. Un petit relief réel, un foramen nourricier par exemple, a pu disparaître.
- Crâne, mandibule et dents ne sont pas traités.
- Le huitième cartilage montait chez le sujet jusqu'au processus xiphoïde ; il s'arrête maintenant contre le septième. Les ponts entre les cartilages 6 à 8 ne sont plus représentés.
- Quatre paires d'os du carpe et du sternum se chevauchent un peu plus qu'avant, de 0,6 mm au plus.
- Aucune relecture par un anatomiste.
