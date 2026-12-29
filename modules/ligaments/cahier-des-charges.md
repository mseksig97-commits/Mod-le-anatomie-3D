# Cahier des charges : ligaments du squelette

Rédigé le 29 décembre 2026, non relu. Demande : ajouter au modèle l'ensemble des ligaments, tissu qui relie les os entre eux.

## Périmètre

772 pièces séparées, dans le même repère que les modules osseux :

- **Rachis** : ligaments longitudinaux, jaunes, interépineux, supraépineux, nuchal, intertransversaires (de T1 à L6).
- **Jonction craniocervicale et mandibule** : alaires, apical, transverse et faisceaux longitudinaux, membranes tectoriale, atlanto-occipitales et atlanto-axoïdiennes, ligament latéral de l'articulation temporomandibulaire, sphénomandibulaire.
- **Thorax** : radiés des têtes costales, costotransversaires, lombocostaux, sternocostaux radiés, costoxiphoïdiens.
- **Membres supérieurs** : ceinture et épaule, coude, avant-bras, poignet, main et doigts.
- **Bassin et membres inférieurs** : bassin, hanche, genou, jambe, cheville, pied et orteils.

## Ce qui n'est pas modélisé

Liste établie en comparant le module au chapitre des articulations de la TA2, numéros entre parenthèses.

- **Capsules et disques** : elles sont dans les modules [`capsules_labrums`](../capsules_labrums/) et [`capsules_petites_articulations`](../capsules_petites_articulations/), qui donnent la liste de celles qui manquent ; disque interpubien (1856), disques temporomandibulaire, acromioclaviculaire, sternoclaviculaire et radio-ulnaire (1623, 1746, 1751, 1782).
- **Tête et cou** : stylohyoïdien et stylomandibulaire (1567, 1569), car le processus styloïde n'est pas reconnaissable ; ptérygospinal (1566) ; temporomandibulaire médial (1625) ; atlantodental antérieur (1698) ; parodontaux ; ligaments de l'oreille. Ceux du larynx sont dans le module [`larynx`](../larynx/).
- **Rachis et thorax** : intertransversaires cervicaux ; intercornual (1681) ; sacrococcygien postérieur profond (1690) ; intra-articulaires des têtes costales (1723) et sternochondral (1731) ; membranes intercostales (1710, 1711) et du sternum (1733) ; interchondraux (1736).
- **Poignet et main** : ulnocarpien dorsal (1794) ; ulnopisiforme (1799) ; radiolunaire long (1791) comme pièce propre, car la bande radiocarpienne palmaire de Gray couvre déjà ce trajet ; scaphotriquétral palmaire (1811). Le scaphocapital (1810) et le triquétrocapital (1812) correspondent aux deux faisceaux du ligament radié du carpe.
- **Genou** : poplitéofibulaire (1906), car il part du tendon du muscle poplité, qui n’est pas modélisé ; fabellofibulaire (1907), car aucune fabella n’est identifiable à droite et seul un nodule de 3 mm, de nature incertaine, est visible à gauche.
- **Cheville et pied** : tibiofibulaire transverse (1871) ; talocalcanéen antérieur (1929) ; intersésamoïdien (1963) ; interosseux du tarse et du métatarse (1945, 1952, 1960), sauf un cunéométatarsien ; rétinaculums de la cheville.
- **Hors de ce chapitre** : ligaments lacunaire et pectinéal, rétinaculum dorsal du poignet, ligaments des viscères.

Les disques intervertébraux et les ménisques sont dans le module [`disques_menisques`](../disques_menisques/).

## Nomenclature

Numéros et termes latins relevés le 29 décembre 2026 dans la [TA2, partie 2](https://cdn.dal.ca/content/dam/dalhousie/pdf/library/FIPAT/TA2/FIPAT-TA2-Part-2.pdf), avec les errata 2.07. Un ligament répété (étage, côte, doigt) porte le numéro du terme collectif de la TA2. Les faisceaux ajoutés par le projet portent le numéro du ligament entier. Dix-huit petits ligaments du carpe et du pouce n'ont pas de terme propre : `ta2_id` vaut `null` et la fiche l'explique. La correspondance est dans [`noms_ta2.py`](reconstruction/noms_ta2.py).

## Sujet

Os de la femme du Visible Human. **Les ligaments ne sont pas segmentés sur ses images.** Ils sont construits sur ses os d'après une description anatomique publiée. Le module est donc extrapolé dans sa totalité.

## Règles de construction

- Insertions prises dans le chapitre *Syndesmology* de Gray, édition de 1918, sauf 27 ligaments par côté, au genou et au poignet, construits d’après des publications plus récentes, lues surtout en résumé (`sources.json`).
- Trajet au plus court entre les deux insertions, sans traverser un os.
- Épaisseur choisie par le projet. Largeur tirée de la surface d'insertion décrite, sans mesure sauf mention.
- Os et ligaments restent des pièces distinctes ; aucun os n'est modifié.

## Critères d'acceptation

- Chaque ligament relie les bons os, du bon côté.
- Moins de 20 % du ligament dans l'os et axe à plus de 0,8 mm à l'extérieur, sinon exception déclarée.
- Relecture par un anatomiste. **Non faite.**
