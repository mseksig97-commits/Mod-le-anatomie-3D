# Cahier des charges : ligaments du squelette

Rédigé le 29 décembre 2026, non relu. Demande de Martin : ajouter au modèle l'ensemble des ligaments, tissu qui relie les os entre eux.

## Périmètre

718 pièces séparées, dans le même repère que les trois modules osseux :

- **Rachis** : ligaments longitudinaux, jaunes, interépineux, supraépineux, nuchal, intertransversaires (de T1 à L6).
- **Jonction craniocervicale et mandibule** : alaires, apical, transverse et faisceaux longitudinaux, membranes tectoriale, atlanto-occipitales et atlanto-axoïdiennes, ligament latéral de l'articulation temporomandibulaire, sphénomandibulaire.
- **Thorax** : radiés des têtes costales, costotransversaires, lombocostaux, sternocostaux radiés, costoxiphoïdiens.
- **Membres supérieurs** : ceinture et épaule, coude, avant-bras, poignet, main et doigts.
- **Bassin et membres inférieurs** : bassin, hanche, genou, jambe, cheville, pied et orteils.

## Ce qui n'est pas modélisé

- capsules articulaires, disques intervertébraux, disque de la symphyse pubienne, ménisques, labrums et autres disques articulaires ;
- ligaments stylomandibulaire et stylohyoïdien : le processus styloïde n'est pas reconnaissable sur le modèle du crâne ;
- ligaments parodontaux, du larynx, des osselets de l'oreille et des viscères ;
- ligaments intra-articulaires des têtes costales, ligaments interchondraux, membranes intercostales et membrane du sternum ;
- ligaments transverse du genou, méniscofémoraux et coronaires (ils dépendent des ménisques) ; ligaments lacunaire et pectinéal ;
- ligaments intertransversaires cervicaux ;
- petits ligaments interosseux du carpe, du tarse, du métacarpe et du métatarse, sauf un cunéométatarsien ;
- rétinaculums de la cheville, et dorsal du poignet.

## Sujet

Os de la femme du Visible Human. **Les ligaments ne sont pas segmentés sur ses images.** Ils sont construits sur ses os d'après une description anatomique publiée. Le module est donc extrapolé dans sa totalité.

## Règles de construction

- Insertions prises dans le chapitre *Syndesmology* de Gray, édition de 1918.
- Trajet au plus court entre les deux insertions, sans traverser un os.
- Épaisseur choisie par le projet. Largeur tirée de la surface d'insertion décrite, sans mesure sauf mention.
- Os et ligaments restent des pièces distinctes ; aucun os n'est modifié.

## Critères d'acceptation

- Chaque ligament relie les bons os, du bon côté.
- Moins de 20 % du ligament dans l'os et axe à plus de 0,8 mm à l'extérieur, sinon exception déclarée.
- Relecture par un anatomiste. **Non faite.**
