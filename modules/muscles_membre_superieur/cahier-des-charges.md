# Cahier des charges : muscles, tendons et fascias du membre supérieur

Rédigé le 30 décembre 2026, non relu. Épaule, bras, avant-bras et main.

## Périmètre

228 pièces, dans le repère des autres modules. De chaque côté, à l'épaule et au bras (31 pièces) :

- **13 ventres** pour 11 muscles : deltoïde, supra-épineux, infra-épineux, petit rond, grand rond, subscapulaire, coracobrachial, biceps brachial, brachial, triceps brachial en trois chefs, anconé ;
- **12 tendons** : coiffe des rotateurs (4), grand rond, chefs long et court et tendon distal du biceps, tendons proximal et distal du triceps, coracobrachial, anconé ;
- **6 fascias et cloisons** : fascias brachial, deltoïdien, supra-épineux et infra-épineux, septums intermusculaires latéral et médial du bras.

À l'avant-bras et à la main (83 pièces de chaque côté) :

- **17 ventres de l'avant-bras** pour 18 muscles : le long abducteur et le court extenseur du pouce forment une seule pièce ;
- **19 ventres de la main** : 4 au thénar, 4 à l'hypothénar avec le court palmaire, 4 lombricaux, 4 interosseux dorsaux, 3 interosseux palmaires ;
- **43 tendons** : tendons communs du coude, tendons du poignet, du pouce et des doigts, avec la division du fléchisseur superficiel et l'aponévrose dorsale des doigts, tendons courts des muscles de la main ;
- **4 nappes** : fascia de l'avant-bras, aponévrose bicipitale, partie centrale de l'aponévrose palmaire, rétinaculum des extenseurs. Le rétinaculum des fléchisseurs se trouve dans le module `ligaments`.

Les muscles du tronc qui rejoignent l'épaule sont dans le module `muscles_tronc_epaule`, avec les scripts qui ont refait la limite entre grand rond et grand dorsal. Non représentés : long palmaire (non reconnu), bourses, gaines, poulies, vincula, connexions entre tendons extenseurs, fascia axillaire, fascia dorsal de la main.

## Origine

- **Ventres** : relevés sur les coupes anatomiques en couleur de la même femme.
- **Tendons** : construits par calcul entre le ventre et l'insertion décrite. Seuls le chef long et le tendon distal du biceps suivent des points repérés sur les coupes, du côté droit. Les tendons des doigts suivent les os du modèle et l'ordre décrit par les traités.
- **Fascias** : nappes calculées sur les muscles relevés. Épaisseur choisie, 0,6 mm ; 1,0 mm pour le septum latéral, d'après `tubbs_2009` ; aponévrose bicipitale et rétinaculum des extenseurs réglés sur `blasi_2019` et `massaki_2013`.

## Critères d'acceptation

- Bon muscle, bon côté, bonnes insertions.
- Limites conformes aux cloisons visibles sur les coupes.
- Aucun ventre dans un os.
- Relecture par un anatomiste. **Non faite.**
