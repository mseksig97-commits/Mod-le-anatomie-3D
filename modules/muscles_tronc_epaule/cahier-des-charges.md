# Cahier des charges : muscles du tronc qui rejoignent l'épaule

Rédigé le 30 décembre 2026, non relu.

## Périmètre

36 pièces, dans le repère des autres modules. De chaque côté :

- **8 ventres** pour 9 muscles : trapèze, élévateur de la scapula, grand et petit rhomboïdes (une seule pièce), dentelé antérieur, grand dorsal, grand pectoral, petit pectoral, subclavier ;
- **6 tendons et lames d'insertion** : grand dorsal, grand pectoral, petit pectoral, subclavier, élévateur de la scapula, partie descendante du trapèze ;
- **4 nappes** : lame postérieure du fascia thoracolombaire, aponévrose médiane du trapèze, fascia pectoral, fascia clavipectoral.

Le grand rond et son tendon restent dans `muscles_membre_superieur`. Ils ont été refaits ici, car leur limite avec le grand dorsal était fausse.

Non représentés : fascia axillaire, fascia nuchal, lames moyenne et antérieure du fascia thoracolombaire, bourses, vaisseaux et nerfs.

## Origine

- **Ventres** : relevés sur les coupes anatomiques en couleur de la même femme.
- **Tendons et lames** : construits par calcul entre le ventre et l'insertion décrite. La hauteur d'insertion du grand pectoral et du grand dorsal est réglée sur des études d'autres sujets (`carey_2010`, `dannenbaum_2018`, `kwon_2026`).
- **Fascias** : le fascia thoracolombaire et le fascia pectoral suivent la surface des muscles vue sur les coupes. L'aponévrose du trapèze et le fascia clavipectoral sont tendus entre deux bords. Épaisseurs choisies.

## Critères d'acceptation

- Bon muscle, bon côté, bonnes insertions.
- Limites conformes aux cloisons visibles sur les coupes.
- Aucun ventre dans un os.
- Relecture par un anatomiste. **Non faite.**
