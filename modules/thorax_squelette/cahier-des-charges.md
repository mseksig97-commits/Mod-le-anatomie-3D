# Cahier des charges : cage thoracique osseuse

Ébauche du 28 décembre 2026, non relue. La reconstruction a commencé avant cette relecture, à la suite de l'accord de Martin sur le sujet. Les tolérances sont des propositions de projet, pas des valeurs publiées.

## Objet et usage visé

Support osseux des futurs modules du thorax, pour l'étude des rapports anatomiques et des voies d'abord : thoracotomie, sternotomie, vidéothoracoscopie, ponction et drainage pleuraux, abord pédiculaire. Pas d'usage pour planifier un acte sur un patient.

## Périmètre

### Structures incluses

63 pièces séparées : 12 vertèbres thoraciques, 24 côtes, 24 cartilages costaux, manubrium, corps du sternum et processus xiphoïde. La hiérarchie est dans `structures.json`.

Repères à identifier sur les pièces, avec leur numéro TA2 :

- **Vertèbres** : fovea costalis superior (1060), inferior (1061) et processus transversi (1062).
- **Côtes** : caput (1119), crista capitis (1121), collum (1122), tuberculum (1125) et sa facies articularis (1126), angulus (1127), sulcus costae (1128). Première côte : tuberculum musculi scaleni anterioris (1108). Deuxième côte : tuberositas musculi serrati anterioris (1112).
- **Sternum** : incisura jugularis (1132), incisurae claviculares (1131), incisurae costales (1136), angulus sterni (1133).

### Structures exclues, et pourquoi

- Articulations, ligaments, muscles, vaisseaux et nerfs : module `thorax_paroi`.
- Disques intervertébraux : à placer avec les articulations ; l'espace doit rester mesurable.
- Clavicules et scapulas : ceinture scapulaire, hors squelette du thorax.

## Limites anatomiques de la région

- En haut, l'ouverture supérieure du thorax : T1, premières côtes et manubrium.
- En bas, l'ouverture inférieure : T12, douzièmes côtes, arcs costaux et processus xiphoïde.

## Sujet ou population représentés

Modèle **individuel**. Sujet : femme du Visible Human, choisie par Martin le 28 décembre 2026. Les données publiées servent à situer le sujet dans une variabilité, jamais à le déformer vers une moyenne.

### Examen préalable du scanner de la femme du Visible Human

601 coupes examinées (`c_vf1050` à `c_vf1650`, positions -87 à -687 mm), de la tête au bassin exclu. Examen visuel rapide de projections et de quatre coupes, sans valeur diagnostique.

- Coupes jointives de 1 mm, sans lacune ; thorax entier dans le champ.
- La taille du pixel change aux positions -246, -264 et -286 mm (0,488, 0,723, 0,859 puis 0,938 mm). Chaque coupe doit être rééchantillonnée d'après son en-tête, sinon le haut du thorax est déformé.
- Cartilages costaux partiellement calcifiés, donc en partie visibles.
- Artéfacts en bandes à hauteur des bras, et lit du scanner au contact du dos.
- Le nombre de côtes et de vertèbres, les variations et les lésions restent à établir.

## Niveau de détail et tolérances proposées

| Élément | Tolérance proposée |
|---|---|
| Écart de surface entre maillage et segmentation | 1 mm au plus sur 95 % de la surface |
| Même écart sur les surfaces articulaires et les pédicules | 0,5 mm au plus, si la résolution de la source le permet |
| Écart introduit par une version allégée | 0,25 mm au plus |
| Interpénétration entre deux pièces | Aucune |

## Stratégie de recherche

Recherche web générale du 28 décembre 2026, complétée par quelques requêtes PubMed ; ni Embase ni Scopus. **Elle n'est pas systématique.** Thèmes : morphométrie des côtes, du sternum et des vertèbres thoraciques, fréquence des variations costales, jeux de données de côtes.

À compléter :

- coefficients de forme des côtes dans Holcombe 2017 ;
- cartilages costaux 1 à 3, 7 à 9, 11 et 12 ;
- seconde étude indépendante des vertèbres ;
- nombre de vertèbres thoraciques (11 ou 13) dans une population non sélectionnée ;
- masques de côtes sous CC BY 4.0 pour la comparaison ([Zenodo 14864106](https://zenodo.org/records/14864106)), licences des images d'origine à vérifier.

## Critères d'acceptation

- Les 63 pièces sont présentes, nommées et du bon côté, ou leur absence chez ce sujet est établie.
- Les mesures du modèle sont prises selon la définition de l'étude à laquelle on les compare.
- Toute mesure hors de la dispersion publiée est expliquée : particularité du sujet ou erreur.
- Aucune incertitude bloquante n'est ouverte.
