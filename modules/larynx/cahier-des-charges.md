# Cahier des charges : larynx

Rédigé le 29 décembre 2026, non relu. Suite de la demande d'ajouter l'ensemble des ligaments : ceux du larynx s'attachent à des cartilages, qu'il fallait donc modéliser.

## Périmètre

32 pièces séparées, dans le repère des autres modules :

- **11 cartilages** : thyroïde, cricoïde, épiglottique, et par paire aryténoïdes, corniculés, cunéiformes et triticés.
- **21 ligaments et membranes** : membrane thyrohyoïdienne, ligaments thyrohyoïdiens médian et latéraux, thyroépiglottique, hyoépiglottique, membranes quadrangulaires, ligaments vestibulaires et vocaux, cônes élastiques, ligament cricothyroïdien médian, ligaments cératocricoïdiens et cricoaryténoïdiens.

L'os hyoïde appartient au module [`crane`](../crane/).

Non modélisés : ligaments cricotrachéal et cricopharyngien, car la trachée et le pharynx ne sont pas dans le modèle ; capsules articulaires ; muscles, muqueuse, vaisseaux et nerfs.

## Sujet et origine

Tout vient de la femme du Visible Human.

- **Cartilages** : contours tracés à la main sur ses cryosections à 0,33 mm. Les cartilages triticés, calcifiés, viennent du scanner.
- **Ligaments et membranes** : construits par calcul entre leurs insertions décrites (`gray_1918`). Quand une bande est visible sur les coupes, elle guide le trajet. Leur épaisseur est choisie, pas mesurée.

## Critères d'acceptation

- Contours superposés aux cryosections, puis au scanner.
- Aucun cartilage ne traverse un os ou un cartilage voisin de façon notable.
- Dimensions comparées à des séries publiées, écarts déclarés.
- Relecture par un anatomiste. **Non faite.**
