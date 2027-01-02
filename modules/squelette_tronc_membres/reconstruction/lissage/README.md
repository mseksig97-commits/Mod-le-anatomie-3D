# Lissage du grain

Dernière étape, appliquée aux 236 pièces des trois modules. Le grain vient des marches entre coupes du scanner, pas de l'os.

`lisser.py entree.npz sortie.npz 45 .5` traite chaque os seul (lissage de Taubin) :

- sommets bornés à 0,5 mm autour de leur place d'origine (1 mm pour les cartilages costaux, 0,15 mm pour les os papyracés de la face et de la base) ;
- borne réduite à 0,4 fois l'intervalle près d'un os voisin et à 0,3 fois l'épaisseur des lames minces ;
- volume de chaque pièce ramené à sa valeur d'avant lissage.

## Contrôle

| Mesure | Résultat |
|---|---|
| Grain (angle médian entre un sommet et ses voisins) | 5,2° avant, 1,9° après |
| Déplacement perpendiculaire à la surface | 0,05 mm en médiane selon l'os ; 95 % des sommets sous 0,36 mm pour l'os le plus touché |
| Déplacement du centre d'un os | 0,03 mm au plus |
| Distance minimale entre os voisins, 417 paires | inchangée en médiane, 0,20 mm au 95e percentile |
| Écart aux coupes anatomiques (fémur, fibula, scapula, os coxal, métacarpiens) | inchangé à 0,02 mm près en médiane |

`contacts.py` compare les contacts avant et après.

## Limites

- Un relief réel de moins de 0,5 mm peut être atténué : fines crêtes d'insertion, petits sillons vasculaires.
- La surface articulaire au contact d'un os voisin est peu lissée, pour garder l'interligne.
- Les bosses restantes des cartilages costaux viennent de leurs calcifications et de la segmentation.
