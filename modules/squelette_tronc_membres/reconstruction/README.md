# Reconstruction du squelette du tronc et des membres

Sujet : femme du Visible Human, scanner post mortem. *Courtesy of the U.S. National Library of Medicine.* Le code réutilise les fonctions de surface de `thorax_squelette/reconstruction`.

## Refaire le modèle

Reconstruire d'abord le thorax : ses pièces servent de voisines.

```sh
python acquisition.py travail/          # vérifie la somme de contrôle des coupes
cd travail
TotalSegmentator -i cou.nii.gz -o reseau_cou.nii --ml -ta total --device cpu -nr 1 -ns 1 -rs \
  vertebrae_C{1..7} vertebrae_T1 rib_left_1 rib_right_1 skull humerus_left humerus_right \
  scapula_left scapula_right clavicula_left clavicula_right
TotalSegmentator -i bassin.nii.gz -o reseau_bassin.nii --ml -ta total --device cpu -nr 1 -ns 1 -rs \
  vertebrae_L{1..5} vertebrae_T12 vertebrae_S1 sacrum hip_left hip_right femur_left femur_right \
  humerus_left humerus_right
TotalSegmentator -i bas.nii.gz -o reseau_bas.nii --ml -ta total --device cpu -nr 1 -ns 1 -rs \
  femur_left femur_right hip_left hip_right
cd ..
python separer.py travail/
python assembler.py travail/ <travail du thorax>/pieces.npz
python controle.py travail/
python exporter.py travail/ ../structures.json sortie/
```

Versions : TotalSegmentator 2.18.0, nnU-Net 2.9.2, PyTorch 2.15.0 (processeur), bpy 5.3.1. Mettre `send_usage_stats` à `false`. SHA-256 de nos sorties du réseau :

- `reseau_cou.nii` : `84561c5f302dd1d38f291f5ad3860167f97c0f4a847476e63eb53b03abdf9ce1`
- `reseau_bassin.nii` : `a5c5de597c72c7eca283287f97ed864f69b937aa8bcc0beb93b73052bb089c1d`
- `reseau_bas.nii` : `31bca582ae3067a1cc89f5b831fd6fe04e86c2669f996ad117237c0a854e5c40`

## Méthode

1. **Assemblage.** Deux séries, jointes au milieu des fémurs après recalage. Une coupe manque et est interpolée.
2. **Repérage.** Le réseau nomme le rachis, le bassin, les ceintures, les humérus et les fémurs. Il ne définit pas leur surface.
3. **Mains, pieds, genoux, coudes.** Os séparés par les interlignes sombres, puis attribués par des germes posés à la main (`germes.json`).
4. **Doigts et orteils.** Interlignes trop minces pour cette méthode : 36 plans placés à la main (`interlignes.json`).
5. **Surface.** Isosurface à 200 UH, cavités médullaires comblées.
6. **Comblement.** Voir le README du thorax. Le sacrum et les vertèbres cervicales en sont exclus, pour garder leurs foramens ouverts.

7. **Coudes, atlas et axis.** Remplacés après coup : voir [`coudes/`](coudes/) et `crane/reconstruction/atlas.py`.

8. **Épaisseur.** Dernière étape, appliquée aussi aux vertèbres du thorax : voir [`epaisseur/`](epaisseur/).

Le fichier Blender détaillé (93 Mo) n'est pas versé dans le dépôt. SHA-256 : `d180610eddeb9c69cdf0aad67eb7fd2dc1b65634a943eb192bdedfa54f01ebb4`.

**Lissage final.** Voir [`lissage/`](lissage/).

**Aspect jeune.** Après le lissage, ostéophytes et petites excroissances sont effacés : voir [`osteophytes/`](osteophytes/).
