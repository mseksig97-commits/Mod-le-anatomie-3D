# Reconstruction du squelette thoracique

Sujet : femme du Visible Human, scanner post mortem, coupes `c_vf1175` à `c_vf1650`. *Courtesy of the U.S. National Library of Medicine.*

## Refaire le modèle

```sh
python acquisition.py travail/                      # vérifie la somme de contrôle des 476 coupes
TotalSegmentator -i travail/volume.nii.gz -o travail/segmentation.nii --ml -ta total --device cpu \
  -rs sternum costal_cartilages vertebrae_C7 vertebrae_L1 vertebrae_L2 \
      vertebrae_T{1..12} rib_left_{1..12} rib_right_{1..12}
python pieces.py travail/
python controle.py travail/
python exporter.py travail/ ../structures.json sortie/
```

Versions utilisées : TotalSegmentator 2.18.0, nnU-Net 2.9.2, PyTorch 2.15.0 (processeur), bpy 5.3.1. Le résultat du réseau peut varier légèrement d'une machine à l'autre ; notre `segmentation.nii` a pour SHA-256 `bf2d72219d89092744903c3ee8f2d6af357f539aebc7335185138b89a44b40f0`.

TotalSegmentator envoie par défaut des statistiques d'usage : mettre `send_usage_stats` à `false` dans sa configuration.

## Méthode

1. **Assemblage.** Chaque coupe est ramenée à un pixel de 0,9375 mm selon son en-tête.
2. **Repérage.** TotalSegmentator donne un nom à chaque os, à 1,5 mm. Il sert à savoir quel os est où, pas à définir sa surface.
3. **Côtes.** Le réseau ne marque ni tête, ni col, ni tubercule : ils sont retrouvés en suivant l'os non étiqueté depuis la côte, sans franchir les articulations vertébrales. Les bouts étiquetés avec la côte voisine sont rendus à la bonne côte.
4. **Surface des os.** Isosurface à 200 UH du scanner d'origine, légèrement lissé (0,6 voxel). Les cavités médullaires sont comblées.
5. **Sternum.** Coupé selon les interlignes visibles sur la coupe médiane, placés à la main.
6. **Cartilages.** 1 à 5 : pièces isolées. 6 à 10 : séparés d'après des axes tracés à la main.
7. **Comblement.** Au bout des côtes, la corticale est plus mince que le voxel et n'atteint pas 200 UH : le seuil fixe la perforait. Pour les côtes et le sternum, on prend un seuil local à mi-hauteur entre muscle et corticale (110 à 200 UH), on ferme les trous restants (rayon de 3 ou 4 voxels), puis on lisse ces seules zones. Elles sont marquées « zone_comblee » dans le fichier Blender. La fermeture est extrapolée. Les vertèbres et les cartilages ne sont pas touchés.
8. **Contacts.** Deux pièces voisines se touchent à mi-distance de leurs voxels.

Fichiers : le `.blend` contient les maillages détaillés en millimètres. Le `.glb` est allégé à 30 % des triangles, en mètres.

**Épaisseur.** Les vertèbres passent ensuite par `squelette_tronc_membres/reconstruction/epaisseur/`, là où leur corticale est dense. Les côtes et le sternum ne sont pas modifiés : le contrôle sur les cryosections ne montre pas d'excès pour les côtes, et le sternum n'a pas été contrôlé.

**Lissage final.** Voir [`lissage/`](../../squelette_tronc_membres/reconstruction/lissage/).

**Aspect jeune.** Après le lissage, ostéophytes et petites excroissances sont effacés : voir [`osteophytes/`](../../squelette_tronc_membres/reconstruction/osteophytes/).
