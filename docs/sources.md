# Sources générales examinées

Pages consultées le 28 décembre 2026. Ce catalogue couvre les jeux de données utiles à plusieurs régions ; la recherche propre à chaque région se fait à l'étape 1 de son module. Seul le scanner de la femme du Visible Human a été inspecté, pour le thorax.

La fiabilité indiquée est une appréciation de projet : **élevée** (acquisition directe et documentée), **moyenne** (dérivée ou segmentée automatiquement), **faible** (part de dessin importante ou provenance mêlée).

## Vue d'ensemble

| Source | Rôle conseillé | Fiabilité | Droits |
|---|---|---|---|
| Visible Human Project | Base individuelle avec coupes anatomiques en couleur | Élevée | Mention de la NLM |
| Human Organ Atlas | Détail microscopique d'organes isolés | Élevée | CC BY 4.0 |
| TotalSegmentator CT | Variabilité entre sujets, os et organes | Moyenne | CC BY 4.0 |
| TotalSegmentator MRI | Comparaison seulement | Moyenne | CC BY-NC-SA 2.0 |
| BodyParts3D | Repérage et hiérarchie, pas la forme fine | Faible | CC BY 4.0 |
| Z-Anatomy | Comparaison seulement | Faible | CC BY-SA 4.0, avec éléments non commerciaux |
| Atlas SPL / Open Anatomy | Selon la région | Moyenne | À vérifier |
| TA2 | Nomenclature | Référence officielle | CC BY-ND 4.0 |

## Visible Human Project

1. **Référence** : U.S. National Library of Medicine, *The Visible Human Project*. DOI de la version diffusée par l'Imaging Data Commons : [10.5281/zenodo.12690049](https://doi.org/10.5281/zenodo.12690049).
2. **Accès** : [téléchargement NLM](https://www.nlm.nih.gov/research/visible/getting_data.html), [version DICOM de l'IDC](https://portal.imaging.datacommons.cancer.gov/collections/nlm_visible_human_project).
3. **Fiabilité** : élevée.
4. **Structures** : corps entier, un homme et une femme.
5. **Données exploitables** ([description](https://www.nlm.nih.gov/research/visible/visible_human.html)) : homme, cryosections tous les 1 mm avec pixels de 0,33 mm, scanner tous les 1 mm, IRM tous les 4 mm ; femme, cryosections tous les 0,33 mm et scanner tous les 1 mm.
6. **Limites** : deux individus seulement, donc aucune valeur de référence pour une population ; tissus post mortem et congelés. **Provenance du sujet masculin** : condamné à mort exécuté au Texas en 1993, qui avait signé un don de corps ; la valeur de ce consentement est débattue ([document sur l'éthique du projet](https://www.anatomy.org/common/Uploaded%20files/Education%20Resources/Ethics/Visible%20Human%20Project%20FINAL.pdf)). Tout modèle qui en dérive doit le mentionner.
7. **Droits** : aucune licence à signer depuis 2019 ; mention « Courtesy of the U.S. National Library of Medicine ». Les [conditions de la NLM](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html) demandent aussi de ne pas suggérer son approbation et de signaler des données qui ne seraient pas à jour.

## Human Organ Atlas

1. **Référence** : Walsh CL, Brunet J, Stansby D, et al. *The Human Organ Atlas*. Science Advances, 2026. [doi:10.1126/sciadv.adz2240](https://doi.org/10.1126/sciadv.adz2240). Prépublication lue : [10.1101/2025.07.31.667856](https://doi.org/10.1101/2025.07.31.667856).
2. **Accès** : <https://human-organ-atlas.esrf.eu>
3. **Fiabilité** : élevée.
4. **Structures** : cerveau, côlon, cœur, foie, poumon, prostate, rate, rein, testicule (décompte de la prépublication).
5. **Données exploitables** : 296 images 3D de 23 donneurs ; environ 20 µm pour l'organe entier, 1 à 6 µm pour les zones agrandies.
6. **Limites** : organes isolés, donc sans rapports topographiques ; donneurs âgés (73 ans en moyenne) ; antécédents médicaux parfois incomplets ; certains volumes dépassent 1 To.
7. **Droits** : CC BY 4.0, avec citation du DOI de chaque jeu utilisé.

## TotalSegmentator CT

1. **Référence** : Wasserthal J, Breit HC, Meyer MT, et al. *TotalSegmentator: Robust Segmentation of 104 Anatomic Structures in CT Images*. Radiol Artif Intell 2023;5(5):e230024. [doi:10.1148/ryai.230024](https://doi.org/10.1148/ryai.230024), PMID 37795137.
2. **Accès** : [Zenodo, version 2.0.1](https://zenodo.org/records/10047292). La page signale une version plus récente, à examiner avant usage.
3. **Fiabilité** : moyenne pour la forme.
4. **Structures** : 117 structures, 1 228 scanners.
5. **Données exploitables** : segmentations multi-sujets, utiles pour situer un modèle dans une variabilité.
6. **Limites** : images ramenées à 1,5 mm, insuffisant pour les petits vaisseaux, nerfs, ligaments et surfaces articulaires fines ; annotation assistée par réseau de neurones puis corrigée ; hommes surreprésentés ; patients et non sujets sains.
7. **Droits** : CC BY 4.0 pour le jeu de données.

## TotalSegmentator MRI

1. **Référence** : Wasserthal J, Akinci D'Antonoli T. *TotalSegmentator MRI dataset*, version 2.0.0, 2025. [doi:10.5281/zenodo.14710732](https://doi.org/10.5281/zenodo.14710732).
2. **Accès** : [Zenodo](https://zenodo.org/records/14710732). Une version plus récente existe.
3. **Fiabilité** : moyenne.
4. **Structures** : 50 structures, 616 IRM.
5. **Données exploitables** : comparaison des tissus mous.
6. **Limites** : images de routine clinique ; résolution non indiquée sur la page.
7. **Droits** : CC BY-NC-SA 2.0, incompatible avec un usage commercial.

## BodyParts3D

1. **Référence** : Mitsuhashi N, Fujieda K, Tamura T, Kawamoto S, Takagi T, Okubo K. *BodyParts3D: 3D structure database for anatomical concepts*. Nucleic Acids Res 2009;37(Database issue):D782-D785 (en ligne le 3 octobre 2008). [doi:10.1093/nar/gkn613](https://doi.org/10.1093/nar/gkn613), PMID 18835852.
2. **Accès** : [archive de la version 4.0](https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html).
3. **Fiabilité** : faible pour la forme fine.
4. **Structures** : corps entier, homme adulte.
5. **Données exploitables** : maillages OBJ séparés, hiérarchies « est un » et « partie de ».
6. **Limites** : issu d'une IRM à 2 mm d'un seul volontaire, puis complété à la main d'après des manuels et atlas ; les auteurs l'estiment insuffisant pour la plupart des usages cliniques ; maillages diffusés avec un taux de réduction de polygones de 99 %.
7. **Droits** : [CC BY 4.0](https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html), page mise à jour le 27 février 2025. Mention : « BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International ». Des sources plus anciennes citent encore CC BY-SA 2.1 Japon.

## Z-Anatomy

1. **Référence** : Z-Anatomy, dépôt [Models-of-human-anatomy](https://github.com/Z-Anatomy/Models-of-human-anatomy). Aucune publication évaluée par les pairs n'a été trouvée lors de cet examen.
2. **Accès** : même lien.
3. **Fiabilité** : faible comme preuve.
4. **Structures** : corps entier, format Blender.
5. **Données exploitables** : organisation d'une scène Blender, contrôle visuel.
6. **Limites** : dérivé de BodyParts3D, donc **pas une source indépendante** de celui-ci ; définitions tirées de Wikipédia.
7. **Droits** : CC BY-SA 4.0 ; l'oreille interne (CC BY-NC-SA 4.0) et le rein (CC BY-NC 4.0) sont non commerciaux.

## Atlas SPL / Open Anatomy

1. **Référence** : Surgical Planning Laboratory, Brigham and Women's Hospital. [Genou](https://openanatomy.org/atlas-pages/atlas-spl-knee.html) (Richolt J, Jakab M, Kikinis R) ; [tête et cou](https://openanatomy.org/atlas-pages/atlas-spl-head-and-neck.html) (Jakab M, Kikinis R).
2. **Accès** : archives ZIP depuis ces pages.
3. **Fiabilité** : moyenne.
4. **Structures** : genou (IRM), tête et cou (scanner) ; le site propose aussi abdomen, foie et cerveau.
5. **Données exploitables** : image d'origine pour le genou, cartes d'étiquettes et modèles 3D.
6. **Limites** : un sujet par atlas pour le genou ; scanner tête et cou réduit à 256 × 256.
7. **Droits** : « 3D Slicer License section B », **à lire en détail** avant tout import (`a-verifier`).

## Terminologia Anatomica, 2e édition (TA2)

1. **Référence** : FIPAT. *Terminologia Anatomica*. 2nd ed. 2019. Adoptée par l'assemblée générale de l'IFAA en 2020.
2. **Accès** : [FIPAT, Dalhousie University](https://libraries.dal.ca/Fipat/ta2.html), avec errata 2.07 du 16 août 2021.
3. **Fiabilité** : référence officielle de nomenclature.
4. **Structures** : toutes.
5. **Données exploitables** : identifiant numérique, terme latin, équivalents anglais, synonymes.
6. **Limites** : ne donne ni forme ni mesure ; pas de termes français.
7. **Droits** : CC BY-ND 4.0. Les termes isolés sont du domaine public, mais une version modifiée du document demande l'accord de la FIPAT : ne pas copier ses tables dans ce dépôt.
