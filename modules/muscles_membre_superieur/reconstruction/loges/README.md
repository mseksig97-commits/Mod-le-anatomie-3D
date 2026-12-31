# Muscles refaits loge par loge

Décision du commanditaire (31 décembre 2026) : les muscles sont modélisés à nouveau, par loge et par profondeur, en partant de l'épaule profonde. Les fascias sont laissés de côté pour l'instant : ils restent dans les exports, dans leur état précédent, et ne sont plus affichés sur la page web.

## Étape 1 : coiffe des rotateurs

Supra-épineux, infra-épineux, petit rond, subscapulaire. **Aucune surface du relevé n'est reprise.** Le ventre est dessiné sur les os standardisés, d'après les attaches décrites (gray_1918, cours_2017).

1. `muscles.py` : pour chaque muscle, des courbes transversales, de l'origine à la terminaison, posées sur la scapula et l'humérus. Une nappe de fibres est tendue entre elles et repoussée hors de l'os.
2. La nappe est épaissie par un profil régulier : ventre, passage progressif au tendon, tendon mince. La face superficielle est lissée d'un seul tenant, puis tenue sous l'acromion ou à distance des côtes.
3. `coiffe.py` : le volume est rempli jusqu'à l'os, soustrait de l'os et du voisin déjà construit, puis maillé.
4. `integrer.py` : teinte du tendon, sens des fibres, mise en place. Les anciens muscles voisins, pas encore refaits, sont écartés de la coiffe.
5. `controle.py` : fermeture, auto-intersections, pénétrations, surfaces de contact avec les os.

Ordre : `muscles.py infraspinatus teres_minor`, `muscles.py supraspinatus`, `muscles.py subscapularis`, `reunir.py`, `integrer.py`, puis la chaîne habituelle (`miroir.py`, `assembler.py`, `portions.py`, `grille.py`).

## Ce qui est choisi et ce qui est comparé

- Volumes obtenus (cm³) : supra-épineux 30, infra-épineux et petit rond 90, subscapulaire 88. Témoins masculins sains, 34 épaules (akgun_2024) : 62 ± 9, 182 ± 28 et 194 ± 30. Le modèle reste au-dessous : le squelette est celui d’une femme, la place manque entre la scapula et les côtes, et les ventres sont voulus plats.
- Largeur des terminaisons : placées à l'œil sur les tubercules, avec les dimensions de curtis_2006 et mochizuki_2008 pour repère.
- Épaisseurs, étendue des tendons, profil du ventre : choisis. Le 31 décembre 2026, le commanditaire a jugé le rendu et les insertions corrects dans l’ensemble et demandé des muscles un peu plus plats, au plus près de l’os : l’épaisseur visée des ventres a été réduite (paramètre `h`), les insertions sont inchangées.

## Restes

- Le chef long du triceps traverse encore le petit rond, de 8,9 mm au plus, et le dentelé antérieur le subscapulaire, de 5,4 mm au plus. Ces deux voisins ne sont pas encore refaits.
- Le tendon du chef long du biceps, ancien, touche le supra-épineux.
- Tendons intramusculaires et faisceaux profonds non modélisés.
