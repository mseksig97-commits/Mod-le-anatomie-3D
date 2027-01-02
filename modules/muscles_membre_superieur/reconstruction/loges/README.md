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

- Volumes obtenus (cm³) : supra-épineux 26, infra-épineux et petit rond 94, subscapulaire 87. Témoins masculins sains, 34 épaules (akgun_2024) : 62 ± 9, 182 ± 28 et 194 ± 30. Le modèle reste au-dessous : le squelette est celui d’une femme, la place manque entre la scapula et les côtes, et les ventres sont voulus plats.
- Largeur des terminaisons : placées à l'œil sur les tubercules, avec les dimensions de curtis_2006 et mochizuki_2008 pour repère.
- Épaisseurs, étendue des tendons, profil du ventre : choisis. Le 31 décembre 2026, le commanditaire a jugé le rendu et les insertions corrects dans l’ensemble et demandé des muscles un peu plus plats, au plus près de l’os : l’épaisseur visée des ventres a été réduite (paramètre `h`), les insertions sont inchangées.

## Remplissage des fosses

`fosses.py`, à la demande du commanditaire : le supra-épineux comble l'espace entre le fond de la fosse et l'épine, avec un dessus presque plat qui ne dépasse plus l'épine. L'infra-épineux remonte jusque sous l'épine et l'acromion. Le petit rond est aplati de la même façon : sa face superficielle prolonge celle de l'infra-épineux, qu'il dépassait de 5 à 13 mm. Des sections sagittales choisies d'après l'os sont interpolées, puis l'os est soustrait. Contact du supra-épineux avec la scapula : 28 cm², contre 22 avant.

## Tendon du subscapulaire

À la demande du commanditaire, le renflement de l'insertion est supprimé (`fil` dans `muscles.py`). La face antérieure du tendon suit un fil tendu, coupe par coupe, du bord du tubercule mineur au ventre, à 3 mm de l'os. Le creux voisin est comblé et le bourrelet qui entrait dans le sillon intertuberculaire est retiré. L'épaisseur de 3 mm est choisie. `fil` lit `coiffe_v4.npz`, l'état d'avant, gardé hors du dépôt sous le nom `coiffe-avant-tendon-subscapulaire.npz`.

## Étape 2 : grand rond, coracobrachial, biceps brachial, brachial, triceps brachial

`groupe2.py` : chaque chef est un fuseau. Des stations donnent le centre, la largeur, l'épaisseur et la part de tendon ; une courbe lisse les relie, de l'origine à la terminaison. Les deux chefs du biceps sont réunis sans arête. Le volume est soustrait des os, de la coiffe et des muscles déjà construits. Le supra-épineux est ensuite refait autour du nouveau tendon du chef long du biceps.

Ordre : `groupe2.py`, `muscles.py supraspinatus`, `reunir.py`, `controle.py coiffe.npz groupe2.npz`, `integrer.py`, puis la chaîne habituelle.

Le brachial, prévu plus tard, a été refait dans la même étape : l'ancien traversait le nouveau biceps de 12 mm.

Trajets, largeurs et épaisseurs sont choisis. Seul le volume du grand rond est réglé sur une mesure publiée : 40,6 ± 8,9 cm³ chez 10 hommes de 72 à 81 ans (vidt_2012). La même source donne, hommes et femmes : biceps 179 et 98, brachial 111 et 79, triceps 369 et 222, coracobrachial 15 et 11, petit rond 31 et 18. Le triceps et le petit rond du modèle sont en dessous. Volumes obtenus : grand rond 39 cm³, coracobrachial 18, biceps 140, brachial 101, chef long du triceps 91 (relevé du sujet : 84, 22, 122, 128 et 118), chef latéral 80, chef médial 34. Ces volumes du triceps sont ceux de la première version, voir l'étape 3.

## Étape 3 : triceps et son aponévrose commune

Demande du commanditaire (31 décembre 2026) : les chefs long et latéral cheminent l'un contre l'autre et se rejoignent sur une aponévrose commune, à la face postérieure de l'humérus. Les dissections lues en résumé vont dans ce sens (madsen_2006, negrao_2020).

`triceps.py`, appelé par `groupe2.py` : les deux chefs se partagent l'espace à mi-distance de leurs axes, au contact à partir du sommet de l'aponévrose. L'aponévrose est la couche superficielle commune, épaisse de 1,7 mm : un sommet arrondi au milieu du bras (demi-largeur 7,5 mm, choisie), puis une lame plus large, puis un tendon plat jusqu'à l'olécrâne. Le chef médial reste en dessous, contre l'humérus. Le chef latéral en dehors et le chef médial en dedans enveloppent les deux côtés de l'os, jusqu'au brachial (table `FLANC`, étendue choisie, demande du 2 janvier 2027). L'aponévrose est une pièce à part, comme la ligne blanche, parce qu'elle appartient aux deux chefs. Les deux chefs se séparent juste au-dessus du sommet arrondi, à la demande du commanditaire (2 janvier 2027).

Volumes : chef long 95 cm³, latéral 111, médial 48, aponévrose 5. Total 259, contre 222 chez la femme âgée et 369 chez l'homme âgé (vidt_2012). Étendue, largeur et épaisseur de l'aponévrose choisies.

## Étape 4 : muscles de l'avant-bras

Demande du commanditaire (2 janvier 2027) : avant-bras aux muscles moins volumineux, plus longilignes, imbriqués pour donner une surface externe régulière.

`avantbras.py` : chaque muscle est une suite de sections elliptiques le long de son trajet. Les muscles se partagent l'espace entre eux (aucun ne traverse son voisin), les muscles profonds servis d'abord, puis les os et les muscles du bras sont retirés. Les tendons minces sont doublés d'un cordon continu. Sous le poignet, les tendons de la main existants sont gardés et raccordés par un fondu, sauf celui de l'extenseur de l'index, redessiné. Il est appliqué après les muscles du bras (`integrer.py`), à partir de l'état gardé hors du dépôt (`finis_avant_avantbras.npz`).

Trajets, largeurs et épaisseurs sont choisis. Les largeurs ont été réglées pour approcher, sans les atteindre partout, les moyennes publiées chez l'adulte âgé (vidt_2012). Le long palmaire n'est toujours pas modélisé.

Contrôles : aucune arête ouverte ni auto-intersection sur les pièces de l'avant-bras. Restent des chevauchements de tendons près du poignet (2,3 mm au plus) et le fléchisseur radial du carpe, 2,7 mm dans le deuxième métacarpien à son attache.

## Restes

- Les anciens voisins, pas encore refaits, ont été écartés : dentelé antérieur, trapèze, deltoïde, grand pectoral. Leur forme est provisoire.
- Le dentelé antérieur entre encore dans le subscapulaire (3,3 mm au plus).
- Aponévrose bicipitale non raccordée au nouveau biceps. Tendons intramusculaires et faisceaux profonds non modélisés.
