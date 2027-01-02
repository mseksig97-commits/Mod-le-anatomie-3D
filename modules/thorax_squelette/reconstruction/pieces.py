"""Étape 3 : sépare les pièces du squelette thoracique et calcule leurs surfaces.

Entrées : volume.npz (acquisition.py) et segmentation.nii (TotalSegmentator).
Sorties : pieces.npz (étiquettes à la résolution du scanner) et maillages.npz
(sommets en mm, repère LPS). Voir README.md pour la méthode et ses limites.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage as nd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from skimage.measure import marching_cubes
from skimage.morphology import ball
from skimage.segmentation import watershed

SEUIL_OS = 200          # UH, sur l'image légèrement lissée
AIR = -200              # UH : le comblement n'entre pas dans le poumon
SEUIL_MINCE = 110       # UH, corticales minces
MOU = 50                # UH, muscles
# Rayon de fermeture en voxels. Les vertèbres ne sont pas comblées : creux naturels trop proches.
FERMETURE = {"costa": 4, "corpus": 3, "manubrium": 3}
MARGE = 2               # voxels autorisés autour de l'étiquette du réseau
VERTEBRES = {f"vertebra_thoracica_{n:02d}": 44 - n for n in range(1, 13)}
COTES = {f"costa_{n:02d}_{c}": base + n for c, base in (("sn", 91), ("dx", 103))
         for n in range(1, 13)}
STERNUM, CARTILAGE, C7, L1 = 116, 117, 44, 31


# Axes des cartilages 6 à 10, tracés à la main sur la projection antérieure du
# scanner : couples (colonne x, coupe z) en voxels. Les cartilages 1 à 5 sont
# isolés sur l'image et n'en ont pas besoin.
AXES = {
    "cartilago_costalis_06_dx": [(180, 302), (200, 302), (212, 291), (228, 275), (244, 261)],
    "cartilago_costalis_07_dx": [(161, 334), (182, 342), (198, 330), (218, 310), (235, 290), (250, 271)],
    "cartilago_costalis_08_dx": [(139, 370), (159, 377), (182, 365), (202, 352), (220, 340), (232, 318), (245, 295), (255, 281)],
    "cartilago_costalis_09_dx": [(126, 399), (138, 406), (152, 394), (168, 385), (185, 374)],
    "cartilago_costalis_10_dx": [(118, 420), (125, 426), (135, 419), (147, 408)],
    "cartilago_costalis_06_sn": [(344, 288), (320, 294), (305, 284), (292, 271), (275, 260)],
    "cartilago_costalis_07_sn": [(360, 330), (345, 340), (328, 338), (312, 320), (295, 300), (280, 284), (268, 270)],
    "cartilago_costalis_08_sn": [(378, 365), (365, 371), (348, 365), (332, 355), (315, 355), (300, 342), (290, 322), (279, 298), (269, 282)],
    "cartilago_costalis_09_sn": [(382, 398), (374, 405), (365, 396), (350, 385), (329, 376)],
    "cartilago_costalis_10_sn": [(381, 420), (371, 415), (364, 402)],
}


def composante_principale(m):
    objets = nd.find_objects(m.astype(np.uint8))
    if not objets:
        return m
    b = objets[0]
    e, n = nd.label(m[b])
    if n < 2:
        return m
    t = np.bincount(e.ravel())
    t[0] = 0
    r = np.zeros_like(m)
    r[b] = e == t.argmax()
    return r


def boite(m, marge, forme):
    return tuple(slice(max(s.start - marge, 0), min(s.stop + marge, f))
                 for s, f in zip(nd.find_objects(m.astype(np.uint8))[0], forme))


def separer_sternum(m):
    """Coupe le long des deux interlignes, repérés sur la coupe sagittale médiane."""
    z, y, _ = np.indices(m.shape)
    haut = z < 174.5 + 0.41 * (y - 189)
    bas = z > 266.5 + 0.20 * (y - 174)
    return {"manubrium_sterni": m & haut, "corpus_sterni": m & ~haut & ~bas,
            "processus_xiphoideus": m & bas}


def rattacher_fragments(lab):
    """Rend à la bonne côte les bouts que le réseau a étiquetés avec la voisine."""
    lab = lab.copy()
    for e in COTES.values():
        b = boite(lab == e, 4, lab.shape)
        vue = lab[b]
        composantes, n = nd.label(vue == e)
        tailles = np.bincount(composantes.ravel())
        tailles[0] = 0
        for k in range(1, n + 1):
            if k == tailles.argmax():
                continue
            f = composantes == k
            voisins = vue[nd.binary_dilation(f, iterations=2) & ~f]
            voisins = voisins[np.isin(voisins, list(COTES.values())) & (voisins != e)]
            cible = np.bincount(voisins).argmax() if voisins.size else 0
            print(f"fragment de {tailles[k]} voxels : étiquette {e} -> {cible}")
            vue[f] = cible
    return lab


def prolonger_cotes(lab, lisse):
    """Ajoute tête, col et tubercule, que le réseau n'étiquette pas.

    On part de la section vertébrale de chaque côte et on suit l'os non étiqueté,
    tenu à plus d'un voxel des vertèbres pour ne pas franchir les articulations."""
    # y >= 245 : en arrière des clavicules et du manubrium.
    x = np.where(np.isin(lab, list(VERTEBRES.values())).any((0, 1)))[0]
    b = (slice(60, 430), slice(245, 370), slice(x.min() - 30, x.max() + 31))
    vue, os = lab[b], nd.binary_closing(lisse[b] > SEUIL_OS, ball(1))
    vertebres = (vue >= 26) & (vue <= 50)
    libre = os & ~nd.binary_dilation(vertebres)
    for i in range(libre.shape[0]):
        libre[i] = nd.binary_fill_holes(libre[i]) & ~nd.binary_dilation(vertebres[i])
    libre = nd.binary_opening(libre, ball(1))
    cotes = np.isin(vue, list(COTES.values()))
    germes = np.where(cotes, vue, 0)
    w = watershed(np.zeros(vue.shape, np.uint8), germes, mask=cotes | (libre & (vue == 0)))
    ajout = (vue == 0) & (w > 0)
    lab = lab.copy()
    lab[b][ajout] = w[ajout]
    for nom, e in COTES.items():
        print(f"{nom} : {int((w[ajout] == e).sum())} voxels ajoutés (tête, col, tubercule)")
    return lab


def separer_cartilages(m, lab):
    """Cartilages 1 à 5 : composante au contact de la côte. 6 à 10 : partage des
    eaux sur l'épaisseur, à partir des axes tracés à la main."""
    composantes, _ = nd.label(m)
    sortie, reste = {}, m.copy()
    for nom, e in COTES.items():
        if int(nom.split("_")[1]) > 5:
            continue
        contact = composantes[nd.binary_dilation(lab == e, iterations=3) & m]
        c = composantes == np.bincount(contact).argmax()
        sortie[nom.replace("costa", "cartilago_costalis")] = c
        reste &= ~c
    colonnes = np.zeros((m.shape[0], m.shape[2]), np.uint8)
    for k, points in enumerate(AXES.values(), 1):
        for (x0, z0), (x1, z1) in zip(points, points[1:]):
            n = 2 * max(abs(x1 - x0), abs(z1 - z0)) + 1
            colonnes[np.linspace(z0, z1, n).round().astype(int),
                     np.linspace(x0, x1, n).round().astype(int)] = k
    b = boite(reste, 1, m.shape)
    r = reste[b]
    germes = np.where(r, colonnes[b[0], b[2]][:, None, :], 0)
    w = watershed(-nd.distance_transform_edt(r), germes, mask=r)
    for k, nom in enumerate(AXES, 1):
        sortie[nom] = np.zeros_like(m)
        sortie[nom][b] = w == k
    return sortie


def piece_osseuse(noyau, permis, lisse):
    """Os au-dessus du seuil dans le territoire permis, cavités médullaires comblées.

    Le cœur de l'étiquette du réseau (érodée d'un voxel) maintient la continuité là
    où la corticale est trop mince pour atteindre le seuil."""
    b = boite(noyau, 6, noyau.shape)
    n, p, os = noyau[b], permis[b], lisse[b] > SEUIL_OS
    m = nd.binary_closing(os & p, ball(2)) | nd.binary_erosion(n)
    m = nd.binary_fill_holes(m & p)
    for axe in range(3):    # corticales ouvertes par endroits
        for i in range(m.shape[axe]):
            c = [slice(None)] * 3
            c[axe] = i
            t = nd.binary_fill_holes(m[tuple(c)])
            trou = t & ~m[tuple(c)] & n[tuple(c)]
            m[tuple(c)] |= trou
    r = np.zeros(noyau.shape, bool)
    r[b] = composante_principale(m)
    return r


def corticales_minces(m, lisse, libre, seuil):
    """Comble les zones dont la corticale, trop mince pour 200 UH, laisse une brèche.

    La corticale est cherchée à un seuil plus bas près de l'os déjà trouvé ; un voxel n'est ajouté
    que s'il est enfermé sur au moins deux des trois orientations de coupe."""
    pres = nd.binary_dilation(m, ball(3), iterations=2) & libre
    parois = nd.binary_closing(m | ((lisse > seuil) & pres), ball(2)) & (pres | m)
    votes = np.zeros(m.shape, np.uint8)
    for axe in range(3):
        for i in range(m.shape[axe]):
            c = [slice(None)] * 3
            c[axe] = i
            votes[tuple(c)] += nd.binary_fill_holes(parois[tuple(c)])
    plein = m | ((votes >= 2) & pres & (nd.binary_erosion(votes >= 2, ball(1)) | m))
    return m | nd.binary_opening(plein, ball(2))


def seuil_local(lisse):
    """Seuil à mi-hauteur entre les parties molles et la corticale voisine, plafonné à SEUIL_OS.

    Une corticale plus mince que le voxel n'atteint pas 200 UH : le seuil fixe la perfore."""
    crete = nd.gaussian_filter(nd.maximum_filter(lisse, footprint=ball(2)), 1.0)
    return np.clip((crete + MOU) / 2, SEUIL_MINCE, SEUIL_OS)


def fermer(m, lisse, libre, rayon):
    """Fermeture morphologique des trous restants. Une couche mince n'est gardée que si elle est
    plus dense que les parties molles ; une cavité épaisse est comblée, ce qui est extrapolé."""
    q = np.pad(m, rayon + 1)
    ajout = nd.binary_closing(q, ball(rayon))[(slice(rayon + 1, -rayon - 1),) * 3] & ~m
    ajout &= libre & (lisse > AIR)
    dense = ajout & (lisse > MOU + 30)
    e, _ = nd.label(ajout, np.ones((3, 3, 3)))
    garde = np.bincount(e.ravel(), nd.binary_opening(ajout, ball(1)).ravel()) >= 4
    garde[0] = False
    return m | dense | garde[e]


def combler(m, lisse, libre, rayon):
    """Os complété : corticales minces, puis fermeture. Voir README.md, « Comblement »."""
    pres = nd.binary_dilation(m, ball(2)) & libre
    n = m | ((lisse > seuil_local(lisse)) & pres)
    n = corticales_minces(n, lisse, libre, SEUIL_MINCE)
    return composante_principale(fermer(n, lisse, libre, rayon))


def adoucir(m, ajout, champ, autres):
    """Dans les zones comblées, la surface suit le masque lissé et non les UH ; le
    raccord est progressif et le reste de la pièce garde sa surface d'origine."""
    poids = np.clip(2 * nd.gaussian_filter(
        nd.binary_dilation(ajout, ball(2)).astype(np.float32), 1.0) - 0.3, 0, 1)
    if not ajout.any():
        return m, champ, poids
    doux = 300 * (nd.gaussian_filter(m.astype(np.float32), 1.0) - 0.4)
    brut = np.where(m, np.maximum(champ, 5), np.minimum(champ, -5)).clip(-100, 100)
    champ = (1 - poids) * brut + poids * doux
    return composante_principale(((champ > 0) | nd.binary_erosion(m)) & ~autres), champ, poids


def part_comblee(v, poids, depart, pas):
    """Par sommet : vrai si la surface y vient du comblement."""
    i = ((v - depart) / pas)[:, ::-1].T
    return nd.map_coordinates(poids, i, order=1) > 0.5


def surface(m, autres, champ, origine, pas):
    """Isosurface du champ, contrainte à passer par le contour du masque. Au contact
    d'une autre pièce, elle passe à mi-distance des deux voxels : pas de chevauchement."""
    b = boite(m, 3, m.shape)
    d = m[b]
    f = np.clip(champ[b], -100, 100)
    f = np.where(d, np.maximum(f, 5), np.minimum(f, -5))
    interieur = nd.binary_erosion(d)
    f[interieur] = 100
    f[d & nd.binary_dilation(autres[b], np.ones((3, 3, 3)))] = 100
    f[autres[b]] = -100
    f = np.pad(f, 1, constant_values=-100)
    v, t, _, _ = marching_cubes(f.astype(np.float32), 0)
    g = coo_matrix((np.ones(len(t)), (t[:, 0], t[:, 1])), shape=(len(v),) * 2) + coo_matrix(
        (np.ones(len(t)), (t[:, 1], t[:, 2])), shape=(len(v),) * 2)
    morceau = connected_components(g, directed=False)[1]    # écarte les îlots
    garde = morceau == np.bincount(morceau).argmax()
    v, t = v[garde], (np.cumsum(garde) - 1)[t[garde[t[:, 0]]]]
    v = v - 1 + [s.start for s in b]
    return ((v[:, ::-1] * pas + origine).astype(np.float32), t.astype(np.int32))


def main(dossier):
    d = Path(dossier)
    vol = np.load(d / "volume.npz")
    uh, origine, pas = vol["uh"], vol["origine"], vol["pas"]
    lab = np.asarray(nib.load(d / "segmentation.nii").dataobj).astype(np.uint8).transpose(2, 1, 0)
    lisse = nd.gaussian_filter(uh.astype(np.float32), 0.6)
    lab = prolonger_cotes(rattacher_fragments(lab), lisse)

    noyaux = {n: composante_principale(lab == e) for n, e in {**VERTEBRES, **COTES}.items()}
    sternum = separer_sternum(composante_principale(lab == STERNUM))
    noyaux.update({n: sternum[n] for n in ("manubrium_sterni", "corpus_sterni")})

    # Chaque voxel proche d'une étiquette appartient à la plus proche.
    tout = np.zeros(lab.shape, np.uint8)
    noms = list(noyaux)
    for k, n in enumerate(noms, 1):
        tout[noyaux[n]] = k
    tout[(tout == 0) & (lab > 0)] = 255
    dist, ind = nd.distance_transform_edt(tout == 0, return_indices=True)
    proche = np.where(dist <= MARGE, tout[tuple(ind)], 0)

    final = np.zeros(lab.shape, np.uint8)
    noms_finaux = []
    def ajouter(nom, m):
        b = boite(m, 0, m.shape)
        noms_finaux.append(nom)
        final[b][composante_principale(m[b] & (final[b] == 0))] = len(noms_finaux)

    for k, n in enumerate(noms, 1):
        ajouter(n, piece_osseuse(noyaux[n], proche == k, lisse))
    for n, m in {"processus_xiphoideus": sternum["processus_xiphoideus"],
                 **separer_cartilages(lab == CARTILAGE, lab)}.items():
        ajouter(n, m)

    ajouts = {}
    for k, n in enumerate(noms_finaux, 1):
        rayon = FERMETURE.get(n.split("_")[0])
        if rayon:
            b = boite(final == k, 12, final.shape)
            m = final[b] == k
            libre = (final[b] == 0) & ~nd.binary_dilation((final[b] > 0) & ~m)
            plein = combler(m, lisse[b], libre, rayon)
            final[b][plein] = k
            c = boite(final == k, 12, final.shape)      # boîte de mailler()
            grand = np.zeros(final.shape, bool)
            grand[b] = plein & ~m
            ajouts[k] = grand[c]

    def mailler(k):
        n = noms_finaux[k - 1]
        b = boite(final == k, 12 if k in ajouts else 6, final.shape)
        m = final[b] == k
        autres = (final[b] > 0) & ~m
        poids = np.zeros(m.shape, np.float32)
        if n.startswith("cartilago") or n == "processus_xiphoideus":
            champ = 200 * (nd.gaussian_filter(m.astype(np.float32), 0.8) - 0.5)
            m = composante_principale(composante_principale(champ > 0) & (m | (final[b] == 0)))
        else:
            champ = lisse[b] - SEUIL_OS
            if k in ajouts:
                m, champ, poids = adoucir(m, ajouts[k] & m, champ, autres)
        depart = np.array([s.start for s in b])[::-1] * pas + origine
        v, t = surface(m, autres, champ, depart, pas)
        return v, t, part_comblee(v, poids, depart, pas)

    with ThreadPoolExecutor(4) as pool:
        maillages = dict(zip(noms_finaux, pool.map(mailler, range(1, len(noms_finaux) + 1))))
    np.savez_compressed(d / "pieces.npz", etiquettes=final, noms=np.array(noms_finaux))
    np.savez_compressed(d / "maillages.npz", **{f"{n}/{q}": a for n, (v, t, c) in maillages.items()
                                                for q, a in (("v", v), ("t", t), ("comble", c))})
    print(len(noms_finaux), "pièces")
    for k, n in enumerate(noms_finaux, 1):
        print(n, round((final == k).sum() * float(abs(np.prod(pas))) * 1e-3, 2), "cm3",
              len(maillages[n][1]), "triangles,", f"{100 * maillages[n][2].mean():.1f} % comblés")


if __name__ == "__main__":
    main(sys.argv[1])
