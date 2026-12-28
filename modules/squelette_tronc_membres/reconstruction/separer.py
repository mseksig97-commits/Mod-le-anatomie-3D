"""Étape 3 : sépare les os que le réseau n'étiquette pas (mains, pieds, genoux, coudes).

1. L'os (> SEUIL_OS) de chaque région est découpé en morceaux qui s'arrêtent aux
   interlignes : lames sombres repérées par la plus grande valeur propre de la hessienne.
2. germes.json attribue les morceaux ou des points à chaque os. Ces germes ont été
   posés à la main en lisant les coupes, puis relus sur les coupes étiquetées.
3. Une inondation depuis les germes, freinée par les lames sombres, attribue le reste.

Usage : separer.py <dossier de travail>. Lit volume.npz et reseau_bassin.nii ;
écrit regions.npz. Voir README.md.
"""
import json
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage as nd
from skimage.morphology import ball, h_maxima
from skimage.segmentation import watershed

SEUIL_OS = 200
HANCHES = (77, 78)
Z0_BASSIN = 330


def corriger_bord(uh, z0=330, z1=620, portee=30):
    """Retire la surbrillance du bord du champ de vue (coudes) : profil médian des
    parties molles en fonction de la distance au bord, coupe par coupe."""
    uh = uh.copy()
    yy, xx = np.indices(uh.shape[1:])
    rayon = np.hypot(yy - 255.5, xx - 255.5)
    for z in range(z0, z1):
        c = uh[z].astype(np.float32)
        r = rayon[c > -500]
        bord = r.max()
        d = np.floor(bord - rayon).astype(int)
        for k in range(portee):
            anneau = (d == k) & (c > -20) & (c < 700)
            if anneau.sum() > 20:
                m = np.median(c[anneau])
                c[d == k] -= max(m - 40, 0)
        c[d < 1] = -1000
        uh[z] = np.clip(c, -1024, 3071).astype(uh.dtype)
    return uh


def valeurs_propres(champ, sigma):
    g = nd.gaussian_filter(champ.astype(np.float32), sigma)
    h = np.empty(g.shape + (3, 3), np.float32)
    grad = np.gradient(g)
    for i in range(3):
        seconde = np.gradient(grad[i])
        for j in range(3):
            h[..., i, j] = seconde[j]
    return np.linalg.eigvalsh(h)


def surdecouper(champ, seuil):
    lisse = nd.gaussian_filter(champ.astype(np.float32), 0.6)
    os = lisse > seuil
    e = valeurs_propres(champ, 0.9)
    lame = (e[..., 2] > 25) & (e[..., 2] > 2 * np.abs(e[..., 1])) & (lisse < 1000)
    composantes, _ = nd.label(os)
    os &= np.bincount(composantes.ravel())[composantes] > 40
    plein = nd.binary_closing(np.pad(os, 3), ball(2))[3:-3, 3:-3, 3:-3] | os
    for axe in range(3):
        for i in range(plein.shape[axe]):
            c = [slice(None)] * 3
            c[axe] = i
            plein[tuple(c)] = nd.binary_fill_holes(plein[tuple(c)])
    coeur = plein & ~lame
    d = nd.gaussian_filter(nd.distance_transform_edt(coeur).astype(np.float32), 0.5)
    germes, _ = nd.label(h_maxima(d, 0.4), np.ones((3, 3, 3)))
    relief = np.clip(e[..., 2], 0, 400)
    w = watershed(relief / 60 - d, germes, mask=coeur)
    return watershed(relief, w, mask=plein)


def attribuer(champ, morceaux, region, origine, interdit):
    """Germes -> étiquettes. Un morceau revendiqué par deux os est repartagé."""
    noms = list(region["pieces"])
    proprietaires, points = {}, []
    for i, n in enumerate(noms, 1):
        for m in region["pieces"][n].get("morceaux", []):
            proprietaires.setdefault(m, set()).add(i)
        points += [(i, n, np.array(p) - origine) for p in region["pieces"][n].get("points", [])]
    g = np.zeros(morceaux.shape, np.int32)
    for m, qui in proprietaires.items():
        if len(qui) == 1:
            g[morceaux == m] = next(iter(qui))
    for i, _, p in points:
        m = morceaux[tuple(p)]
        if m and proprietaires.get(m, {i}) != {i}:
            g[morceaux == m] = 0
            proprietaires[m] = set()
    for i, n, p in points:
        b = tuple(slice(max(c - 1, 0), c + 2) for c in p)
        if not morceaux[b].any():
            print("germe hors os ignoré :", n, (p + origine).tolist())
        g[b] = np.where(morceaux[b] > 0, i, g[b])
    masque = (morceaux > 0) & ~np.isin(morceaux, region.get("exclure", [])) & ~interdit
    relief = np.clip(valeurs_propres(champ, 0.8)[..., 2], 0, 300)
    return watershed(relief, g * masque, mask=masque), noms


def main(dossier):
    d = Path(dossier)
    brut = np.load(d / "volume.npz")["uh"]
    corrige = corriger_bord(brut)
    np.save(d / "uh_corrige.npy", corrige)
    bassin = nib.load(d / "reseau_bassin.nii").dataobj
    sortie = {}
    for nom, region in json.loads((Path(__file__).parent / "germes.json").read_text()).items():
        b = tuple(slice(*c) for c in region["boite"])
        origine = np.array([s.start for s in b])
        champ = (corrige if nom.startswith("coude") else brut)[b]
        interdit = np.zeros(champ.shape, bool)
        a, z = max(b[0].start, Z0_BASSIN), min(b[0].stop, 885)
        if nom.startswith("main"):
            h = np.isin(np.asarray(bassin[b[2], b[1], a - Z0_BASSIN:z - Z0_BASSIN]), HANCHES)
            interdit[a - b[0].start:z - b[0].start] = h.transpose(2, 1, 0)
            interdit = nd.binary_dilation(interdit, iterations=2)
        morceaux = surdecouper(champ, region.get("seuil", SEUIL_OS))
        w, noms = attribuer(champ, morceaux, region, origine, interdit)
        sortie[nom] = w.astype(np.uint8)
        sortie[nom + "/noms"] = np.array(noms)
        print(nom, ":", int(morceaux.max()), "morceaux,", len(noms), "os")
    np.savez_compressed(d / "regions.npz", **sortie)


if __name__ == "__main__":
    main(sys.argv[1])
