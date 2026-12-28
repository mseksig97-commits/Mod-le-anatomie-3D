"""Étape 4 : réunit les étiquettes, délimite chaque os et calcule sa surface.

Usage : assembler.py <dossier de travail> <pieces.npz du thorax>
Lit uh_corrige.npy, regions.npz et reseau_{cou,bassin,bas}.nii ; écrit pieces.npz
et maillages.npz (mm, repère LPS). Les fonctions de surface sont celles du module
thorax_squelette, pour que les deux modules suivent la même méthode.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage as nd
from skimage.morphology import ball

ICI = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI.parents[1] / "thorax_squelette" / "reconstruction"))
from pieces import (MARGE, SEUIL_OS, adoucir, boite, combler, composante_principale,  # noqa: E402
                    corticales_minces, part_comblee, piece_osseuse, surface)

DECALAGE_THORAX = 74    # première coupe du volume du thorax dans celui-ci
Z0 = {"cou": 0, "bassin": 330, "bas": 885}
RESEAU = {
    "cou": {**{f"vertebra_cervicalis_{n}": 51 - n for n in range(1, 8)},
            "humerus_sn": 69, "humerus_dx": 70, "scapula_sn": 71, "scapula_dx": 72,
            "clavicula_sn": 73, "clavicula_dx": 74},
    "bassin": {"os_sacrum": (25, 26), "os_coxae_sn": 77, "os_coxae_dx": 78,
               "femur_sn": 75, "femur_dx": 76, "humerus_sn": 69, "humerus_dx": 70},
    "bas": {"femur_sn": 75, "femur_dx": 76},
}
CRANE = 91
# Os coupés par le bord du champ de vue : morceaux gardés s'ils dépassent ce volume.
TRONQUES = {"humerus_dx", "ulna_dx", "radius_dx", "humerus_sn", "ulna_sn", "radius_sn"}
VOLUME_MIN = 400        # voxels
# Os percés à 200 UH, complétés par combler() ; valeur : rayon de fermeture en voxels.
# Le sacrum et les vertèbres cervicales ne le sont pas : leurs foramens seraient bouchés.
COMBLES = {"os_coxae": 3, "scapula": 3, **dict.fromkeys(
    ("femur", "os_trapezium", "os_trapezoideum", "os_triquetrum", "os_hamatum", "os_cuboideum",
     "os_naviculare"), 2)}
# Coupes où il ne reste au bord du champ qu'un liseré sans forme exploitable.
RETIRER = {"ulna_dx": (454, 497), "radius_dx": (400, 456)}


def vertebres_lombales(r):
    """Le sujet a six vertèbres lombales ; le réseau n'en connaît que cinq et coupe la
    deuxième entre deux étiquettes. On regroupe ses composantes par niveau (coupes)."""
    niveaux = {1: (31, 440, 469), 2: ((30, 31), 470, 515), 3: (30, 520, 540), 4: (29, 550, 570),
               5: (28, 580, 600), 6: (27, 610, 630)}
    sortie = {}
    for n, (e, a, z) in niveaux.items():
        for v in np.atleast_1d(e):
            c, _ = nd.label(r == v)
            tailles = np.bincount(c.ravel())
            for k in np.flatnonzero(tailles > 5000)[1:]:
                milieu = nd.center_of_mass(c == k)[0] + Z0["bassin"]
                if a <= milieu <= z:
                    sortie[f"vertebra_lumbalis_{n}"] = sortie.get(f"vertebra_lumbalis_{n}", False) | (c == k)
    return sortie


def separer_coccyx(m):
    """Coupe dans l'interligne sacro-coccygien, repéré sur la coupe sagittale médiane."""
    z, y = np.ogrid[:m.shape[0], :m.shape[1]]
    return m & (z + Z0["bassin"] > 719.5 + 0.35 * (y - 348))[..., None]


def replacer_interlignes(lab, noms, origine, pas):
    """Limites entre phalanges, trop minces pour la hessienne à ce pas : plans lus à la main,
    os par os, dans le plan de chaque doigt (interlignes.json, mm LPS, normale vers l'extrémité)."""
    for j in json.loads((ICI / "interlignes.json").read_text()):
        p, q = (noms.index(j[c]) + 1 for c in ("proximal", "distal"))
        b = tuple(slice(max(s.start - 1, 0), s.stop + 1)
                  for s in nd.find_objects(np.isin(lab[600:], (p, q)).astype(np.uint8))[0])
        b = (slice(b[0].start + 600, b[0].stop + 600), *b[1:])
        vue = lab[b]
        i = np.argwhere(np.isin(vue, (p, q)))
        xyz = (i + [s.start for s in b])[:, ::-1] * pas + origine
        vue[tuple(i.T)] = np.where((xyz - j["point"]) @ np.array(j["normale"]) > 0, q, p)


def etiqueter(d, thorax, origine, pas):
    uh = np.load(d / "uh_corrige.npy", mmap_mode="r")
    lab = np.zeros(uh.shape, np.uint8)
    noms = []

    def numero(nom):
        if nom not in noms:
            noms.append(nom)
        return noms.index(nom) + 1

    for f in ("bas", "bassin", "cou"):
        r = np.asarray(nib.load(d / f"reseau_{f}.nii").dataobj).astype(np.uint8).transpose(2, 1, 0)
        vue = lab[Z0[f]:Z0[f] + r.shape[0]]
        if f == "cou":
            vue[r == CRANE] = 254
        if f == "bassin":
            for nom, m in vertebres_lombales(r).items():
                vue[m & (vue == 0)] = numero(nom)
        for nom, e in RESEAU[f].items():
            m = np.isin(r, e)
            vue[m & (vue == 0)] = numero(nom)
            if nom == "os_sacrum":
                vue[separer_coccyx(m)] = numero("os_coccygis")
    regions = np.load(d / "regions.npz")
    germes = json.loads((ICI / "germes.json").read_text())
    for region in ("coude_gauche", "coude_droit", "jambe_gauche", "jambe_droite",
                   "main_gauche", "main_droite", "pied_gauche", "pied_droit"):
        b = tuple(slice(*c) for c in germes[region]["boite"])
        w, vue = regions[region], lab[b]
        for i, nom in enumerate(regions[region + "/noms"].tolist(), 1):
            vue[w == i] = numero(nom)
    replacer_interlignes(lab, noms, origine, pas)
    for nom, (a, z) in RETIRER.items():
        lab[a:z][lab[a:z] == numero(nom)] = 0
    t = np.load(thorax)["etiquettes"] > 0
    lab[DECALAGE_THORAX:DECALAGE_THORAX + t.shape[0]][t] = 255
    return uh, lab, noms


def garder(m, tronque):
    if not tronque:
        return composante_principale(m)
    e, _ = nd.label(m)
    t = np.bincount(e.ravel())
    t[0] = 0
    return (t >= min(VOLUME_MIN, t.max()))[e]


def main(dossier, thorax):
    d = Path(dossier)
    vol = np.load(d / "volume.npz")
    origine, pas = vol["origine"], vol["pas"]
    uh, lab, noms = etiqueter(d, thorax, origine, pas)
    final = np.zeros(lab.shape, np.uint8)
    final[lab == 255] = 255
    boites = nd.find_objects(lab)
    ajouts = np.zeros(lab.shape, bool)
    maillages = {}
    for k, nom in enumerate(noms, 1):
        b = tuple(slice(max(s.start - 12, 0), min(s.stop + 12, f))
                  for s, f in zip(boites[k - 1], lab.shape))
        vue = lab[b]
        n = garder(vue == k, nom in TRONQUES)
        lisse = nd.gaussian_filter(uh[b].astype(np.float32), 0.6)
        autres = (vue > 0) & (vue != k)
        dist = nd.distance_transform_edt(~n)
        permis = (dist <= MARGE) & (dist < nd.distance_transform_edt(~autres)) & (final[b] == 0)
        if nom in TRONQUES:
            m = nd.binary_closing((lisse > SEUIL_OS) & permis & nd.binary_dilation(n), ball(2)) & permis
            m |= nd.binary_erosion(n) & permis
            dehors = uh[b] <= -1000        # le canal médullaire peut s'ouvrir sur le bord du champ
            for i in range(m.shape[0]):
                m[i] = nd.binary_fill_holes(m[i] | dehors[i]) & ~dehors[i] & ~autres[i] & (m[i] | (dist[i] < 12))
            m = garder(nd.binary_opening(m & (final[b] == 0), ball(1)), True)
        else:
            m = piece_osseuse(n, permis, lisse)
        libre = (final[b] == 0) & ~nd.binary_dilation(autres)
        mince = m.sum() > 20000 and not nom.startswith(("scapula", "vertebra", "os_sacrum"))
        if mince or nom.startswith(("os_metacarpi", "os_metatarsi")):
            seuil = 90 if nom.startswith(("tibia", "femur")) else 120
            n = garder(corticales_minces(m, lisse, libre, seuil), nom in TRONQUES)
            if nom not in TRONQUES:         # adoucir() ne garde qu'un morceau
                ajouts[b] |= n & ~m
            m = n
        rayon = COMBLES.get(nom[:-3])
        if rayon:
            plein = combler(m, lisse, libre, rayon)
            ajouts[b] |= plein & ~m
            m = plein
        final[b][m & (final[b] == 0)] = k
    boites = nd.find_objects(final)

    def mailler(k):
        nom = noms[k - 1]
        b = tuple(slice(max(s.start - 6, 0), min(s.stop + 6, f))
                  for s, f in zip(boites[k - 1], final.shape))
        m, autres = final[b] == k, (final[b] > 0) & (final[b] != k)
        champ = nd.gaussian_filter(uh[b].astype(np.float32), 0.6) - SEUIL_OS
        # sans effet sur les os que combler() n'a pas touchés
        m, champ, poids = adoucir(m, ajouts[b] & m, champ, autres)
        e, nb = nd.label(m) if nom in TRONQUES else (m, 1)
        sommets, faces, base = [], [], 0
        for i in range(1, nb + 1):
            c = boite(e == i, 5, m.shape)
            depart = np.array([s.start + q.start for s, q in zip(b, c)])[::-1] * pas + origine
            v, f = surface(e[c] == i, autres[c] | ((e[c] != i) & m[c]), champ[c], depart, pas)
            sommets.append(v)
            faces.append(f + base)
            base += len(v)
        v = np.concatenate(sommets)
        depart = np.array([s.start for s in b])[::-1] * pas + origine
        return (v, np.concatenate(faces), part_comblee(v, poids, depart, pas)), m.sum(), nb

    with ThreadPoolExecutor(4) as pool:
        for nom, (maille, voxels, nb) in zip(noms, pool.map(mailler, range(1, len(noms) + 1))):
            maillages[nom] = maille
            print(f"{nom} {voxels * abs(np.prod(pas)) / 1000:.2f} cm3, {len(maille[1])} triangles, "
                  f"{nb} morceau(x), {100 * maille[2].mean():.0f} % comblés")
    np.savez_compressed(d / "pieces.npz", etiquettes=final, noms=np.array(noms))
    np.savez_compressed(d / "maillages.npz", **{f"{n}/{q}": a for n, (v, f, c) in maillages.items()
                                                for q, a in (("v", v), ("t", f), ("comble", c))})


if __name__ == "__main__":
    main(*sys.argv[1:3])
