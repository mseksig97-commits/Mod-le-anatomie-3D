"""Étape 1 : assemble le scanner du corps entier de la femme du Visible Human.

Le scanner a été fait en deux séries, coupées au milieu des fémurs. La seconde est
recalée sur la première (voir RECALAGE et README.md). Même repère LPS que le module
thorax_squelette. Sorties : volume.npz, cou.nii.gz, bassin.nii.gz et bas.nii.gz.
Courtesy of the U.S. National Library of Medicine.
"""
import hashlib
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import nibabel as nib
import numpy as np
from scipy.ndimage import affine_transform

BASE = "https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/radiological"
HAUT, BAS = range(1101, 1986), range(1986, 2735)
PAS = 0.9375
EMPREINTE = "d8206f3251ffe92f2a87b725a0f0ab94782f463080ceb1aabdc2a7fbaaa8dd0f"
# Mesuré sur les deux diaphyses fémorales de part et d'autre de la coupure :
# l'écart entre fémurs montre qu'il manque 1,9 mm, donc une coupe ; elle est interpolée.
RECALAGE = {"angle_deg": 0.39, "translation_px": (-6.3, 4.1), "centre_px": (252.2, 245.5),
            "coupes_manquantes": 1}


PARTIES = {"cou": (0, 420), "bassin": (330, 885), "bas": (885, 1635)}


def lire(n):
    brut = urlopen(f"{BASE}/normalCT/c_vf{n}.fre.Z", timeout=60).read()
    texte = urlopen(f"{BASE}/normalCTHeaders/c_vf{n}.txt", timeout=60).read().decode("latin-1")
    champ = lambda nom: float(re.search(re.escape(nom) + r"[.]*: *(-?[\d.]+)", texte).group(1))
    pixels = subprocess.run(["gzip", "-dc"], input=brut, capture_output=True, check=True).stdout
    image = np.frombuffer(pixels[-512 * 512 * 2:], ">i2").reshape(512, 512).astype(np.int16)
    return (hashlib.sha256(brut).digest(), image, champ("Image pixel size - X"),
            champ("Image location"))


def reechantillonner(image, pixel, recaler=False):
    """Vers la grille commune, en une seule interpolation. Coordonnées (y, x)."""
    k = PAS / pixel
    rot, decalage = np.eye(2), np.zeros(2)
    if recaler:
        a = np.radians(RECALAGE["angle_deg"])
        c = np.array(RECALAGE["centre_px"][::-1])
        t = np.array(RECALAGE["translation_px"][::-1])
        rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])   # grille -> série
        decalage = c - rot @ (c + t)
    return affine_transform(image, k * rot, offset=k * (decalage - 255.5) + 255.5, order=1, cval=0)


def ecrire_nifti(uh, z0, chemin):
    ras = np.diag([-PAS, -PAS, -1.0, 1.0])
    ras[:3, 3] = [255.5 * PAS, 255.5 * PAS, z0]
    nib.save(nib.Nifti1Image(uh.transpose(2, 1, 0), ras), chemin)


def main(dossier):
    d = Path(dossier)
    d.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(12) as p:
        haut, bas = list(p.map(lire, HAUT)), list(p.map(lire, BAS))
    empreinte = hashlib.sha256(b"".join(c[0] for c in haut + bas)).hexdigest()
    if empreinte != EMPREINTE:
        sys.exit(f"Données différentes de celles du modèle : {empreinte}")
    for serie in (haut, bas):
        assert (np.diff([c[3] for c in serie]) == -1).all(), "coupes non jointives"
    h = np.stack([reechantillonner(i, p) for _, i, p, _ in haut])
    b = np.stack([reechantillonner(i, p, recaler=True) for _, i, p, _ in bas])
    milieu = ((h[-1].astype(np.int32) + b[0]) // 2).astype(np.int16)[None]
    uh = np.concatenate([h, milieu, b]) - 1024
    z0 = haut[0][3]
    np.savez_compressed(d / "volume.npz", uh=uh, pas=np.array([PAS, PAS, -1.0]),
                        origine=np.array([-255.5 * PAS, -255.5 * PAS, z0]))
    for nom, (a, b) in PARTIES.items():      # le réseau dépasse 15 Go de mémoire sur le corps entier
        ecrire_nifti(uh[a:b], z0 - a, d / f"{nom}.nii.gz")


if __name__ == "__main__":
    main(sys.argv[1])
