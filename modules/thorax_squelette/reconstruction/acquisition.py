"""Étape 1 : télécharge le scanner de la femme du Visible Human et l'assemble.

Chaque coupe est rééchantillonnée d'après la taille de pixel de son en-tête, qui
change avec la hauteur. Sorties : volume.npz et volume.nii.gz.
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
COUPES = range(1175, 1651)
PAS = 0.9375
EMPREINTE = "4076b534560cfbe9f038afc520d63c95de6ca28de4e45b706e893520cfc62a8b"


def lire(n):
    brut = urlopen(f"{BASE}/normalCT/c_vf{n}.fre.Z", timeout=60).read()
    texte = urlopen(f"{BASE}/normalCTHeaders/c_vf{n}.txt", timeout=60).read().decode("latin-1")
    champ = lambda nom: float(re.search(re.escape(nom) + r"[.]*: *(-?[\d.]+)", texte).group(1))
    pixels = subprocess.run(["gzip", "-dc"], input=brut, capture_output=True, check=True).stdout
    image = np.frombuffer(pixels[-512 * 512 * 2:], ">i2").reshape(512, 512).astype(np.int16)
    return brut, image, champ("Image pixel size - X"), champ("Image location")


def main(dossier):
    d = Path(dossier)
    d.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(12) as p:
        coupes = list(p.map(lire, COUPES))
    empreinte = hashlib.sha256()
    for brut, *_ in coupes:
        empreinte.update(brut)
    if empreinte.hexdigest() != EMPREINTE:
        sys.exit(f"Données différentes de celles du modèle : {empreinte.hexdigest()}")
    z = np.array([c[3] for c in coupes])
    assert (np.diff(z) == -1).all(), "coupes non jointives"
    volume = []
    for _, image, pixel, _ in coupes:
        k = PAS / pixel
        volume.append(affine_transform(image, [k, k], offset=255.5 * (1 - k), order=1, cval=0))
    uh = np.stack(volume).astype(np.int16) - 1024
    # Tableau (z, y, x) ; repère LPS : +X gauche, +Y arrière, +Z haut.
    origine = np.array([-255.5 * PAS, -255.5 * PAS, z[0]])
    pas = np.array([PAS, PAS, -1.0])
    np.savez_compressed(d / "volume.npz", uh=uh, origine=origine, pas=pas)
    ras = np.diag([-pas[0], -pas[1], pas[2], 1.0])
    ras[:3, 3] = [-origine[0], -origine[1], origine[2]]
    nib.save(nib.Nifti1Image(uh.transpose(2, 1, 0), ras), d / "volume.nii.gz")


if __name__ == "__main__":
    main(sys.argv[1])
