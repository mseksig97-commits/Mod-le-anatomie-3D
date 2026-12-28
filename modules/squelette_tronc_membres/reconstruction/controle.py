"""Étape 5 : contrôles géométriques et mesures. Écrit controle.json.

Usage : controle.py <dossier de travail>. Réutilise les fonctions du module thorax_squelette.
Les longueurs sont prises sur la surface détaillée : plus grande distance entre deux points,
sauf indication contraire dans le nom de la mesure.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as nd
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist, squareform

ICI = Path(__file__).resolve().parent
THORAX = ICI.parents[1] / "thorax_squelette" / "reconstruction"
sys.path.insert(0, str(THORAX))
from controle import topologie, volume  # noqa: E402

SEUIL_OS = 200
TRONQUES = {f"{os}_{c}" for os in ("humerus", "radius", "ulna") for c in ("dx", "sn")}
LONGS = ("femur", "tibia", "fibula", "humerus", "radius", "ulna", "clavicula", "patella", "os_metacarpi",
         "os_metatarsi", "phalanx", "talus", "calcaneus", "os_coxae", "scapula")


def longueur_maximale(v):
    p = v[ConvexHull(v).vertices].astype(np.float64)
    d = squareform(pdist(p))
    return float(d.max())


def main(dossier):
    d = Path(dossier)
    vol, mz = np.load(d / "volume.npz"), np.load(d / "maillages.npz")
    origine, pas = vol["origine"], vol["pas"]
    uh = np.load(d / "uh_corrige.npy", mmap_mode="r")
    noms = list(dict.fromkeys(k.split("/")[0] for k in mz.files))
    r, alertes = {}, []
    for n in noms:
        v, t = mz[f"{n}/v"], mz[f"{n}/t"]
        ouvertes, morceaux = topologie(t)
        c = v.mean(0)
        e = r[n] = {"triangles": len(t), "aretes_non_variete": ouvertes, "morceaux": morceaux,
                    "volume_cm3": round(abs(volume(v, t)) / 1000, 2),
                    "centre_lps_mm": [round(float(x), 1) for x in c]}
        if n.startswith(LONGS):
            nom = "longueur_visible_mm" if n in TRONQUES else "longueur_maximale_mm"
            e[nom] = round(longueur_maximale(v), 1)
        # Écart de la surface au seuil et sensibilité au choix du seuil.
        i = ((v - origine) / pas)[:, ::-1]
        a = np.maximum(np.floor(i.min(0)).astype(int) - 4, 0)
        z = np.ceil(i.max(0)).astype(int) + 5
        champ = nd.gaussian_filter(uh[a[0]:z[0], a[1]:z[1], a[2]:z[2]].astype(np.float32), 0.6)
        q = (i - a)[::3].T
        grad = np.sqrt(sum(nd.map_coordinates(np.gradient(champ, abs(pas[2 - j]), axis=j), q, order=1) ** 2
                           for j in range(3)))
        proche = abs(nd.map_coordinates(champ, q, order=1) - SEUIL_OS) < 40
        e["part_surface_au_seuil"] = round(float(proche.mean()), 2)
        e["deplacement_pour_100_UH_mm"] = round(float(100 / np.median(grad[proche])), 2)
        if ouvertes or (morceaux != 1 and n not in TRONQUES):
            alertes.append(f"{n} : {ouvertes} arêtes anormales, {morceaux} morceaux")
    milieu = r["os_sacrum"]["centre_lps_mm"][0]
    for n in noms:
        autre = n[:-3] + ("_dx" if n.endswith("_sn") else "_sn")     # les gros orteils touchent la ligne médiane
        x = r[n]["centre_lps_mm"][0] - (r[autre]["centre_lps_mm"][0] if autre in r else milieu)
        if n.endswith("_sn") and x <= 0 or n.endswith("_dx") and x >= 0:
            alertes.append(f"{n} du mauvais côté")
    rachis = [f"vertebra_cervicalis_{n}" for n in range(1, 8)] + [
        f"vertebra_lumbalis_{n}" for n in range(1, 7)] + ["os_sacrum", "os_coccygis"]
    hauteurs = [r[n]["centre_lps_mm"][2] for n in rachis]
    if sorted(hauteurs, reverse=True) != hauteurs:
        alertes.append("ordre du rachis")
    # Droite contre gauche, sur les os entiers.
    asymetries = {}
    for n in noms:
        if n.endswith("_sn") and n not in TRONQUES and n[:-3] + "_dx" in r:
            a, b = r[n], r[n[:-3] + "_dx"]
            asymetries[n[:-3]] = {"volume_dx_sur_sn": round(b["volume_cm3"] / a["volume_cm3"], 2)}
            if "longueur_maximale_mm" in a:
                asymetries[n[:-3]]["longueur_dx_moins_sn_mm"] = round(
                    b["longueur_maximale_mm"] - a["longueur_maximale_mm"], 1)
    (d / "controle.json").write_text(json.dumps(
        {"pieces": r, "asymetries": asymetries, "alertes": alertes}, ensure_ascii=False, indent=1) + "\n")
    print(len(noms), "pièces ; alertes :", alertes)
    for n, e in r.items():
        print(n, e["volume_cm3"], e.get("longueur_maximale_mm", e.get("longueur_visible_mm", "")),
              e["part_surface_au_seuil"], e["deplacement_pour_100_UH_mm"])


if __name__ == "__main__":
    main(sys.argv[1])
