"""Étape 5 : contrôles géométriques et mesures du modèle. Écrit controle.json."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as nd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra

SEUIL_OS = 200


def topologie(t):
    a = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    _, n = np.unique(a, axis=0, return_counts=True)
    g = coo_matrix((np.ones(len(a)), (a[:, 0], a[:, 1])), shape=(t.max() + 1,) * 2)
    return int((n != 2).sum()), int(connected_components(g, directed=False)[0])


def volume(v, t):
    a, b, c = (v[t[:, i]].astype(np.float64) for i in range(3))
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)


def longueur_axe(points):
    """Longueur de la ligne moyenne d'une pièce allongée, d'une extrémité à l'autre."""
    from scipy.spatial import cKDTree
    p = points[::max(1, len(points) // 4000)]
    paires = cKDTree(p).query_pairs(4.0, output_type="ndarray")
    d = np.linalg.norm(p[paires[:, 0]] - p[paires[:, 1]], axis=1)
    g = coo_matrix((d, paires.T), shape=(len(p),) * 2).tocsr()
    def loin(i):
        r = dijkstra(g, directed=False, indices=i)
        r[~np.isfinite(r)] = -1
        return r
    r = loin(int(loin(0).argmax()))
    # Centres de sections espacées de 8 mm, plus les deux extrémités.
    bornes = np.arange(0, r.max() + 8, 8)
    centres = [p[(r >= a) & (r < a + 8)].mean(0) for a in bornes if ((r >= a) & (r < a + 8)).any()]
    ligne = np.array([p[r.argmin() if (r >= 0).all() else np.where(r == 0)[0][0]], *centres[1:-1], p[r.argmax()]])
    return float(np.linalg.norm(np.diff(ligne, axis=0), axis=1).sum())


def main(dossier):
    d = Path(dossier)
    vol, pc, mz = np.load(d / "volume.npz"), np.load(d / "pieces.npz"), np.load(d / "maillages.npz")
    origine, pas, lab = vol["origine"], vol["pas"], pc["etiquettes"]
    noms = [str(n) for n in pc["noms"]]
    boites = nd.find_objects(lab)
    lisse = nd.gaussian_filter(vol["uh"].astype(np.float32), 0.6)
    r, pts = {}, {}
    for k, n in enumerate(noms, 1):
        v, t = mz[f"{n}/v"], mz[f"{n}/t"]
        b = boites[k - 1]
        ix = np.argwhere(lab[b] == k) + [s.start for s in b]
        pts[n] = ix[:, ::-1] * pas + origine
        ouvertes, morceaux = topologie(t)
        c = pts[n].mean(0)
        e = r[n] = {"triangles": len(t), "aretes_non_variete": ouvertes, "morceaux": morceaux,
                    "volume_cm3": round(abs(volume(v, t)) / 1000, 2),
                    "centre_lps_mm": [round(float(x), 1) for x in c]}
        if n.startswith(("costa", "cartilago")):
            e["longueur_axe_mm"] = round(longueur_axe(pts[n]), 1)
        if not n.startswith(("cartilago", "processus")):
            i = ((v - origine) / pas)[:, ::-1].T
            grad = np.sqrt(sum(nd.map_coordinates(np.gradient(lisse[b], abs(pas[a]), axis=j),
                                                  i - np.array([[s.start] for s in b]), order=1) ** 2
                               for j, a in ((0, 2), (1, 1), (2, 0))))
            proche = abs(nd.map_coordinates(lisse, i, order=1) - SEUIL_OS) < 40
            e["part_surface_au_seuil"] = round(float(proche.mean()), 2)
            e["deplacement_pour_100_UH_mm"] = round(float(100 / np.median(grad[proche])), 2)
    milieu = r["corpus_sterni"]["centre_lps_mm"][0]
    ordre = [r[f"vertebra_thoracica_{n:02d}"]["centre_lps_mm"][2] for n in range(1, 13)]
    alertes = []
    for n, e in r.items():
        x = e["centre_lps_mm"][0] - milieu
        if n.endswith("_sn") and x <= 0 or n.endswith("_dx") and x >= 0:
            alertes.append(f"{n} du mauvais côté")
        if e["aretes_non_variete"] or e["morceaux"] != 1:
            alertes.append(f"{n} : {e['aretes_non_variete']} arêtes anormales, {e['morceaux']} morceaux")
    if sorted(ordre, reverse=True) != ordre:
        alertes.append("ordre des vertèbres")

    def dans_l_axe(n):
        p = pts[n]
        q = p[abs(p[:, 0] - milieu) < 3]
        haut, bas = (q[abs(q[:, 2] - z) < 2.5].mean(0) for z in (q[:, 2].max(), q[:, 2].min()))
        return round(float(np.linalg.norm(haut - bas)), 1)
    tous = np.concatenate([pts[n] for n in noms if n.startswith("costa")])
    ensemble = {"longueur_mediane_manubrium_mm": dans_l_axe("manubrium_sterni"),
                "longueur_mediane_corps_mm": dans_l_axe("corpus_sterni"),
                "largeur_maximale_des_cotes_mm": round(float(np.ptp(tous[:, 0])), 1)}
    (d / "controle.json").write_text(json.dumps(
        {"pieces": r, "ensemble": ensemble, "alertes": alertes}, ensure_ascii=False, indent=1) + "\n")
    print(ensemble, alertes, sep="\n")
    for n, e in r.items():
        print(n, e["volume_cm3"], e.get("longueur_axe_mm"), e.get("part_surface_au_seuil"),
              e.get("deplacement_pour_100_UH_mm"))


if __name__ == "__main__":
    main(sys.argv[1])
