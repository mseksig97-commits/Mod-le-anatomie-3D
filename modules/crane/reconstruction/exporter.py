"""Scène Blender et exports, par la fonction du module thorax_squelette.

Usage : python exporter.py <dossier contenant maillages.npz> <structures.json> <dossier de sortie>
"""
import json
import runpy
import sys
from pathlib import Path

THORAX = Path(__file__).resolve().parents[2] / "thorax_squelette" / "reconstruction" / "exporter.py"
COULEURS = {"os": (.86, .79, .65), "maxilla": (.82, .73, .58), "vomer": (.78, .66, .52),
            "mandibula": (.84, .77, .63), "dens": (.95, .94, .90)}

if __name__ == "__main__":
    exporter = runpy.run_path(str(THORAX))["main"]
    exporter.__globals__["ALLEGEMENT"] = 0.15   # surfaces au pas de 0,49 mm, très denses
    # dents venues d'un autre individu : teinte bleutée, pour les distinguer de celles du sujet
    structures = json.loads(Path(sys.argv[2]).read_text())
    COULEURS = {**{s["id"]: (.72, .82, .93) for s in structures if s["id"].startswith("dens") and s["statut"] == "extrapole"},
                "processus": (.93, .89, .80), "pars": (.93, .89, .80), **COULEURS}
    exporter(*sys.argv[1:4], nom="crane", couleurs=COULEURS)
