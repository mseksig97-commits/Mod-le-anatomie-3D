"""Étape 6 : scène Blender et exports, par la fonction du module thorax_squelette.

Usage : python exporter.py <dossier de travail> <structures.json> <dossier de sortie>
"""
import runpy
import sys
from pathlib import Path

THORAX = Path(__file__).resolve().parents[2] / "thorax_squelette" / "reconstruction" / "exporter.py"
OS = (.84, .77, .63)
COULEURS = {"vertebra": (.78, .70, .55), "os": OS, "phalanx": (.88, .82, .69),
            **dict.fromkeys(("femur", "tibia", "fibula", "patella", "talus", "calcaneus",
                             "humerus", "radius", "ulna", "scapula", "clavicula"), OS)}

if __name__ == "__main__":
    exporter = runpy.run_path(str(THORAX))["main"]
    exporter(*sys.argv[1:4], nom="squelette_tronc_membres", couleurs=COULEURS)
