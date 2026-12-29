"""Scène Blender et exports, par la fonction du module thorax_squelette.

Usage : python exporter.py <dossier contenant maillages.npz> <structures.json> <dossier de sortie>
"""
import runpy
import sys
from pathlib import Path

THORAX = Path(__file__).resolve().parents[2] / "thorax_squelette" / "reconstruction" / "exporter.py"
COULEURS = {"capsula": (.84, .82, .80)}
TEXTURES = {"capsula": "fibres"}

if __name__ == "__main__":
    runpy.run_path(str(THORAX))["main"](*sys.argv[1:4], nom="capsules_petites_articulations", couleurs=COULEURS, textures=TEXTURES)
