"""Scène Blender et exports, par la fonction du module thorax_squelette.

Usage : python exporter.py <dossier contenant maillages.npz> <structures.json> <dossier de sortie>
"""
import runpy
import sys
from pathlib import Path

THORAX = Path(__file__).resolve().parents[2] / "thorax_squelette" / "reconstruction" / "exporter.py"
COULEURS = {"capsula": (.84, .82, .80), "labrum": (.72, .79, .85), "zona": (.88, .89, .88)}
TEXTURES = {"capsula": "fibres", "labrum": "lamelles", "zona": "fibres"}

if __name__ == "__main__":
    runpy.run_path(str(THORAX))["main"](*sys.argv[1:4], nom="capsules_labrums", couleurs=COULEURS, textures=TEXTURES)
