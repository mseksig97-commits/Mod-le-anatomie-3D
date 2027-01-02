"""Scène Blender et exports, par la fonction du module thorax_squelette.

Usage : python exporter.py <dossier contenant maillages.npz> <structures.json> <dossier de sortie>
"""
import runpy
import sys
from pathlib import Path

THORAX = Path(__file__).resolve().parents[2] / "thorax_squelette" / "reconstruction" / "exporter.py"
COULEURS = {"cartilago": (.62, .74, .80), "ligamentum": (.88, .89, .88), "membrana": (.88, .89, .88), "conus": (.88, .89, .88)}
TEXTURES = dict.fromkeys(("ligamentum", "membrana", "conus"), "fibres")

if __name__ == "__main__":
    runpy.run_path(str(THORAX))["main"](*sys.argv[1:4], nom="larynx", couleurs=COULEURS, textures=TEXTURES)
