"""Scène Blender et exports, par la fonction du module thorax_squelette.

Usage : python exporter.py <dossier contenant maillages.npz> <structures.json> <dossier de sortie>
"""
import runpy
import sys
from pathlib import Path

THORAX = Path(__file__).resolve().parents[2] / "thorax_squelette" / "reconstruction" / "exporter.py"
COULEURS = {"musculus": (.52, .12, .09), "venter": (.52, .12, .09), "platysma": (.52, .12, .09), "galea": (.86, .84, .78), "tendines": (.86, .84, .78), "musculus": (.52, .12, .09), "tendo": (.86, .84, .78), "lamina": (.86, .84, .78), "linea": (.86, .84, .78), "intersectiones": (.86, .84, .78), "centrum": (.86, .84, .78), "diaphragma": (.52, .12, .09), "fascia": (.80, .78, .74), "septum": (.84, .82, .78), "aponeurosis": (.86, .84, .78), "retinaculum": (.86, .84, .78), "tractus": (.86, .84, .78), "musculi": (.52, .12, .09)}

if __name__ == "__main__":
    runpy.run_path(str(THORAX))["main"](*sys.argv[1:4], nom="muscles_tete_cou", couleurs=COULEURS)
