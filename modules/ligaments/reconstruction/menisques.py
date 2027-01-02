"""Ajoute les ménisques aux surfaces d'insertion, sans en faire des obstacles pour les autres ligaments."""
import sys,numpy as np
from vue import Z
def charger(p):
    D=np.load(p)
    for k in D.files:
        if k.startswith('meniscus') and k[-2:] in('/v','/t'):Z[k]=D[k]
