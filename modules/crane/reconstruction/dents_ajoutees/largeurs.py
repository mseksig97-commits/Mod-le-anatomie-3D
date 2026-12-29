"""Largeur mésiodistale entre points de contact, comparée à soundarya_2021.

Lit et écrit dans le dossier de travail donné par la variable TRAVAIL (par défaut le dossier courant).
"""
import os
B = os.environ.get("TRAVAIL", ".")
import numpy as np,json
from scipy.spatial import cKDTree as K
D=np.load(B+'/donneur2.npz');R=json.load(open(B+'/mesures.json'));S=(.3125,)
pub={11:(7.19,1.32),13:(6.91,.79),16:(8.75,1.40),36:(9.02,1.57),31:(4.99,.63),33:(6.07,1.05)}
def ct(a,b):
    a,b=D[f'd{a}/v'],D[f'd{b}/v'];d,i=K(b).query(a);k=d<d.min()+.15;return (a[k].mean(0)+b[i[k]].mean(0))/2
for t in [11,12,13,14,15,16,17,21,22,23,24,25,26,27,31,32,33,34,35,36,37,41,42,43,44,45,46,47]:
    m=(t+10 if t in(11,31) else t-10) if t%10==1 else t-1
    e=np.linalg.norm(ct(t,m)-ct(t,t+1));b=pub.get(t if t in pub else {21:11,23:13,26:16,46:36,41:31,43:33}.get(t))
    if str(t) in R:R[str(t)]['md']=round(float(e),1)
    print(t,'MD %.1f'%e,'' if not b else 'publie %.2f+-%.2f z=%.1f'%(*b,(e-b[0])/b[1]))
json.dump(R,open(B+'/mesures.json','w'))
