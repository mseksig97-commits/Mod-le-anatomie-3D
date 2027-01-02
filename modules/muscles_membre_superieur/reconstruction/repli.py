"""Repli : os dont le recalage propre échoue, portés par le mouvement rigide moyen d'os voisins bien recalés. repli.py cote voisins os,..."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from ovl import transf
from scipy.spatial.transform import Rotation as Ro
Z=np.load('/tmp/ep/lisse.npz');c,D,O=sys.argv[1],sys.argv[2].split(','),sys.argv[3].split(',')
A=[Z[f'{d}_{c}/v'].astype(float) for d in D];B=[transf(f'{d}_{c}',a) for d,a in zip(D,A)];A,B=np.concatenate(A),np.concatenate(B)
a,b=A.mean(0),B.mean(0);U,S,V=np.linalg.svd((A-a).T@(B-b));R=(U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V).T;print('reste',np.abs((A-a)@R.T+b-B).max().round(2))
for o in O:
    n=f'{o}_{c}';g=Z[n+'/v'].astype(float).mean(0);json.dump(dict(t=((g-a)@R.T+b-g).tolist(),r=Ro.from_matrix(R).as_rotvec().tolist(),c=g.tolist(),repli=D),open(f'rec_{n}.json','w'))
