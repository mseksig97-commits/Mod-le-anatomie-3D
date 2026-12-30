"""Reporte les formes écartées dans les fichiers de travail. appliquer.py <ec.npz> <finis.npz> <autres_m.npz> <autres_page_m.npz>"""
import sys,json,numpy as np
E=dict(np.load(sys.argv[1]));J=json.load(open(sys.argv[2][:-4]+'.json'))
R=dict(np.load("rest.npz"))
for i,f in enumerate(sys.argv[2:]):
    q=dict(np.load(f));k=[x for x in q if x in E]
    if i==0:q.update(R)                                                 # tendons remis : maillage remplacé
    for x in k:
        assert q[x].shape==E[x].shape,x;q[x]=E[x]
        if i==0 and x[:-2] in J:p=E[x][q[x[:-1]+'t']].astype(float);J[x[:-2]]=round(abs(float(np.einsum('ij,ij->',p[:,0],np.cross(p[:,1],p[:,2]))))/6000,1)
    np.savez(f,**q);print(f,len(k),'pièces')
json.dump(J,open(sys.argv[2][:-4]+'.json','w'),indent=0)
