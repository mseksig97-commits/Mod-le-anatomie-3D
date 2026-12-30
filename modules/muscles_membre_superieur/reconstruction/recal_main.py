"""Recalage des os de la main : départ donné par un os déjà recalé. recal_main.py cote x0 x1 z0 z1 depart os,..."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from recal import *
from ovl import transf
if __name__=='__main__':
    c=sys.argv[1];x0,x1,z0,z1=map(int,sys.argv[2:6]);dep,O=sys.argv[6],sys.argv[7].split(',');F=carte(x0,x1,z0,z1);Z=np.load('/tmp/ep/lisse.npz');J=[]
    for o in O:
        n=f'{o}_{c}';g=Z[n+'/v'].astype(float).mean(0);D=[transf(f'{d}_{c}',g[None])[0]-g for d in dep.split(',')];J.append((n,F,(z0-1200,0,x0),list(np.mean(D,0))))
    with ProcessPoolExecutor(4) as P:R=list(P.map(un,J))
    for (n,e,p,o),j in zip(R,J):
        print(n,round(e,2),'depart',np.round(j[3],1),p.round(1),flush=True);json.dump(dict(t=p[:3].tolist(),r=(p[3:]/60).tolist(),c=o.tolist()),open(f'/tmp/mus/rec_{n}.json','w'))
