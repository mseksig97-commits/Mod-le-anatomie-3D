"""Relie les morceaux d'un tendon coupé par l'écartement des voisins : axe ajouté dans q3. ponts.py <finis1.npz>"""
import sys,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
from scipy.spatial import cKDTree as K
comp=lambda v,t:cc(coo_matrix((np.ones(3*len(t)),(t.ravel(),np.roll(t,1,1).ravel())),shape=(len(v),)*2),False)
F=np.load(sys.argv[1]);L=[]
for n in[k[:-2] for k in F.files if k.endswith('/v')]:
    v,t,T=F[n+'/v'].astype(float),F[n+'/t'],F[n+'/T'];q=np.load(f'q/{n}.npz');nq=comp(q['v'],q['t'])[0];c,l=comp(v,t)
    if c<=nq:continue
    s=np.bincount(l);A=[];a=l==np.argmax(s);reste=set(range(c))-{int(np.argmax(s))};info=[]
    while reste and c-len(reste)<=c-nq+0:
        best=None;k=K(v[a])
        for r in reste:
            d,i=k.query(v[l==r]);j=d.argmin()
            if best is None or d[j]<best[0]:best=(d[j],r,v[l==r][j],v[a][i[j]])
        g,r,p,o=best;reste.discard(r);b=l==r
        if g<30 and (s[r]>.01*len(v) or T[b].mean()>.4):
            cp=lambda m,x:(lambda w:w[np.linalg.norm(w-x,axis=1)<2.8].mean(0))(v[m]);x,y=cp(b,p),cp(a,o);d=(y-x)/(np.linalg.norm(y-x)+1e-9);x=x-d*2;y=y+d*2;A.append(x+(y-x)*np.linspace(0,1,int(np.linalg.norm(y-x)/.4)+2)[:,None]);info.append(round(float(g),1))
        a=a|b
    if A:
        z=dict(np.load(f'q3/{n}.npz'));z['ame']=np.concatenate([z['ame'].reshape(-1,3) if 'ame' in z else np.zeros((0,3))]+A).astype('f4');np.savez_compressed(f'q3/{n}.npz',**z);L.append(n);print(n[9:],info)
open('ponts.txt','w').write('/('+'|'.join(L)+')\\.npz')
