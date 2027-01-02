"""Allège les pièces d'os reconstitué et les ajoute au modèle.

Dossier de travail : variable TRAVAIL (par défaut le dossier courant).
"""
import os
B_ = os.environ.get("TRAVAIL", ".")
import numpy as np,fast_simplification as fs,sys
A=np.load(B_+'/alv.npz');N={'processus_alveolaris_maxillae_dx':60000,'processus_alveolaris_maxillae_sn':60000,'processus_alveolaris_mandibulae':90000};new={}
for k,c in N.items():
    v,t=fs.simplify(A[k+'/v'].astype('f4'),A[k+'/t'].astype('i4'),target_count=c,agg=4);n=k.replace('processus_alveolaris_mandibulae','pars_alveolaris_mandibulae')
    v,t=np.asarray(v),np.asarray(t);x=v[t].astype(float);print(n,len(t),'cm3',round(np.einsum('ij,ij->',x[:,0],np.cross(x[:,1],x[:,2]))/6000,2))
    new[n+'/v'],new[n+'/t'],new[n+'/comble']=v.astype('f4'),t.astype('i4'),np.zeros(len(v),bool)
for f in('lisse','tout'):
    Z=np.load(B_+f'/{f}-257.npz');np.savez(B_+f'/{f}.npz',**{k:Z[k] for k in Z.files},**new)
