"""Nomme les 21 dents retenues, les allège à 18 000 triangles et les ajoute aux maillages du squelette.

Lit et écrit dans le dossier de travail donné par la variable TRAVAIL (par défaut le dossier courant).
"""
import os
B = os.environ.get("TRAVAIL", ".")
import numpy as np,fast_simplification as fs,json
P=np.load(B+'/pl.npz');Z=np.load(B+'/lisse.npz');o={k:Z[k] for k in Z.files};res={}
T={1:'incisivus_medialis',2:'incisivus_lateralis',3:'caninus',4:'premolaris_primus',5:'premolaris_secundus',6:'molaris_primus',7:'molaris_secundus'}
nom=lambda t:f"dens_{T[t%10]}_{'superior' if t<30 else 'inferior'}_{'dx' if t//10 in(1,4) else 'sn'}"
G=sorted(int(k[1:3]) for k in P.files if k[0]=='d' and k.endswith('/v'))
for t in G:
    v,k=P[f'd{t}/v'].astype(np.float32),P[f'd{t}/t'].astype(np.int32)
    q,f=fs.simplify(np.ascontiguousarray(v),np.ascontiguousarray(k),target_count=min(len(k),18000),agg=3);q,f=np.asarray(q,np.float32),np.asarray(f)
    a,b,c=(q[f[:,i]].astype(float) for i in range(3))
    if np.einsum('ij,ij->',a,np.cross(b,c))<0:f=f[:,::-1].copy()
    e=np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),1);bo=(np.unique(e,axis=0,return_counts=True)[1]!=2).sum()
    n=nom(t);assert n not in Z.files;o[n+'/v'],o[n+'/t'],o[n+'/comble']=q,f,np.zeros(len(q),bool)
    # axe mesiodistal : direction vers les voisines ; couronne = 6 mm occlusaux
    vois=[u for u in(t-1,t+1) if u in G];h=t<30;z=q[:,2];cr=q[(z-z.min()<6.5) if h else (z.max()-z<6.5)]
    # largeur minimale/maximale en plan
    A=np.radians(np.arange(0,180,2));w=np.array([np.ptp(cr[:,:2]@[np.cos(x),np.sin(x)]) for x in A])
    if len(vois):
        d=np.mean([(P[f'd{u}/v'].mean(0)-q.mean(0))*(1 if u>t else -1) for u in vois],0)[:2]
        x0=np.arctan2(d[1],d[0]);md=np.ptp(cr[:,:2]@[np.cos(x0),np.sin(x0)]);bl=np.ptp(cr[:,:2]@[-np.sin(x0),np.cos(x0)])
    ax=np.linalg.svd(q-q.mean(0),full_matrices=False)[2][0];L=np.ptp(q@ax)
    res[t]=dict(id=n,md=round(float(md),1),bl=round(float(bl),1),long=round(float(L),1),aretes_ouvertes=int(bo))
    print(t,n,len(f),res[t]['md'],res[t]['bl'],res[t]['long'],bo)
np.savez(B+'/lisse2.npz',**o);json.dump(res,open(B+'/mesures.json','w'));print(len(o)//3)
