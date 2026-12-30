"""Champ de distance de chaque muscle, limité par les os, pour finir.py. volumiser.py <dossier> <sortie>"""
import sys,glob,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
from champ import *
H=.8;O=dict(np.load('/tmp/ep/lisse.npz'))
def un(a):
    f,o=a;z=dict(np.load(f));v,t=z['v'].astype(float),z['t'];lo=v.min(0)-5;n=np.ceil((v.max(0)+5-lo)/H).astype(int);F=champ(scene([(v,t)]),lo,n,H,b=5.)
    B=[(O[k],O[k[:-1]+'t']) for k in O if k.endswith('/v') and (O[k].max(0)>v.min(0)-2).all() and (O[k].min(0)<v.max(0)+2).all()]
    if B:
        q=np.argwhere(F>-1.5)
        for b,u in B:
            j=q[((q*H+lo>b.min(0)-1)&(q*H+lo<b.max(0)+1)).all(1)]
            if len(j):F[tuple(j.T)]=np.minimum(F[tuple(j.T)],-dist(scene([(b,u)]),j*H+lo,1)+.1)
    np.savez_compressed(f'{o}/{os.path.basename(f)}',v=z['v'],t=t,T=z['T'],p=z['p'],lo=lo,f=(F*16).round().astype('i1') if 0 else F.astype('f2'));return os.path.basename(f)
if __name__=='__main__':
    os.makedirs(sys.argv[2],exist_ok=True);L=[f for f in glob.glob(sys.argv[1]+'/*.npz')];k,n=(int(x) for x in (sys.argv[3] if len(sys.argv)>3 else '0/1').split('/'));L=sorted(L,key=lambda f:-os.path.getsize(f))[k::n];L=[f for f in L if not os.path.exists(f'{sys.argv[2]}/{os.path.basename(f)}')]
    with ProcessPoolExecutor(4) as X:
        for i,_ in enumerate(X.map(un,[(f,sys.argv[2]) for f in L])):pass
    print(len(L))
