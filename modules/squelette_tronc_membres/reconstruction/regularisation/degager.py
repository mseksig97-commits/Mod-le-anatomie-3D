"""Reprise : ce qui entre encore dans un os est dégagé sans refaire tout le suivi. degager.py <anciens.npz> <actuels.npz> <sortie>"""
import sys;ARG=sys.argv[:];sys.argv=['s','/mnt/project-files/squelette/donnees-de-travail/os-avant-regularisation.npz','/tmp/ep/lisse.npz','/tmp/ct/n']
sys.path.insert(0,'/tmp/ct');from suivre_os import *
from ai import ai
import time
o,z=np.load(ARG[1]),dict(np.load(ARG[2]));N=[k for k in z if k.endswith('/v') and not k.endswith('_sn/v') and k in o.files and o[k].shape==z[k].shape]
def f(k):
    v,x=o[k].astype(float),z[k].astype(float)
    if np.abs(v-x).max()<.05:return k,x,None
    y=degager(v,x);t=z[k[:-1]+'t']
    return k,y,(k[8:-2],round(float(np.linalg.norm(y-x,axis=1).max()),1),ai(x,t),ai(y,t))
from concurrent.futures import ThreadPoolExecutor as X
with X(4) as ex:R=list(ex.map(f,N))
L=[]
for k,y,i in R:
    if i is None:continue
    if i[1]>0:L.append(i)
    z[k]=y.astype('f4')
    if k.endswith('_dx/v') and k[:-4]+'sn/v' in z:z[k[:-4]+'sn/v']=(y*[-1,1,1]).astype('f4')
np.savez(ARG[3],**z);print(len(L),'ai',sum(i[2] for i in L),sum(i[3] for i in L),sorted(L,key=lambda i:-i[1])[:12],[i for i in L if i[3]>i[2]+2])
