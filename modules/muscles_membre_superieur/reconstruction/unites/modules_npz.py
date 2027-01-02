"""Un dossier par module, maillages allégés pour l'export (écart contrôlé) ; modules_npz.py <corps épais.npz> <sortie>"""
import sys,os,json,numpy as np,fast_simplification as fs
from scipy.spatial import cKDTree as K
from concurrent.futures import ProcessPoolExecutor as X
R='/home/user/Mod-le-anatomie-3D/modules/';C=dict(np.load(sys.argv[1]));B={}
for i in(12,13,14,15):B.update(np.load(f'/tmp/mus/a{i}/maillages.npz'))
def f(n):
    s=C if n+'/v' in C else B;v,t=s[n+'/v'],s[n+'/t'].astype('i4');D={}
    if n+'/T' in s:
        q=v[t].astype(float);A=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2;m=int(max(5000,A/1.1));V,F=v,t
        if m<len(t)*.9:V,F=fs.simplify(np.ascontiguousarray(v,'f4'),np.ascontiguousarray(t),target_count=m,agg=4)
        u,inv=np.unique(F,return_inverse=True);V=V[u];F=inv.reshape(-1,3);e=K(v).query(V)[0];e=np.sort(np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),1).astype(np.int64);c=np.unique(e[:,0]*(1<<32)+e[:,1],return_counts=True)[1]
        if (c!=2).any():V,F=v,t.astype('i8')
        T=s[n+'/T'][K(v).query(V)[1]];D[n+'/T']=T.astype('f4');v,t=np.asarray(V),np.asarray(F)
    D[n+'/v']=v.astype('f4');D[n+'/t']=t.astype('i4');D[n+'/comble']=np.zeros(len(v),bool);return D
if __name__=='__main__':
    for m in('muscles_membre_superieur','muscles_tronc_epaule','muscles_membre_inferieur','muscles_tronc','muscles_tete_cou'):
        N=[s['id'] for s in json.load(open(R+m+'/structures.json')) if not s.get('groupe')];O={}
        with X(4) as e:
            for D in e.map(f,N,chunksize=2):O.update(D)
        os.makedirs(f'{sys.argv[2]}/{m}',exist_ok=True);np.savez(f'{sys.argv[2]}/{m}/maillages.npz',**O);print(m,len(N),sum(len(O[n+'/t']) for n in N))
