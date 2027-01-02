"""Contrôles géométriques de chaque muscle, sans rendu : fermeture, faces dupliquées ou nulles, normales, morceaux, auto-intersections, collisions entre muscles et avec les os.
grille.py <maillages.npz> <sortie.json> [filtre]"""
import sys,re,json,numpy as np,open3d as o3d
from concurrent.futures import ProcessPoolExecutor
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
from champ import scene
C=dict(np.load(sys.argv[1]));O=dict(np.load('/tmp/ep/lisse.npz'));N=[k[:-2] for k in C if k.endswith('/v') and re.search(sys.argv[3] if len(sys.argv)>3 else '^(muscul|venter)',k)]
BX={n:(C[n+'/v'].min(0),C[n+'/v'].max(0)) for n in N};BO={k[:-2]:(O[k].min(0),O[k].max(0)) for k in O if k.endswith('/v')}
def prof(v,V,T):
    """profondeur maximale et part des points de v situés dans (V,T)"""
    lo,hi=V.min(0),V.max(0);j=((v>lo)&(v<hi)).all(1)
    if not j.any():return 0.,0.
    s=scene([(V,T)]);p=o3d.core.Tensor(v[j].astype('f4'));o=s.compute_occupancy(p,nsamples=3).numpy()>.5
    if not o.any():return 0.,0.
    d=s.compute_distance(o3d.core.Tensor(v[j][o].astype('f4'))).numpy();return float(d.max()),float((d>.5).sum()/len(v))
def un(n):
    v,t=C[n+'/v'].astype(float),C[n+'/t'];R={};q=v[t];nn=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]);A=np.linalg.norm(nn,axis=1)/2
    e=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]).astype(np.int64);es=np.sort(e,1);_,c=np.unique(es[:,0]*(1<<32)+es[:,1],return_counts=True);_,co=np.unique(e[:,0]*(1<<32)+e[:,1],return_counts=True)
    R['aretes_ouvertes']=int((c==1).sum());R['aretes_non_varietes']=int((c>2).sum());R['aretes_mal_orientees']=int((co>1).sum());R['faces_dupliquees']=int(len(t)-len(np.unique(np.sort(t,1),axis=0)));R['faces_nulles']=int((A<1e-6).sum())
    vol=float(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6000);R['volume_cm3']=round(abs(vol),1);R['normales_vers_exterieur']=vol>0;R['morceaux']=int(cc(coo_matrix((np.ones(len(e)),e.T),shape=(len(v),)*2),False)[0])
    # auto-intersections : une arête qui traverse une face sans sommet commun
    s=scene([(v,t)]);u=np.unique(es,axis=0);a,b=v[u[:,0]],v[u[:,1]];l=np.linalg.norm(b-a,axis=1,keepdims=True)+1e-9;d=(b-a)/l;r=s.list_intersections(o3d.core.Tensor(np.concatenate([a,d],1).astype('f4')));ri,pi,th=r['ray_ids'].numpy(),r['primitive_ids'].numpy(),r['t_hit'].numpy();k=(th>1e-3)&(th<l[ri,0]-1e-3);ri,pi=ri[k],pi[k];tr=t[pi];com=((tr==u[ri,0:1])|(tr==u[ri,1:2])).any(1);R['auto_intersections']=int(len(np.unique(pi[~com])))
    vs=v[::max(1,len(v)//6000)];h=[]
    for m in N:
        if m!=n and (BX[m][0]<BX[n][1]).all() and (BX[m][1]>BX[n][0]).all():
            x,y=prof(vs,C[m+'/v'].astype(float),C[m+'/t'])
            if x>.5:h.append([m,round(x,1),round(100*y,1)])
    R['collisions_muscles']=sorted(h,key=lambda x:-x[1]);h=[]
    for m,(lo,hi) in BO.items():
        if (lo<BX[n][1]).all() and (hi>BX[n][0]).all():
            x,y=prof(vs,O[m+'/v'].astype(float),O[m+'/t'])
            if x>.5:h.append([m,round(x,1),round(100*y,1)])
    R['collisions_os']=sorted(h,key=lambda x:-x[1]);return n,R
if __name__=='__main__':
    with ProcessPoolExecutor(4) as X:R=dict(X.map(un,N,chunksize=2))
    json.dump(R,open(sys.argv[2],'w'),ensure_ascii=False,indent=0);print(len(R),'muscles')
    for k in('aretes_ouvertes','aretes_non_varietes','aretes_mal_orientees','faces_dupliquees','faces_nulles','auto_intersections'):print(k,sum(r[k]>0 for r in R.values()),'muscles, total',sum(r[k] for r in R.values()),[(n,r[k]) for n,r in sorted(R.items(),key=lambda x:-x[1][k])[:4] if r[k]])
    print('normales inversées',[n for n,r in R.items() if not r['normales_vers_exterieur']],'morceaux > 1',[(n,r['morceaux']) for n,r in R.items() if r['morceaux']>1][:20])
    for k in('collisions_muscles','collisions_os'):
        c=sorted(((x[1],x[2],n,x[0]) for n,r in R.items() for x in r[k]),reverse=True);print(k,'> 0,5 mm',len(c),'> 1 mm',sum(x[0]>1 for x in c),'> 2 mm',sum(x[0]>2 for x in c));print(c[:14])
