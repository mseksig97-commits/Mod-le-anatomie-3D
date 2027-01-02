"""Étape 1 : os symétriques. Pour chaque os, moyenne de forme et de position entre lui-même et le miroir de son homologue (ou de lui-même s'il est médian).
sym1.py : écrit os1.npz (os droits et médians, repère symétrique) et champ.npz (déplacements en des points des os)"""
import numpy as np,re,json,sys
from scipy.spatial import cKDTree as K
from scipy.linalg import logm,expm
from concurrent.futures import ProcessPoolExecutor as X
O=dict(np.load('/tmp/ep/lisse.npz'));M=np.array([-1.,1,1]);N=[k[:-2] for k in O if k.endswith('/v')]
BRAS=re.compile('humerus|ulna|radius|os_(scaph|lunat|triq|pisi|trapez|capit|hamat|metacarpi)|manus|sesamoideum_(pollicis|indicis|digiti_minimi)')
SUIT=re.compile('^dens|lacrimale|palatinum|concha|nasale|vomer|ethmoid|sesamoid|pars_alveolaris|ossic')
def icp(a,b,n=60):
    H=np.eye(4);T=K(b)
    for i in range(n):
        p=a@H[:3,:3].T+H[:3,3];d,j=T.query(p);s=d<=np.percentile(d,85);q=b[j][s];p=p[s];pc,qc=p.mean(0),q.mean(0);U,_,V=np.linalg.svd((p-pc).T@(q-qc));R=V.T@np.diag([1,1,np.sign(np.linalg.det(V.T@U.T))])@U.T;h=np.eye(4);h[:3,:3]=R;h[:3,3]=qc-R@pc;H=h@H
        if np.linalg.norm(h-np.eye(4))<1e-6:break
    return H
ap=lambda H,v:v@H[:3,:3].T+H[:3,3]
def souple(v,b1,cib,ech):
    """moitié du déplacement souple qui amène b1 (échantillon) sur cib ; appliqué à v"""
    L=np.ptp(b1,0).max();u=np.zeros(b1.shape);rng=np.random.default_rng(0);T=K(cib);c=b1[rng.choice(len(b1),min(len(b1),350),replace=False)];out=np.zeros(v.shape)
    for f in(.35,.2,.12):
        s=max(f*L,4.);p=b1+u;d,j=T.query(p);T2=K(p);d2,i2=T2.query(cib[::3]);r=np.concatenate([cib[j]-p,(cib[::3]-p[i2])]);x=np.concatenate([b1,b1[i2]]);dd=np.concatenate([d,d2]);w=1/(1+(dd/(np.median(dd)*3+.3))**2)
        g=lambda q:np.exp(-((q[:,None]-c[None])**2).sum(2)/(2*s*s));G=g(x);A=G.T@(G*w[:,None])+np.eye(len(c))*.02*len(x)/100;W=np.linalg.solve(A,G.T@(r*w[:,None]))
        u+=g(b1)@W
        for i in range(0,len(v),20000):out[i:i+20000]+=g(v[i:i+20000])@W
    return out*.5
def un(n):
    v=O[n+'/v'].astype(float);m=n[:-2]+'sn' if n.endswith('_dx') else n;w=O[m+'/v'].astype(float)*M;rng=np.random.default_rng(1);a=v[rng.choice(len(v),min(len(v),2500),replace=False)];b=w[rng.choice(len(w),min(len(w),9000),replace=False)]
    S=icp(a,b);H=np.real(expm(logm(S)/2));r=np.degrees(np.arccos(np.clip((np.trace(S[:3,:3])-1)/2,-1,1)))
    b1=ap(H,a);cib=ap(np.linalg.inv(H),b);z=ap(H,v);z+=souple(z,b1,cib,None);d=K(z*(M if m==n else 1)).query(z[::50])[0] if m==n else np.zeros(1)
    return n,z,H,round(float(np.linalg.norm(ap(S,a)-a,axis=1).mean()),1),round(float(r),1),round(float(np.percentile(d,95)),2)
def groupe(nm):
    """plusieurs os d'un seul tenant (crâne, sternum) : un seul recalage pour l'ensemble"""
    noms=nm;hom=[n[:-2]+'sn' if n.endswith('_dx') else n for n in noms];rng=np.random.default_rng(1);pick=lambda v,k:v[rng.choice(len(v),min(len(v),k),replace=False)]
    a=np.concatenate([pick(O[n+'/v'].astype(float),900) for n in noms]);b=np.concatenate([pick(O[n+'/v'].astype(float)*M,2500) for n in hom])
    S=icp(a,b);H=np.real(expm(logm(S)/2));b1=ap(H,a);cib=ap(np.linalg.inv(H),b);out=[]
    V=[ap(H,O[n+'/v'].astype(float)) for n in noms];k=np.cumsum([0]+[len(v) for v in V]);dz=souple(np.concatenate(V),b1,cib,None)
    return [(n,V[i]+dz[k[i]:k[i+1]],H) for i,n in enumerate(noms)],round(float(np.linalg.norm(ap(S,a)-a,axis=1).mean()),1)
import csv
CRN={s['id'] for s in json.load(open('/home/user/Mod-le-anatomie-3D/modules/crane/structures.json')) if s['id'] in N}
BASC={n for n in CRN if 'mandib' in n or 'hyoid' in n or 'inferior_' in n and n.startswith('dens') or 'malleus' in n and 0}
if __name__=='__main__':
    G1=[n for n in N if n in CRN-BASC and not n.endswith('_sn')];G2=['manubrium_sterni','corpus_sterni','processus_xiphoideus'];G3=[n for n in N if n in BASC and 'hyoid' not in n and not n.endswith('_sn')];GR=set(G1+G2+G3)
    L=[n for n in N if not n.endswith('_sn') and not BRAS.search(n) and not SUIT.search(n) and n!='phalanx_media_distalis_pedis_5_dx' and n not in GR];R={};HH={}
    with X(4) as e:
        for g,m in e.map(groupe,[G1,G2,G3]):
            print('groupe',len(g),g[0][0],m,'mm');
            for n,z,H in g:R[n]=z;HH[n]=H.tolist()
        for n,z,H,a,b,c in e.map(un,L,chunksize=2):R[n]=z;HH[n]=H.tolist();print(n,'écart moyen',a,'mm, rotation',b,'°, asymétrie restante',c,flush=True)
    Hs=np.array(HH['scapula_dx'])
    for n in N:
        if n.endswith('_dx') and BRAS.search(n):R[n]=ap(Hs,O[n+'/v'].astype(float))
    np.savez('/tmp/sy/os1.npz',**R);json.dump(HH,open('/tmp/sy/H.json','w'))
    from scipy.spatial import cKDTree
    P=[];D=[]
    for n in R:
        v=O[n+'/v'].astype(float);i=np.random.default_rng(2).choice(len(v),min(len(v),6000),replace=False);P.append(v[i]);D.append(R[n][i]-v[i])
    np.savez('/tmp/sy/champ.npz',p=np.concatenate(P),d=np.concatenate(D));print('suiveurs',[n for n in N if not n.endswith('_sn') and n not in R])
