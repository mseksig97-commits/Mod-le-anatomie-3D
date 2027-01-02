"""Contacts entre os : contacts.py <os avant> <os lissés> <sortie>. Un sommet lissé qui entre dans un os voisin, plus qu'à l'origine,
est repoussé vers l'intérieur de son propre os, en pente douce ; en dernier recours il revient à sa place d'origine. L'intérieur est établi par lancer de rayons (unanimité sur trois directions), pas par la normale la plus proche."""
import sys,time,numpy as np,bpy
from mathutils.bvhtree import BVHTree
from mathutils import Vector as Ve
EX=('dens','processus_alv','pars_alv');DIR=[Ve(d).normalized() for d in((.31,.52,.79),(-.67,.21,-.71),(.11,-.93,.35))]
FIXES=('os_frontale','os_parie','os_occip','os_sphen','os_temp','os_ethm','maxilla','os_zyg','os_palat','os_nasale','os_lacri','vomer','mandibula','os_hyo')   # crâne : non modifié
A=np.load(sys.argv[1]);B=dict(np.load(sys.argv[2]));N=[k[:-2] for k in A.files if k.endswith('/v') and not k.startswith(EX)]
T={n:A[n+'/t'].tolist() for n in N};V0={n:A[n+'/v'].astype(float) for n in N};V={n:B[n+'/v'].astype(float) for n in N}
def impair(b,p,d):
    k=0;o=p
    while k<60:
        q=b.ray_cast(o,d)
        if q[0] is None:break
        k+=1;o=q[0]+d*1e-4
    return k&1
def prof(b,P):
    r=np.zeros(len(P))
    for i,p in enumerate(P):
        p=Ve(p)
        if all(impair(b,p,d) for d in DIR):r[i]=b.find_nearest(p)[3]
    return r
def normales(v,t):
    c=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);n=np.stack([sum(np.bincount(t[:,j],c[:,i],len(v)) for j in range(3)) for i in range(3)],1);s=np.sign(np.einsum('ij,ij->',v[t[:,0]]-v[0],c));return s*n/np.linalg.norm(n,axis=1)[:,None].clip(1e-12)
def adoucir(x,t,k):
    for _ in range(k):
        s=np.zeros(len(x));c=np.zeros(len(x))
        for a,b in((0,1),(1,2),(2,0),(1,0),(2,1),(0,2)):s+=np.bincount(t[:,a],x[t[:,b]],len(x));c+=np.bincount(t[:,a],minlength=len(x))
        x=.5*x+.5*s/np.maximum(c,1)
    return x
boite=lambda v:(v.min(0),v.max(0))
def une(n):
    o={};V,b,bb,Q=G
    for m in N:
        if m==n or (Q is not None and n not in Q and m not in Q) or not((bb[n][0]<bb[m][1]).all() and (bb[m][0]<bb[n][1]).all()):continue
        k=np.where(((V[n]>bb[m][0])&(V[n]<bb[m][1])).all(1))[0]
        # seuls comptent les sommets proches de la surface voisine
        k=np.array([i for i in k if b[m].find_nearest(Ve(V[n][i]),4.)[0] is not None],int)
        if len(k):
            p=prof(b[m],V[n][k]);z=p>0
            if z.any():o[n,m]=(k[z],p[z])
    return o
def passe(V,b,Q=None,vieux=None):
    global G
    from multiprocessing import get_context
    G=(V,b,{n:boite(v) for n,v in V.items()},Q);o={} if Q is None else {k:x for k,x in vieux.items() if k[0] not in Q and k[1] not in Q}
    with get_context('fork').Pool(4) as p:
        for x in p.imap_unordered(une,sorted(N,key=lambda n:-len(V[n]))):o.update(x)
    return o
arbre=lambda V:{n:BVHTree.FromPolygons(V[n].tolist(),T[n]) for n in N}
t=time.time();b0=arbre(V0);o0=passe(V0,b0);print('avant : %d paires, %.0f s'%(len(o0),time.time()-t),flush=True)
def bilan(o):
    r=[]
    for k,(i,p) in o.items():
        q=o0.get(k,(0,np.zeros(1)))[1]
        if p.max()>q.max()+.1:r.append((round(float(p.max()),2),round(float(q.max()),2),len(p),*k))
    return sorted(r,reverse=True)
o=Q=None
for tour in range(12):
    o=passe(V,arbre(V),Q,o);r=bilan(o);print('tour',tour,len(o),'paires, aggravées de plus de 0,1 mm :',len(r),r[:6],'%.0f s'%(time.time()-t),flush=True)
    if tour==10 or not r:break
    Q=set();P={n:np.zeros(len(V[n])) for n in N};Zr={n:np.zeros(len(V[n]),bool) for n in N}
    for (n,m),(i,p) in o.items():
        q=np.zeros(len(V[n]))
        if (n,m) in o0:q[o0[n,m][0]]=o0[n,m][1]
        e=p-q[i]-.03;z=e>0
        if z.any() and not n.startswith(FIXES):Q.add(n);P[n][i[z]]=np.maximum(P[n][i[z]],np.minimum(e[z],.6));Zr[n][i[z]]=True
    from scipy.spatial import cKDTree as K
    for n in Q:
        z=np.where(Zr[n])[0];d,j=K(V[n][z]).query(V[n],distance_upper_bound=2.5);k=np.isfinite(d);w=np.zeros(len(d));w[k]=(1-d[k]/2.5)
        if tour<2:
            x=np.zeros(len(d));x[k]=P[n][z][j[k]]*w[k];x=adoucir(x,np.asarray(T[n]),4)*1.1;V[n]-=x[:,None]*normales(V[n],np.asarray(T[n]))
        else:V[n]+=(.7 if tour<5 else 1)*w[:,None]*(V0[n]-V[n])
for n in N:B[n+'/v']=V[n].astype('f4')
np.savez(sys.argv[3],**B)
