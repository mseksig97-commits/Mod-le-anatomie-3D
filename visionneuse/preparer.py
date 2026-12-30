import bpy
import json,re,numpy as np,fast_simplification as fs,sys
from mathutils.bvhtree import BVHTree
from mathutils import Vector
R='/home/user/Mod-le-anatomie-3D/modules/';Z={**np.load('/tmp/ep/lisse.npz'),**np.load('/tmp/fb/a5/maillages.npz'),**np.load('/tmp/fb/a6/maillages.npz'),**np.load('/tmp/fb/a7/maillages.npz'),**np.load('/tmp/fb/a8/maillages.npz'),**np.load('/tmp/fb/a9/maillages.npz'),**np.load('/tmp/mus/a12/maillages.npz')};S={};I={}
for m in('crane','thorax_squelette','squelette_tronc_membres','ligaments','disques_menisques','larynx','capsules_labrums','capsules_petites_articulations','muscles_membre_superieur','muscles_tronc_epaule'):
    for s in json.load(open(R+m+'/structures.json')):
        if not s.get('groupe'):S[s['id']]=s
    x=json.load(open(R+m+'/incertitudes.json'));x=x if isinstance(x,list) else x['incertitudes']
    for u in x:
        if u['etat']=='ouverte':
            for n in u['structures']:I.setdefault(n,[]).append(u['description'])
CR={s['id'] for s in json.load(open(R+'crane/structures.json'))}
LIG={s['id'] for s in json.load(open(R+'ligaments/structures.json'))}
sys.path[:0]=[__file__.rsplit('/',1)[0],R+'ligaments/reconstruction'];from leger import leger
PET={s['id']:s.get('parent') for s in json.load(open(R+'capsules_petites_articulations/structures.json'))}
def reg(n):
    if n not in PET:return 3 if any(x in n for x in('cubiti','gleno')) else 4
    return 0 if 'temporo' in n else {'capsulae_columnae':1,'capsulae_costarum':2,'capsulae_membri_superioris':3}.get(PET[n],4)
LAR={s['id'] for s in json.load(open(R+'larynx/structures.json'))};LAL={n for n in LAR if n.startswith(('lig','mem','con'))}
# fascias : une seule nappe suffit à l'écran ; muscles : pôle vers lequel convergent les fibres dessinées, distance au tendon
for k,x in np.load('/tmp/mus/nappes12.npz').items():
    if not k.startswith('tendo'):Z[k]=x
from scipy.spatial import cKDTree as _K
def pole(n):
    v=Z[n+'/v'].astype(float);c=v.mean(0);b,s=n[:-3].split('_',1)[1],n[-2:]
    if b=='deltoideus':return [*v[np.argsort(v[:,2])[:40]].mean(0),90.]
    e=-1. if s=='dx' else 1.
    if b=='trapezius':p=v[np.argsort(-e*v[:,0])[:60]].mean(0);return [*p,float(np.linalg.norm(c-p))]
    if b=='serratus_anterior':p=v[np.argsort(-v[:,1])[:200]].mean(0);return [*p,float(np.linalg.norm(c-p))]
    if b.startswith('rhomboideus'):return [*(c+np.array([e*240,-20,-180])),300.]
    if b in('latissimus_dorsi','pectoralis_major','pectoralis_minor','levator_scapulae','supraspinatus','infraspinatus','teres_minor','teres_major','subscapularis'):p=Z[f'tendo_{b}_{s}/v'].mean(0);return [*p.astype(float),float(np.linalg.norm(c-p))]
    a=np.linalg.svd((v-c)[::7],full_matrices=False)[2][0];L=np.ptp((v-c)@a);a=a if a[2]<0 else -a;p=c+a*L*2;return [*p,float(L*2)]
def fondu(n,q):
    t=[Z[k] for k in Z if k.startswith('tendo') and k.endswith(n[-2:]+'/v') and any(b in k for b in n[9:-3].split('_caput')[0].split('_et_'))];return np.round(np.clip(_K(np.concatenate(t)).query(q)[0]/14,0,1)*255).astype('u1') if t else np.full(len(q),255,'u1')
TRO={s['id'] for s in json.load(open(R+'muscles_tronc_epaule/structures.json'))}
def rm(n):return [3] if n not in TRO else [1] if 'thoracolumb' in n or 'trapezii' in n else [2]
def grp(n):
    if n.startswith('musculus'):return 10
    if n.startswith('tendo_'):return 11
    if n.startswith(('fascia','septum_inter','aponeurosis','retinaculum_extensorium')):return 12
    if n.startswith(('capsula','labrum','zona')):return 9
    if n in LAL:return 6
    if n in LAR:return 8
    if n.startswith(('discus','meniscus')):return 7
    if n in LIG:return 6
    if n.startswith('dens') and S[n]['statut']=='extrapole':return 5
    if 'alveolaris' in n:return 5
    if n in CR:return 0
    if n.startswith(('vertebra','os_sacrum','os_coccygis')):return 1
    if n.startswith(('costa','cartilago','manubrium','corpus','processus')):return 2
    if 'pedis' in n or 'hallucis' in n or n.startswith(('femur','tibia','fibula','patella','os_coxae','talus','calcaneus','os_nav','os_cunei','os_cub','os_metatarsi')):return 4
    return 3
import csv
LI={l['ligament']:sorted({grp(l['os_a']),grp(l['os_b'])}) for l in csv.DictReader(open(R+'ligaments/reconstruction/dimensions.csv'))}
from scipy.spatial import cKDTree
def _os():
    P=[];N=[]
    for k in np.load('/tmp/ep/lisse.npz').files:
        if not k.endswith('/v'):continue
        v,t=Z[k].astype(float),Z[k[:-2]+'/t'];c=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);n=np.stack([sum(np.bincount(t[:,j],c[:,i],len(v)) for j in range(3)) for i in range(3)],1);s=np.sign(np.einsum('ij,ij->',v[t[:,0]]-v[0],c));P.append(v);N.append(s*n/np.linalg.norm(n,axis=1)[:,None].clip(1e-9))
    return cKDTree(np.concatenate(P)),np.concatenate(P),np.concatenate(N)
KO,PO,NO=_os()
def hauteur(q):                                                   # hauteur signée au-dessus de l'os le plus proche, 0 à 3 mm sur un octet
    d,i=KO.query(q,k=4,distance_upper_bound=8);j=np.minimum(i,len(PO)-1);h=np.median(((q[:,None]-PO[j])*NO[j]).sum(2),1);h[~np.isfinite(d).all(1)]=9;return np.round(np.clip((h+.6)/3,0,1)*255).astype('u1')
noms=sorted({k.split('/')[0] for k in Z});assert set(noms)<=set(S),set(noms)-set(S)
B=float(sys.argv[1]);buf=[];off=0;out=[];E=[];T=0;textes=[]
for n in noms:
    v,t=Z[n+'/v'].astype(np.float32),Z[n+'/t'].astype(np.int32)
    a,b,c=(v[t[:,i]].astype(float) for i in range(3));tex=n+'/uv' in Z;uv=None
    if np.einsum('ij,ij->i',a,np.cross(b,c)).sum()<0 and not tex:t=t[:,::-1].copy()
    aire=np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2;cible=int(np.clip(B*aire**.75,1500 if 'articulationis' in n or 'interpub' in n else 3000,40000))
    def simplifie(q,f):
        for ag in(4,7,10):
            if cible<len(f)*.95:q,f=fs.simplify(np.ascontiguousarray(q,np.float32),np.ascontiguousarray(f,np.int32),target_count=cible,agg=ag)
        return np.asarray(q),np.asarray(f)
    if tex:q,f,uv=leger(n,v,t,Z[n+'/uv'],list(Z[n+'/tour']),simplifie)
    else:q,f=simplifie(v,t)
    q,f=np.asarray(q),np.asarray(f);u,inv=np.unique(f,return_inverse=True);q=q[u];f=inv.reshape(-1,3);uv=uv[u] if tex else None;assert len(q)<65536,n
    lo,hi=q.min(0),q.max(0);e=np.maximum(hi-lo,1e-6);Q=np.round((q-lo)/e*65535).astype('<u2')
    # ecart : sommets detailles -> surface allegee
    bv=BVHTree.FromPolygons((Q/65535*e+lo).tolist(),f.tolist());p=v[::max(1,len(v)//1500)];d=np.array([bv.find_nearest(Vector(x))[3] for x in p.tolist()]);E.append((np.percentile(d,95),d.max(),n))
    by=Q.tobytes()
    if tex:tm=uv.min(0);te=np.maximum(np.ptp(uv,axis=0),1e-6);by+=np.round((uv-tm)/te*65535).astype('<u2').tobytes()
    ht=tex and Z[n+'/tour'][3]>0 and max(Z[n+'/tour'][[4,6]])>0
    if ht:by+=hauteur(q.astype(float)).tobytes();by+=b'\0'*(len(by)%2)
    if grp(n)==10:by+=fondu(n,q).tobytes();by+=b'\0'*(len(by)%2)
    by+=f.astype('<u2').tobytes();by+=b'\0'*(-len(by)%4);buf.append(by);s=S[n];k=[]
    for x in I.get(n,[]):
        if x not in textes:textes.append(x)
        k.append(textes.index(x))
    out.append(dict(id=n,la=s['terme_latin'],fr=s['terme_francais'],g=grp(n),o=off,v=len(q),t=len(f),lo=[round(float(x),4) for x in lo],e=[round(float(x),4) for x in e],i=k,**(dict(h=1) if ht or grp(n)==10 else {}),**(dict(p=[round(x,1) for x in pole(n)],r=rm(n)) if n.startswith(('musculus','tendo_')) else dict(r=rm(n)) if grp(n)==12 else {}),**(dict(x=[round(float(a),4) for a in(*tm,*te)],b=[round(float(a),3) for a in Z[n+'/tour'][2:]]) if tex else {}),**({'r':[reg(n)]} if grp(n)==9 else {'r':[8]} if n in LAL else {'r':LI[n]} if n in LIG else {'r':[1 if 'vertebr' in n else 0 if 'temporo' in n else 3 if n[0]=='d' and 'pubic' not in n else 4]} if grp(n)==7 else {})));off+=len(by);T+=len(f)
open('p/squelette.bin','wb').write(b''.join(buf));json.dump(dict(taille=off,textes=textes,os=out),open('p/os.json','w'),ensure_ascii=False,separators=(',',':'))
E.sort(reverse=True);print(T,'triangles',off/1e6,'Mo','p95 max',E[:4],'max',max(e[1] for e in E),'median p95',np.median([e[0] for e in E]));print([sum(o['g']==g for o in out) for g in range(13)],[(len(x)) for x in textes]);print([o['la']+' | '+o['fr'] for o in out[::23]])
