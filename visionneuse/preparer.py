import bpy
import json,re,numpy as np,fast_simplification as fs,sys
from mathutils.bvhtree import BVHTree
from mathutils import Vector
R='/home/user/Mod-le-anatomie-3D/modules/';Z={**np.load('/tmp/ep/lisse.npz'),**np.load('/tmp/m5/maillages.npz'),**np.load('/tmp/m6/maillages.npz'),**np.load('/tmp/m7/maillages.npz'),**np.load('/tmp/m8/maillages.npz'),**np.load('/tmp/m9/maillages.npz')};S={};I={}
for m in('crane','thorax_squelette','squelette_tronc_membres','ligaments','disques_menisques','larynx','capsules_labrums','capsules_petites_articulations'):
    for s in json.load(open(R+m+'/structures.json')):
        if not s.get('groupe'):S[s['id']]=s
    x=json.load(open(R+m+'/incertitudes.json'));x=x if isinstance(x,list) else x['incertitudes']
    for u in x:
        if u['etat']=='ouverte':
            for n in u['structures']:I.setdefault(n,[]).append(u['description'])
CR={s['id'] for s in json.load(open(R+'crane/structures.json'))}
LIG={s['id'] for s in json.load(open(R+'ligaments/structures.json'))}
import pickle;sys.path.insert(0,R+'capsules_petites_articulations/reconstruction');from alleger import coque;PK=pickle.load(open('/tmp/cp/p.pkl','rb'))
PET={s['id']:s.get('parent') for s in json.load(open(R+'capsules_petites_articulations/structures.json'))}
def reg(n):
    if n not in PET:return 3 if any(x in n for x in('cubiti','gleno')) else 4
    return 0 if 'temporo' in n else {'capsulae_columnae':1,'capsulae_costarum':2,'capsulae_membri_superioris':3}.get(PET[n],4)
LAR={s['id'] for s in json.load(open(R+'larynx/structures.json'))};LAL={n for n in LAR if n.startswith(('lig','mem','con'))}
def grp(n):
    if n.startswith(('capsula','labrum','zona')):return 9
    if n in LAL:return 6
    if n in LAR:return 8
    if n.startswith(('discus_intervertebralis','meniscus')):return 7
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
noms=sorted({k.split('/')[0] for k in Z});assert set(noms)<=set(S),set(noms)-set(S)
B=float(sys.argv[1]);buf=[];off=0;out=[];E=[];T=0;textes=[]
for n in noms:
    v,t=Z[n+'/v'].astype(np.float32),Z[n+'/t'].astype(np.int32)
    a,b,c=(v[t[:,i]].astype(float) for i in range(3))
    if np.einsum('ij,ij->i',a,np.cross(b,c)).sum()<0:t=t[:,::-1].copy()
    aire=np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2;cible=int(np.clip(B*aire**.75,450,2500) if n in LIG|LAL or n in PET else np.clip(B*aire**.75,3000,40000));q,f=(v,t)
    for ag in(4,7,10):
        if cible<len(f)*.95:q,f=fs.simplify(np.ascontiguousarray(q,np.float32),np.ascontiguousarray(f,np.int32),target_count=cible,agg=ag)
    if n in PET:q,f=coque(PK[n]['v'],5,4)
    q,f=np.asarray(q),np.asarray(f);u,inv=np.unique(f,return_inverse=True);q=q[u];f=inv.reshape(-1,3);assert len(q)<65536,n
    lo,hi=q.min(0),q.max(0);e=np.maximum(hi-lo,1e-6);Q=np.round((q-lo)/e*65535).astype('<u2')
    # ecart : sommets detailles -> surface allegee
    bv=BVHTree.FromPolygons((Q/65535*e+lo).tolist(),f.tolist());p=v[::max(1,len(v)//1500)];d=np.array([bv.find_nearest(Vector(x))[3] for x in p.tolist()]);E.append((np.percentile(d,95),d.max(),n))
    by=Q.tobytes()+f.astype('<u2').tobytes();by+=b'\0'*(-len(by)%4);buf.append(by);s=S[n];k=[]
    for x in I.get(n,[]):
        if x not in textes:textes.append(x)
        k.append(textes.index(x))
    out.append(dict(id=n,la=s['terme_latin'],fr=s['terme_francais'],g=grp(n),o=off,v=len(q),t=len(f),lo=[round(float(x),4) for x in lo],e=[round(float(x),4) for x in e],i=k,**({'r':[reg(n)]} if grp(n)==9 else {'r':[8]} if n in LAL else {'r':LI[n]} if n in LIG else {'r':[1 if n[0]=='d' else 4]} if grp(n)==7 else {})));off+=len(by);T+=len(f)
open('p/squelette.bin','wb').write(b''.join(buf));json.dump(dict(taille=off,textes=textes,os=out),open('p/os.json','w'),ensure_ascii=False,separators=(',',':'))
E.sort(reverse=True);print(T,'triangles',off/1e6,'Mo','p95 max',E[:4],'max',max(e[1] for e in E),'median p95',np.median([e[0] for e in E]));print([sum(o['g']==g for o in out) for g in range(10)],[(len(x)) for x in textes]);print([o['la']+' | '+o['fr'] for o in out[::23]])
