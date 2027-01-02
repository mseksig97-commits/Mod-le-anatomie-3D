"""Membre inférieur : sortie des os, lissage, allègement, mesures. Mêmes règles que assembler_tr.py."""
import json,sys,os,numpy as np
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,'/tmp/mus')
import assembler_tr as AT
from assembler_tr import *
AT.B[:]=[k[:-2] for k in AT._L if k.endswith('/v') and (k.split('_')[0] in('femur','tibia','fibula','patella','talus','calcaneus') or k.startswith(('vertebra_l','vertebra_thoracica_12','os_sacrum','os_coxae','os_coccy','os_cu','os_nav','os_metat','os_sesamoideum_hal')) or 'pedis' in k)]
AT.EPT.clear();AT.EPT.update(dict(fascia_lata=.8,tractus=1.9,fascia_cruris_lamina=.6,fascia_cruris=.7,septum=.8,aponeurosis_glutea=.8,aponeurosis_plantaris=2.2,retinaculum=1.2))
def un2(a):
    n,v,t,ty=a
    if ty=='nappe':
        v,_=lisse_o(sortir(v.astype(float),.5,12),t,4)
        for k in range(4):
            if len(t)<9000:break
            v,t=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(t,np.int32),target_reduction=.5,agg=3);v,t=np.asarray(v).astype(float),np.asarray(t)
            if len(t)<26000:break
        v,t=noeuds(v,t);v=lisse_o(v,t,4)[0];v=sortir(v,.5,12);w,u=epaissir(v,t,next(AT.EPT[k] for k in AT.EPT if n.startswith(k)))
        if vol(w,u)<0:u=u[:,::-1]
        k=ne(u);return n,w.astype('f4'),u.astype('i4'),dict(volume_cm3=round(vol(w,u),2),triangles=len(u),aretes_non_manifold=k),(v.astype('f4'),t.astype('i4'))
    if ty=='v' and 'interossei' not in n:v,t=grand(v,t)
    cible=min(len(t),max(6000,int(len(t)*(.12 if ty=='v' else .2))));w=lisse_o(v.astype(float),t,25 if ty=='v' else 6)[0]
    for ag in(7,6,5,3,1):
        w1,u=fs.simplify(np.ascontiguousarray(w,np.float32),np.ascontiguousarray(t,np.int32),target_count=cible,agg=ag);u=np.asarray(u);w1=np.asarray(w1).astype(float)
        if ne(u)==0:break
    w=lisse_o(w1,u,10 if ty=='v' else 4)[0];w=sortir(w);w=lisse_o(w,u,3)[0];w=sortir(w,.03)
    if vol(w,u)<0:u=u[:,::-1]
    d=cKDTree(w).query(v[::7])[0];return n,w.astype('f4'),u.astype('i4'),dict(volume_cm3=round(vol(w,u),2),triangles=len(u),aretes_non_manifold=ne(u),ecart_max=round(float(d.max()),2),ecart_p95=round(float(np.percentile(d,95)),2)),None
def ne(u):
    e=np.sort(np.concatenate([u[:,[0,1]],u[:,[1,2]],u[:,[2,0]]]),1);return int((np.unique(e,axis=0,return_counts=True)[1]!=2).sum())
if __name__=='__main__':
    J=[]
    for f,ty,p in(('ventres_mi','v','musculus_'),('tendons_mi','t',''),('tendons_pi','t',''),('nappes_mi','nappe','')):
        q=np.load(f'/tmp/mus/{f}.npz')
        for k in q.files:
            if k.endswith('/v'):
                n=p+k[:-2]
                if 'gemelli' in n and p or 'lumbricales' in n and p or 'interossei' in n and p:n=n.replace('musculus_','musculi_')
                J.append((n,q[k],q[k[:-2]+'/t'],ty))
    J.sort(key=lambda a:-len(a[2]))
    with ProcessPoolExecutor(4) as Q:R=list(Q.map(un2,J))
    O={};m={};N={}
    for n,v,t,r,x in R:
        O[n+'/v'],O[n+'/t'],O[n+'/comble']=v,t,np.zeros(len(v),bool);m[n]=r
        if x:N[n+'/v'],N[n+'/t']=x
    os.makedirs('/tmp/mus/a13',exist_ok=True);np.savez_compressed('/tmp/mus/a13/maillages.npz',**O);np.savez('/tmp/mus/nappes13.npz',**N);json.dump(m,open('/tmp/mus/mesures13.json','w'),indent=1)
    for n in sorted(m):
        r=m[n]
        if r['aretes_non_manifold'] or r.get('ecart_max',0)>4:print(n,r)
    print(len(m),'pièces',sum(r['triangles'] for r in m.values()),'triangles')
