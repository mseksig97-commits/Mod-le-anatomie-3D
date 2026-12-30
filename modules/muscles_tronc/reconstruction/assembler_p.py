"""Reste du tronc : sortie des os, lissage, allègement, mesures. Mêmes règles que assembler_mi.py."""
import json,sys,os,numpy as np
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,'/tmp/mus')
import assembler_mi as AM,assembler_tr as AT
from assembler_mi import *
AT.B[:]=[k[:-2] for k in AT._L if k.endswith('/v') and k.startswith(('costa_','cartilago_costalis','vertebra','manubrium','corpus_sterni','processus_xiphoideus','os_sacrum','os_coxae','os_coccyg','scapula'))]
AT.EPT.clear();AT.EPT.update(dict(lamina=.7,linea_alba=1.6,aponeurosis_erectoris=.6,aponeurosis_musculi_serrati=.5,aponeurosis=.6,fascia_transversalis=.5))
PLUS=('rectus_abdominis','intersectiones')
def un3(a):
    n,v,t,ty=a
    if ty=='i':
        w=sortir(v.astype(float));w=sortir(w,.03);r=dict(volume_cm3=round(vol(w,t),2),triangles=len(t),aretes_non_manifold=ne(t));return n,w.astype('f4'),t.astype('i4'),r,None
    if any(s in n for s in PLUS):
        g=AM.grand;AM.grand=lambda v,t:(v,t)
        try:return un2(a)
        finally:AM.grand=g
    return un2(a)
if __name__=='__main__':
    J=[]
    for f,ty in(('ventres_p','v'),('tendons_p','t'),('interc','i'),('nappes_p','nappe')):
        q=np.load(f'/tmp/mus/{f}.npz')
        for k in q.files:
            if k.endswith('/v') and 'latissimus' not in k and 'pectoralis' not in k:J.append((k[:-2],q[k],q[k[:-2]+'/t'],ty))
    J.sort(key=lambda a:-len(a[2]))
    with ProcessPoolExecutor(4) as Q:R=list(Q.map(un3,J))
    O={};m={};N={}
    for n,v,t,r,x in R:
        O[n+'/v'],O[n+'/t'],O[n+'/comble']=v,t,np.zeros(len(v),bool);m[n]=r
        if x:N[n+'/v'],N[n+'/t']=x
    os.makedirs('/tmp/mus/a14',exist_ok=True);np.savez_compressed('/tmp/mus/a14/maillages.npz',**O);np.savez('/tmp/mus/nappes14.npz',**N);json.dump(m,open('/tmp/mus/mesures14.json','w'),indent=1)
    for n in sorted(m):
        r=m[n]
        if r['aretes_non_manifold'] or r.get('ecart_max',0)>3.5:print(n,r)
    print(len(m),'pièces',sum(r['triangles'] for r in m.values()),'triangles')
