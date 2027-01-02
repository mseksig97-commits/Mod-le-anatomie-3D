"""Cou et tête : sortie des os, lissage, allègement, mesures. Met aussi à jour le trapèze, l'élévateur et les rhomboïdes (module du haut du tronc) et les transversaires épineux (module du tronc)."""
import json,sys,os,numpy as np
os.environ['OMP_NUM_THREADS']='1'
sys.path[:0]=['/tmp/mus','/tmp/mus/tr2']
import assembler_mi as AM,assembler_tr as AT
from assembler_mi import *
AT.B[:]=[k[:-2] for k in AT._L if k.endswith('/v') and k.startswith(('os_occ','os_temp','os_par','os_front','os_sph','os_zyg','maxilla','mandib','os_pal','processus_alv','pars_alv','os_hyo','vertebra','costa_','clavicula','scapula','manubrium','corpus_sterni','os_sacrum','os_coxae','os_nasale','os_lacr','dens_'))]
AT.EPT.clear();AT.EPT.update({'platysma':1.3,'venter_frontalis':1.4,'galea':.8,'fascia_temporalis':.7,'fascia_masseterica':.6,'lamina_':.6,'aponeurosis':.9,'tendo_trapezii':1.0})
MIN=('constrictores','oculi','oris','labii','zygomaticus','mentalis','rectus_','obliquus_','mylo','hyogl','thyrohy','omohy','buccin','longus','scalen','digast')
_s=fs.simplify
def simp(v,t,target_count=None,agg=7,**k):   # essaie des cibles voisines jusqu'à un maillage fermé
    if target_count is None:return _s(v,t,agg=agg,**k)
    for f in(1,1.07,.94,1.15,.88,1.3):
        w,u=_s(v,t,target_count=int(target_count*f),agg=agg)
        if ne(np.asarray(u))==0:break
    return w,u
class F_:simplify=staticmethod(simp)
AM.fs=F_
def un3(a):
    n,v,t,ty=a
    if ty=='v' and any(s in n for s in MIN):   # petits muscles : moins de lissage, deux anneaux gardés entiers
        g=AM.grand;AM.grand=lambda v,t:(v,t);AM.lisse_o=lambda v,t,k,_f=AT.lisse_o:_f(v,t,min(k,8))
        try:return un2(a)
        finally:AM.grand=g;AM.lisse_o=AT.lisse_o
    return un2(a)
if __name__=='__main__':
    J=[];q=dict(np.load('/tmp/mus/ventres_c.npz'));w=dict(np.load('/tmp/mus/nappes_c.npz'));t_=dict(np.load('/tmp/mus/tendons_c.npz'));w2=dict(np.load('/tmp/mus/nappes_tr2.npz'))
    for S,ty in((q,'v'),(t_,'t'),(w,'nappe'),(w2,'nappe')):
        for k in S:
            if k.endswith('/v') and not(ty=='v' and k[:-2] in[x[:-2] for x in w]):J.append((k[:-2].replace('tendo_musculi_levatoris_scapulae','tendo_levator_scapulae'),S[k],S[k[:-2]+'/t'],ty))
    J.sort(key=lambda a:-len(a[2]))
    with ProcessPoolExecutor(5) as Q:R=list(Q.map(un3,J))
    A12=dict(np.load('/tmp/mus/a12/maillages.npz'));A14=dict(np.load('/tmp/mus/a14/maillages.npz'));m12,m14=[json.load(open(f'/tmp/mus/mesures{i}.json')) for i in(12,14)];N12,N14=[dict(np.load(f'/tmp/mus/nappes{i}.npz')) for i in(12,14)];O={};m={};N={}
    for n,v,t,r,x in R:
        D,mm,NN,ou=(A12,m12,N12,'12') if n+'/v' in A12 else (A14,m14,N14,'14') if n+'/v' in A14 else (O,m,N,'15')
        if ou!='15':print('mis à jour',ou,n,mm.get(n),'->',r)
        D[n+'/v'],D[n+'/t'],D[n+'/comble']=v,t,np.zeros(len(v),bool);mm[n]=r
        if x:NN[n+'/v'],NN[n+'/t']=x
    os.makedirs('/tmp/mus/a15',exist_ok=True);os.makedirs('/tmp/mus/a12b',exist_ok=True);os.makedirs('/tmp/mus/a14b',exist_ok=True)
    np.savez_compressed('/tmp/mus/a15/maillages.npz',**O);np.savez_compressed('/tmp/mus/a12b/maillages.npz',**A12);np.savez_compressed('/tmp/mus/a14b/maillages.npz',**A14)
    for i,a,b in(('12b',m12,N12),('14b',m14,N14),('15',m,N)):json.dump(a,open(f'/tmp/mus/mesures{i}.json','w'),indent=1);np.savez(f'/tmp/mus/nappes{i}.npz',**b)
    for n in sorted(m):
        r=m[n]
        if r['aretes_non_manifold'] or r.get('ecart_max',0)>3 or r['volume_cm3']<.15:print(n,r)
    print(len(m),'pièces',sum(r['triangles'] for r in m.values()),'triangles ;',len(m12),len(m14))
