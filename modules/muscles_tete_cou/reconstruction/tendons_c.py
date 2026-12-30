"""Attaches du cou et de la tête : faisceaux courts tendus par calcul entre l'extrémité du ventre relevé et la zone d'insertion nommée de l'os. Une attache n'est construite que si un écart sépare le ventre de l'os."""
import sys;sys.path[:0]=['/tmp/mus']
from tendons_tr import *
import tendons as TT
from tendons_tr import _L
V=dict(np.load('/tmp/mus/ventres_c.npz'))
for k in _L.files:Z[k]=_L[k]
_z0=zone
def zone(b,l):
    q=np.concatenate([np.array(x['p']).reshape(-1,4)[:,:3] for x in TT.R[b] if x['la']==l]);v,_,T=os_(b)
    if len(q)>=40:return q
    r={'Processus mastoideus':13,'Processus coronoideus mandibulae':9,'Angulus mandibulae':11,'Processus temporalis ossis zygomatici':12,'Ramus mandibulae':16,'Pars basilaris ossis occipitalis':11,'Margo superior scapulae':9,'Facies lateralis ossis zygomatici':10,'Processus pterygoideus':9}.get(l,7);return np.unique(np.concatenate([v[T.query_ball_point(p,r)] for p in q]),axis=0)
LX=np.load('/mnt/project-files/squelette/donnees-de-travail/larynx-32-texture.npz')
CX=[f'vertebra_cervicalis_{i}' for i in range(1,8)]
def A_(c):
    o='os_occipitale';t=f'os_temporale_{c}';sg=-1 if c=='dx' else 1;m='mandibula';h='os_hyoideum';za=f'os_zygomaticum_{c}';mx=f'maxilla_{c}'
    def occ(dz0,dz1,x0,x1):   # bande sous la ligne nuchale supérieure
        def f():
            v,n,_=os_(o);e=zone(o,'Protuberantia occipitalis externa').mean(0);x=sg*(v[:,0]-e[0]);z=v[:,2]-e[2];return v[(z>dz0)&(z<dz1)&(x>x0)&(x<x1)&(n[:,2]<.5)&(n[:,1]>.1)]
        return f
    Pt=lambda b:(lambda:(lambda v:v[(sg*(v[:,0]-np.median(v[:,0]))>.86*np.max(sg*(v[:,0]-np.median(v[:,0]))))])(os_(b)[0]))
    Sp=lambda b:(lambda:(lambda v:v[v[:,1]>v[:,1].max()-5])(os_(b)[0]))
    S=lambda b,*l:(lambda:np.concatenate([zone(b,x) for x in l]))
    cote=lambda f,b=None:(lambda:(lambda v:v[sg*(v[:,0]+7)>0] if (sg*(v[:,0]+7)>0).any() else (lambda b,q:np.unique(np.concatenate([b[0][b[2].query_ball_point(p,2.5)] for p in q]),axis=0))(os_('mandibula'),v[::3]*[-1,1,1]+[-13,0,0]))(f()))
    L=[('musculus_semispinalis_capitis',o,occ(-14,-2,2,26)),('musculus_splenius_capitis_et_cervicis',t,S(t,'Processus mastoideus')),('musculus_longissimus_capitis_et_cervicis',t,S(t,'Processus mastoideus')),
    ('musculus_rectus_capitis_posterior_major',o,occ(-32,-16,8,30)),('musculus_rectus_capitis_posterior_major',CX[1],Sp(CX[1])),('musculus_rectus_capitis_posterior_minor',o,occ(-34,-18,0,16)),('musculus_rectus_capitis_posterior_minor',CX[0],S(CX[0],'Tuberculum posterius atlantis')),
    ('musculus_obliquus_capitis_superior',o,occ(-26,-8,26,46)),('musculus_obliquus_capitis_superior',CX[0],Pt(CX[0])),('musculus_obliquus_capitis_inferior',CX[0],Pt(CX[0])),('musculus_obliquus_capitis_inferior',CX[1],Sp(CX[1])),
    ('musculus_masseter',za,S(za,'Processus temporalis ossis zygomatici')),('musculus_masseter',m,cote(S(m,'Angulus mandibulae','Ramus mandibulae'))),('musculus_temporalis',m,cote(S(m,'Processus coronoideus mandibulae'))),('musculus_pterygoideus_lateralis',m,cote(S(m,'Collum mandibulae'))),('musculus_pterygoideus_lateralis','os_sphenoideum',cote(S('os_sphenoideum','Processus pterygoideus'))),('musculus_pterygoideus_medialis',m,cote(S(m,'Angulus mandibulae'))),('musculus_pterygoideus_medialis','os_sphenoideum',cote(S('os_sphenoideum','Processus pterygoideus'))),
    ('musculus_hyoglossus',h,cote(S(h,'Cornu majus ossis hyoidei'))),('venter_posterior_musculi_digastrici',t,S(t,'Incisura mastoidea')),('venter_anterior_musculi_digastrici',m,cote(S(m,'Tuberculum mentale','Protuberantia mentalis'))),
    ('musculus_longus_capitis',o,cote(S(o,'Pars basilaris ossis occipitalis'))),('musculus_sternocleidomastoideus',t,S(t,'Processus mastoideus')),('musculus_sternocleidomastoideus','manubrium_sterni',cote(S('manubrium_sterni','Incisura jugularis sterni','Incisura clavicularis'))),('musculus_sternocleidomastoideus',f'clavicula_{c}',S(f'clavicula_{c}','Extremitas sternalis','Corpus claviculae')),
    ('musculus_scalenus_anterior',f'costa_01_{c}',lambda:os_(f'costa_01_{c}')[0]),('musculus_scalenus_medius_et_posterior',f'costa_01_{c}',lambda:os_(f'costa_01_{c}')[0]),('musculus_thyrohyoideus',h,cote(S(h,'Cornu majus ossis hyoidei','Corpus ossis hyoidei'))),('musculi_sternohyoideus_et_sternothyroideus',h,cote(S(h,'Corpus ossis hyoidei'))),('musculi_sternohyoideus_et_sternothyroideus','manubrium_sterni',lambda:os_('manubrium_sterni')[0]),
    ('venter_inferior_musculi_omohyoidei',f'scapula_{c}',S(f'scapula_{c}','Margo superior scapulae')),('musculus_zygomaticus_major',za,S(za,'Facies lateralis ossis zygomatici')),('musculus_levator_labii_superioris',mx,S(mx,'Facies anterior maxillae','Corpus maxillae')),('musculus_depressor_anguli_oris',m,cote(S(m,'Basis mandibulae','Corpus mandibulae'))),('musculus_mentalis',m,cote(S(m,'Tuberculum mentale','Protuberantia mentalis')))]
    def fosse():
        v,n,_=os_(m);return v[(sg*(v[:,0]+6.5)>2)&(sg*(v[:,0]+6.5)<15)&(n[:,1]>.1)&(v[:,2]<-236)]
    L=[(a,b,fosse if 'anterior_musculi_dig' in a else f) for a,b,f in L if not any(s in a for s in('zygomaticus','labii','anguli_oris','mentalis')) and not('masseter' in a and b==m)]
    L+=[('musculus_scalenus_anterior',b,Pt(b)) for b in CX[2:6]]+[('musculus_scalenus_medius_et_posterior',b,Pt(b)) for b in CX[1:7]]+[('musculus_longus_capitis',b,Pt(b)) for b in CX[2:6]]+[('musculus_levator_scapulae',b,Pt(b)) for b in CX[:4]]+[('musculus_longissimus_capitis_et_cervicis',b,Pt(b)) for b in CX[1:6]]+[('musculus_splenius_capitis_et_cervicis',b,Pt(b)) for b in CX[:3]]+[('musculus_longus_colli',b,lambda b=b:os_(b)[0]) for b in CX[2:]]
    return L
PETIT=('scalen','longus_cap','levator','longissimus','splenius','longus_colli')
def un(a):
    c,k=a;n,b,f=A_(c)[k];v=V[f'{n}_{c}/v'].astype(float)
    if not len(f()):return n,b,c,None,'zone vide'
    ver=b.startswith('vertebra') and any(s in n for s in PETIT);q=f();d,i=cKDTree(v).query(q);R_=4 if ver else 8 if any(s in n for s in('sterno','masse','semisp','splen','temporalis')) else 6;p=q[d.argmin()]
    w=q[np.linalg.norm(q-p,axis=1)<(R_*2 if not ver else 5)];dw=d[np.linalg.norm(q-p,axis=1)<(R_*2 if not ver else 5)];z=w[dw<=np.quantile(dw,.55 if not ver else .8)];g=float(np.quantile(dw,.25));lim=9 if ver else 26
    if d.min()>lim:return n,b,c,None,'trop loin %.1f'%d.min()
    if g<.9:return n,b,c,None,'au contact %.1f'%g
    e=v[np.argsort(np.linalg.norm(v-z.mean(0),axis=1))[:60]].mean(0);r=5 if ver else min(13,R_*1.6);S_=v[np.linalg.norm(v-e,axis=1)<r]
    N=int(np.clip(np.prod(np.sort(np.ptp(S_,0))[1:])*.9,50,320))
    try:t=tendon(v,z,[b],bout=e,rv=r,L=6,N=N,h=.7,r=.85,prof=5 if ver else 7)
    except Exception as x:return n,b,c,None,'échec '+repr(x)[:80]
    return n,b,c,t,'écart %.1f min %.1f, N %d, %.2f cm3'%(g,d.min(),N,t[2])
def digastrique(c):
    '''tendon intermédiaire, relevé en un point (coupe 1206), entre les deux ventres'''
    from mailler_c import MT,osm
    MT.OSM['DA']=osm('DA',c);k,x,y=(1206,476,314) if c=='dx' else (1206,569,313);q=MT.vers(np.array([[k,y,x]],float),np.zeros(3),c,'DA')[0];a=V[f'venter_anterior_musculi_digastrici_{c}/v'].astype(float);p=V[f'venter_posterior_musculi_digastrici_{c}/v'].astype(float);z=a[np.argsort(-a[:,1])[:80]];h=os_('os_hyoideum')[0];sg=-1 if c=='dx' else 1;b=p[np.argsort(p[:,2]+.6*p[:,1])[:60]].mean(0);h=h[sg*(h[:,0]+8)>8];m=h[np.argmin(np.linalg.norm(h-(z.mean(0)+q)/2,axis=1))]+[sg*3,0,3];print(c,'digastrique',b.round(),q.round(),m.round(),z.mean(0).round())
    return tendon(p,z,['os_hyoideum','mandibula'],via=np.array([q,m]),bout=b,rv=8,L=6,N=90,h=1.,ov=1.6)
def omohyoidien(c):
    a=V[f'venter_inferior_musculi_omohyoidei_{c}/v'].astype(float);i=V[f'musculi_sternohyoideus_et_sternothyroideus_{c}/v'].astype(float);d=cKDTree(i).query(a)[0];e=a[np.argsort(d)[:60]].mean(0);z=i[np.argsort(np.linalg.norm(i-e,axis=1))[:90]];print(c,'omohyoïdien, écart %.1f'%d.min());return tendon(a,z,[f'clavicula_{c}'],bout=e,rv=8,L=6,N=70,h=1.) if d.min()>1 else None
def nomt(n):
    n=n.replace('musculus_','tendo_musculi_') if n.startswith('musculus') else n.replace('musculi_','tendines_musculorum_',1) if n.startswith('musculi') else 'tendo_'+n.replace('venter_anterior','ventris_anterioris').replace('venter_posterior','ventris_posterioris').replace('venter_inferior','ventris_inferioris')
    for a,b in(('longissimus','longissimi'),('rectus','recti'),('obliquus','obliqui'),('pterygoideus','pterygoidei'),('scalenus','scaleni'),('longus','longi'),('splenius','splenii'),('hyoideus','hyoidei'),('mastoideus','mastoidei'),('zygomaticus','zygomatici'),('hyoglossus','hyoglossi'),('levator_labii','levatoris_labii'),('levator_scap','levatoris_scap'),('depressor','depressoris'),('capitis_superior','capitis_superioris'),('capitis_inferior','capitis_inferioris'),('posterior_major','posterioris_majoris'),('posterior_minor','posterioris_minoris'),('zygomatici_major','zygomatici_majoris'),('anterior','anterioris') if 'scalen' in n else ('',''),('medius_et_posterior','medii_et_posterioris'),('masseter','masseteris'),('sternothyroideus','sternothyroidei'),('ventris_anterioriss','ventris_anterioris')):n=n.replace(a,b)
    return n
if __name__=='__main__':
    J=[(c,k) for c in('dx','sn') for k in range(len(A_('dx')))]
    with ProcessPoolExecutor(6) as P:r=list(P.map(un,J))
    G={}
    for n,b,c,t,m in r:
        print(c,n,b,m)
        if t:G.setdefault(f'{nomt(n)}_{c}',[]).append(t)
    for c in('dx','sn'):
        G[f'tendo_intermedius_musculi_digastrici_{c}']=[digastrique(c)];t=omohyoidien(c)
        if t:G[f'tendo_intermedius_musculi_omohyoidei_{c}']=[t]
    O={}
    for n,L in G.items():
        v,t,x=joindre(L);O[n+'/v'],O[n+'/t']=v,t
    np.savez('/tmp/mus/tendons_c.npz',**O);print(len(G),sorted(G))
