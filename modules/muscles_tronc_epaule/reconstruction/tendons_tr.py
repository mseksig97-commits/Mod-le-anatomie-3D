"""Tendons et lames d'insertion des muscles du tronc rejoignant l'épaule. Construits par calcul entre le ventre relevé et la zone d'insertion nommée de l'os."""
import sys,numpy as np
sys.path.insert(0,'/tmp/mus')
import tendons as TT
from tendons import *
TT.R=json.load(open('/home/user/Mod-le-anatomie-3D/visionneuse/reliefs/reliefs.json'))
V=dict(np.load('/tmp/mus/ventres_tr.npz'));_L=np.load('/tmp/ep/lisse.npz')
for k in _L.files:
    if k.split('_')[0] in('costa','vertebra','manubrium','corpus') or k.startswith('os_occ'):Z[k]=_L[k]
def ve(n,c):return V[f'{n}_{c}/v'].astype(float)
def obst(n,c):
    TT.OS['m_'+n+c]=(lambda v,t:(v,norm(v,t),cKDTree(v)))(ve(n,c),V[f'{n}_{c}/t']);return 'm_'+n+c
def pres(b,z,r=2.5):
    v,_,T=os_(b);return np.unique(np.concatenate([v[T.query_ball_point(p,r)] for p in z]),axis=0)
def joindre(L):
    n=0;A=[];B=[];s=0
    for v,t,x in L:A.append(v);B.append(t+n);n+=len(v);s+=x
    return np.concatenate(A),np.concatenate(B),s
def allonger(H,z,haut):
    """prolonge vers le bas, le long de la diaphyse, une ligne d'insertion jusqu'à la hauteur publiée"""
    v,n,T_o=os_(H);k=(v[:,2]<v[:,2].max()-60)&(v[:,2]>v[:,2].max()-150);u=np.linalg.svd(v[k]-v[k].mean(0),full_matrices=False)[2][0];u*=-np.sign(u[2]);b=z[z[:,2]<np.quantile(z[:,2],.15)].mean(0);t=z[:,2].max()-haut;P=[z]
    for d in np.arange(0,(b[2]-t)/-u[2]+.1,1.5):q=b+u*d;q=v[T_o.query(q)[1]];P.append(v[T_o.query_ball_point(q,2.5)])
    return np.unique(np.concatenate(P),axis=0)
def faire(a):
    c,k=a;H,S=f'humerus_{c}',f'scapula_{c}';sg=-1 if c=='dx' else 1
    if k=='teres_major':
        return tendon(ve(k,c),pres(H,zone(H,'Crista tuberculi minoris')),[H],rv=22,L=12,N=260,h=1.2)
    if k=='latissimus_dorsi':   # contourne le bord inférieur puis la face antérieure du grand rond, vers le fond du sillon
        u=zone(H,'Sulcus intertubercularis');cm=zone(H,'Crista tuberculi minoris');u=u[u[:,2]<np.quantile(u[:,2],.6)];d=cKDTree(cm).query(u)[0];z=pres(H,u[d<np.quantile(d,.5)],2.2);z=allonger(H,z,48)
        m=ve(k,c);g=obst('teres_major',c);hi=m[m[:,2]>m[:,2].max()-7];b=hi[np.argsort(np.linalg.norm(hi-z.mean(0),axis=1))[:80]].mean(0);P_=[]
        for f in(.3,.55,.8):
            p=(b*(1-f)+z.mean(0)*f)[None]+np.array([0,-7*np.sin(np.pi*f),0]);P_.append(pousser(p,[g,H],2.2)[0])
        return tendon(m,z,[H,g],via=np.array(P_),bout=b,rv=28,L=14,N=480,h=1.1,ov=8,r=1.0)
    if k=='pectoralis_major':
        z=allonger(H,pres(H,zone(H,'Crista tuberculi majoris')),72);return tendon(ve(k,c),z,[H],rv=44,L=12,N=1100,h=1.1,r=.8)
    if k=='pectoralis_minor':
        q=zone(S,'Processus coracoideus');v=os_(S)[0];w=v[cKDTree(q).query(v)[0]<6];tip=w[np.argsort(w@np.array([-.5*sg,-1,-.2]))[-1:]][0];return tendon(ve(k,c),patch(S,tip,5),[S],rv=13,L=8,N=160)
    if k=='subclavius':
        r='costa_01_'+c;m=ve(k,c);v=os_(r)[0];ant=v[v[:,1]<np.quantile(v[:,1],.12)];z=patch(r,ant.mean(0),5);b=m[np.argsort(np.linalg.norm(m-z.mean(0),axis=1))[:40]].mean(0);return tendon(m,z,[r,'clavicula_'+c],bout=b,rv=8,L=6,N=90,prof=5)
    if k=='levator_scapulae':
        m=ve(k,c);top=m[m[:,2]>m[:,2].max()-26];L=[]
        for i in(1,2,3,4):
            b=f'vertebra_cervicalis_{i}';v=os_(b)[0];w=v[(np.abs(v[:,0]-v[:,0].mean())>.8*np.abs(v[:,0]-v[:,0].mean()).max())];w=w[np.sign(w[:,0]-v[:,0].mean())==sg];t=w[np.argsort(sg*w[:,0]+.4*w[:,1])[-20:]].mean(0)
            e=top[np.argsort(np.linalg.norm(top-t-np.array([sg*2,0,-4*i]),axis=1))[:40]].mean(0);L.append(tendon(m,patch(b,t,3),[f'vertebra_cervicalis_{j}' for j in range(1,6)],bout=e,rv=8,L=6,N=70,r=.8,prof=6))
        return joindre(L)
T_=['teres_major','latissimus_dorsi','pectoralis_major','pectoralis_minor','subclavius','levator_scapulae']
if __name__=='__main__':
    J=[(c,k) for k in T_ for c in('dx','sn')]
    with ProcessPoolExecutor(5) as P:r=list(P.map(faire,J))
    O={}
    for (c,k),(v,t,x) in zip(J,r):O[f'tendo_{k}_{c}/v']=v;O[f'tendo_{k}_{c}/t']=t;print(k,c,len(v),'%.1f cm3'%x,v.min(0).round(),v.max(0).round())
    np.savez('/tmp/mus/tendons_tr.npz',**O)
