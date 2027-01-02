"""Tendons : faisceaux tendus entre l'extrémité du ventre relevé et la zone d'insertion de l'os, écartés des os."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
from scipy import ndimage as nd
from skimage.measure import marching_cubes,label
from concurrent.futures import ProcessPoolExecutor
from mailler import modele,lisse_t
from miroir import icp,fit
_o=[f'{b}_{c}/{s}' for b in('humerus','scapula','clavicula','radius','ulna') for c in('dx','sn') for s in 'vt'];_z=np.load('/tmp/ep/lisse.npz');Z={k:_z[k] for k in _o};M=dict(np.load('/tmp/mus/ventres.npz'))
def _sortir():
    # seul ventre entré dans un os : subscapulaire gauche, contre la tête de l'humérus
    w=Z['humerus_sn/v'].astype(float);n=norm(w,Z['humerus_sn/t']);v=M['subscapularis_sn/v'].astype(float);d,i=cKDTree(w).query(v);s=((v-w[i])*n[i]).sum(1);k=(s<.3)&(d<12);v[k]+=(.3-s[k])[:,None]*n[i[k]];M['subscapularis_sn/v']=v.astype('f4');R=json.load(open('/home/user/Mod-le-anatomie-3D/visionneuse/reliefs/reliefs.json'))
def cp(L):return np.array([[(2*(x+.25)-1024)*.33,(568-2*(y+.25))*.33,963-k] for k,x,y in L],float)
def zone(b,la):
    q=[x for x in R[b] if x['la']==la][0];return np.array(q['p']).reshape(-1,4)[:,:3]
def norm(v,t):
    n=np.zeros_like(v);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    for i in range(3):np.add.at(n,t[:,i],f)
    s=np.sign(np.einsum('ij,ij->',v[t[:,0]],f));return s*n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-9)
_sortir()
OS={}
def os_(n):
    if n not in OS:
        v=Z[n+'/v'].astype(float);t=Z[n+'/t'];OS[n]=(v,norm(v,t),cKDTree(v))
    return OS[n]
MIR={}
def mir(p,b):
    """points du côté droit vers le côté gauche, par l'os b"""
    if b not in MIR:
        from scipy.spatial import cKDTree as K
        r=Z[b+'_dx/v'].astype(float);l=Z[b+'_sn/v'].astype(float);rng=np.random.default_rng(0);r=r[rng.choice(len(r),4000)]*[-1,1,1];T=K(l);A=np.eye(3);o=l.mean(0)-r.mean(0)
        for i in range(80):
            q=r@A.T+o;e,j=T.query(q);k=e<np.percentile(e,92);A,o=fit(r[k],l[j[k]])
        MIR[b]=(A,o,np.median(e))
    A,o,_=MIR[b];return (p*[-1,1,1])@A.T+o
def patch(b,c,r,n=(None),aplati=None):
    v,nn,T=os_(b);c=v[T.query(c)[1]];i=np.array(T.query_ball_point(c,r));n0=nn[T.query(c)[1]];i=i[(nn[i]@n0)>.35];return v[i]
def pousser(p,oss,h):
    for _ in range(4):
        for b in oss:
            v,n,T=os_(b);d,i=T.query(p);s=((p-v[i])*n[i]).sum(-1);k=(s<h)&(d<18);p[k]+=(h-s[k])[:,None]*n[i[k]]*.8
    return p
def tendon(ventre,cible,oss,via=None,L=10,N=160,r=.9,prof=8,bout=None,rv=None,h=1.0,ov=None,fond=None,mi=None):
    """ventre : sommets ; cible : points sur l'os ; via : points de passage ; bout : point près duquel prendre l'extrémité du ventre"""
    rng=np.random.default_rng(1);c=cible.mean(0);d0=(via[0] if via is not None else c)
    if bout is None:bout=ventre[np.argsort(np.linalg.norm(ventre-d0,axis=1))[:60]].mean(0)
    u=d0-bout;u/=np.linalg.norm(u);s=(ventre-bout)@u;q=ventre[(np.linalg.norm(ventre-bout,axis=1)<(rv or 14))&(s>-L)];S=q[rng.choice(len(q),N)];S=S*.6+S.mean(0)*.4;I=cible[rng.choice(len(cible),N)]
    e=np.linalg.svd(np.eye(3)-np.outer(u,u))[0][:,:2];a=(S-S.mean(0))@e;b=(I-c)@e;a/=a.std()+1e-6;b/=b.std()+1e-6;i,j=linear_sum_assignment(((a[:,None]-b[None])**2).sum(-1));S,I=S[i],I[j]
    w=np.linspace(0,1,40)[:,None,None];
    sv=(ventre-S.mean(0))@u;la=np.linalg.norm(ventre-S.mean(0)-sv[:,None]*u,axis=1);def_=lambda a:(lambda k:ventre[k].mean(0) if k.sum()>8 else S.mean(0)-u*a)((np.abs(sv+a)<2.5)&(la<22))
    K=[def_(prof+6)+(S-S.mean(0))*.25,def_(prof*.5)*.6+(S.mean(0)-u*prof*.5)*.4+(S-S.mean(0))*.55,S*.8+S.mean(0)*.2]
    if fond is not None:K=[fond[0]+(S-S.mean(0))*.2,fond[1]+(S-S.mean(0))*.35]
    if via is not None:
        for k,p in enumerate(via):K.append(p+((S-S.mean(0))/(np.linalg.norm(S-S.mean(0),axis=1).max()+1e-6))*(ov or 2.0))
    if mi is not None:K+=[S*.7+I*.3+np.array(mi)*.8,S*.35+I*.65+np.array(mi)]
    K.append(I);K=np.array(K);l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K.mean(1),axis=0),axis=1))];x=np.linspace(0,l[-1],int(l[-1]/1.0)+2)
    from scipy.interpolate import PchipInterpolator
    P=PchipInterpolator(l,K,axis=0)(x);sh=P.shape;Q=P[:-2].reshape(-1,3);Q=pousser(Q,oss,h).reshape(sh[0]-2,sh[1],3)
    Q=nd.gaussian_filter1d(Q,1.5,axis=0,mode='nearest');Q=pousser(Q.reshape(-1,3),oss,h*.8).reshape(Q.shape);P=np.concatenate([Q,P[-2:]])
    P=np.concatenate([P[:-1]*(1-f)+P[1:]*f for f in(0,.33,.66)]+[P[-1:]]).reshape(-1,3)
    g=.45;lo=P.min(0)-5;n=np.ceil((P.max(0)+5-lo)/g).astype(int);G=np.zeros(n,bool);k=np.round((P-lo)/g).astype(int);G[tuple(k.T)]=1
    f=nd.distance_transform_edt(~G)*g;m=f<r+.8;f=nd.distance_transform_edt(m)*g;m=f>.8;m=nd.binary_fill_holes(m)
    f=np.where(m,nd.distance_transform_edt(m),-nd.distance_transform_edt(~m))*g;f=nd.gaussian_filter(np.clip(f,-3,3),1.3);m2=label(f>0);z=np.bincount(m2.ravel());z[0]=0;f[(m2!=z.argmax())&(m2>0)]=-.5
    v,t,_,_=marching_cubes(f,0);v=v*g+lo;v=lisse_t(v,t,8);q=v[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    return v.astype('f4'),(t[:,::-1] if V<0 else t).astype('i4'),abs(V)/1000
DX=dict(SS=np.array([-181,2,-297.]),IS=np.array([-187,14,-303.]),TMi=np.array([-186,20,-320.]),SSc=np.array([-163,-17,-318.]))
GROOVE=[(1336,276,250),(1330,279,252),(1318,280,253),(1310,275,250),(1302,283,256),(1294,286,262),(1286,288,263),(1278,292,264)]
DIST=[(1530,218,212),(1542,214,208),(1553,203,205)]
def faire(a):
    c,k=a;H,S,RA,U=[f'{b}_{c}' for b in('humerus','scapula','radius','ulna')];ve=lambda n:M[f'{n}_{c}/v'].astype(float);m=lambda p,b:p if c=='dx' else mir(p,b)
    if k in('SS','IS','TMi','SSc'):
        nm=dict(SS='supraspinatus',IS='infraspinatus',TMi='teres_minor',SSc='subscapularis')[k];r=dict(SS=11,IS=9,TMi=7,SSc=9)[k]
        return tendon(ve(nm),patch(H,m(DX[k][None],'humerus')[0],r),[H,S],rv=dict(SS=20,IS=22,TMi=14,SSc=24)[k],L=12,N=260,h=1.6,mi=(0,-9,-2) if k=='SSc' and c=='sn' else None)
    if k=='TMa':
        z=zone(H,'Crista tuberculi minoris');T=os_(H)[2];z=np.unique(np.concatenate([os_(H)[0][T.query_ball_point(p,2.5)] for p in z]),axis=0);return tendon(ve('teres_major'),z,[H],rv=22,L=12,N=260,h=1.2)
    if k=='BBl':
        v=modele(cp(GROOVE),'dx');v=m(v,'humerus');t=zone(S,'Tuberculum supraglenoideum').mean(0)
        hd=zone(H,'Caput humeri').mean(0);h0=os_(H)[0];top=h0[(np.linalg.norm(h0-(v[-1]+t)/2,axis=1)).argmin()]
        arc=[v[-1]*(1-f)+t*f+np.array([0,0,16*np.sin(np.pi*f)]) for f in(.25,.5,.75)];v=np.concatenate([v,arc]);v=pousser(v,[H],2.6)
        b=ve('biceps_brachii');z0=b[np.linalg.norm(b-v[0],axis=1).argmin()]
        sec=lambda a:(lambda q:q.mean(0)*.5+q[np.linalg.norm(q-z0,axis=1).argmin()]*.5)(b[np.abs(b[:,2]-z0[2]+a)<2])
        return tendon(b,patch(S,t,3.5),[H,S],via=v,bout=v[0]+(b[np.linalg.norm(b-v[0],axis=1).argmin()]-v[0]),rv=8,L=5,N=90,r=1.0,h=1.4,ov=2.0,fond=[sec(26),sec(10)])
    if k=='BBb':
        q=zone(S,'Processus coracoideus');v=os_(S)[0];w=v[cKDTree(q).query(v)[0]<6];tip=w[np.argsort((w@np.array([-.5 if c=='dx' else .5,-1,-.4])))[-1:]][0];return tendon(ve('biceps_brachii'),patch(S,tip,4.5),[S,H],rv=16,L=10,N=160,h=1.2)
    if k=='BBd':
        v=m(modele(cp(DIST),'dx'),'radius');z=zone(RA,'Tuberositas radii').mean(0);b=ve('biceps_brachii');lo=b[b[:,2]<b[:,2].min()+3].mean(0)
        return tendon(b,patch(RA,z,5),[RA,U,H],via=v[1:],bout=lo,rv=22,L=14,N=200,r=1.1,h=1.2,ov=2.8)
    if k=='TRd':
        o=zone(U,'Olecranon');v=os_(U)[0];w=v[cKDTree(o).query(v)[0]<8];top=w[w[:,2]>w[:,2].max()-9];top=top[top[:,1]>np.median(top[:,1])]
        b=np.concatenate([ve('triceps_brachii_caput_'+x) for x in('longum','laterale','mediale')]);lo=b[b[:,2]<b[:,2].min()+36];return tendon(lo,top,[H,U],bout=lo.mean(0),rv=46,L=40,N=420,h=1.5,prof=10)
    if k=='TRp':return tendon(ve('triceps_brachii_caput_longum'),patch(S,zone(S,'Tuberculum infraglenoideum').mean(0),6),[S,H],rv=16,L=10,N=200)
    if k=='ANC':return tendon(ve('anconeus'),patch(H,zone(H,'Epicondylus lateralis humeri').mean(0),5),[H,U],rv=10,L=8,N=120)
    if k=='CB':
        q=zone(S,'Processus coracoideus');v=os_(S)[0];w=v[cKDTree(q).query(v)[0]<6];tip=w[np.argsort((w@np.array([-.2 if c=='dx' else .2,-1,-.6])))[-1:]][0];return tendon(ve('coracobrachialis'),patch(S,tip,4.5),[S],rv=12,L=8,N=120)
T=dict(SS='supraspinatus',IS='infraspinatus',TMi='teres_minor',SSc='subscapularis',TMa='teres_major',BBl='biceps_brachii_caput_longum',BBb='biceps_brachii_caput_breve',BBd='biceps_brachii_distalis',TRd='triceps_brachii',TRp='triceps_brachii_caput_longum',ANC='anconeus',CB='coracobrachialis')
if __name__=='__main__':
    J=[(c,k) for c in('dx','sn') for k in T if len(sys.argv)<2 or k in sys.argv[1:]]
    with ProcessPoolExecutor(4) as P:r=list(P.map(faire,J))
    import os
    O=dict(np.load('/tmp/mus/tendons.npz')) if os.path.exists('/tmp/mus/tendons.npz') else {}
    for (c,k),(v,t,V) in zip(J,r):O[f'tendo_{T[k]}_{c}/v']=v;O[f'tendo_{T[k]}_{c}/t']=t;print(k,c,len(v),'%.1f cm3'%V,v.min(0).round(),v.max(0).round())
    np.savez('/tmp/mus/tendons.npz',**O);np.savez('/tmp/mus/tout.npz',**dict(M),**O)
