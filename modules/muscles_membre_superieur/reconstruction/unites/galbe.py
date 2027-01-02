"""Galbe : lisse chaque muscle fort le long de ses fibres, moins en travers, sans déplacer ses attaches. galbe.py <q> <sortie> [filtre]
Problème résolu sur la surface : (M W + K M^-1 K) x = M W x0, K anisotrope selon la fibre (la coordonnée p est constante le long d'une fibre)."""
import sys,glob,re,os,numpy as np
from scipy.sparse import coo_matrix,diags
import pypardiso
from scipy.spatial import cKDTree as K
from concurrent.futures import ProcessPoolExecutor
OS=dict(np.load('/tmp/ep/lisse.npz'));BV=np.concatenate([OS[k] for k in OS if k.endswith('/v')])
def normales(v,t):
    n=np.zeros_like(v);c=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    for i in range(3):np.add.at(n,t[:,i],c)
    return n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-12)
def epaisseur(v,t,n):
    """épaisseur locale : distance au point opposé de la surface, prise en médiane autour"""
    T=K(v);d=np.full(len(v),60.)
    for r in(2,4,7,11,16,23,32,44):
        j=np.flatnonzero(d>=60);e,i=T.query(v[j]-n[j]*r,k=6);op=((n[i]*n[j][:,None]).sum(2)<-.2)&(e<r*.55+1);h=op.any(1);d[j[h]]=r
    q=v[::max(1,len(v)//6000)];dd=d[::max(1,len(v)//6000)];return np.median(dd[K(q).query(v,k=min(12,len(q)))[1]],1)
def lisser(v,t,p,ten,Lf=90.,ct=1.3,Lt=(5.,45.),fixe=None):
    v=v.astype(float);p=p.astype(float);n=normales(v,t);ep=epaisseur(v,t,n)
    a,b,c=v[t[:,0]],v[t[:,1]],v[t[:,2]];e1=b-a;N=np.cross(e1,c-a);A2=np.linalg.norm(N,axis=1)+1e-9;N/=A2[:,None];A0=A2;A2=np.maximum(A2,.12*np.median(A2));x=e1/(np.linalg.norm(e1,axis=1,keepdims=True)+1e-9);y=np.cross(N,x)
    X=np.stack([np.zeros((len(t),2)),np.stack([(e1*x).sum(1),(e1*y).sum(1)],1),np.stack([((c-a)*x).sum(1),((c-a)*y).sum(1)],1)],1)
    # gradients des trois fonctions de base dans le plan
    G=np.stack([np.stack([X[:,(i+1)%3,1]-X[:,(i+2)%3,1],X[:,(i+2)%3,0]-X[:,(i+1)%3,0]],1) for i in range(3)],1)/A2[:,None,None]
    J=np.einsum('tij,tik->tjk',G,p[t]);C=np.einsum('tjk,tlk->tjl',J,J)                 # d : direction où p ne change pas
    d3=np.einsum('tjl,tj...->tl...',C,np.eye(2)[None].repeat(len(t),0));w,V=np.linalg.eigh(C);d2=V[:,:,0];d=d2[:,:1]*x+d2[:,1:]*y;net=np.clip((w[:,1]-w[:,0])/(w[:,1]+w[:,0]+1e-9),0,1)
    # direction de fibre lissée autour (tenseur moyen), projetée sur le triangle
    g=(a+b+c)/3;s=max(1,len(g)//9000);q=g[::s];Q=(d[:,:,None]*d[:,None,:]*net[:,None,None])[::s];m=Q[K(q).query(g,k=20)[1]].mean(1);P2=np.stack([x,y],1);m2=np.einsum('tia,tab,tjb->tij',P2,m,P2);w,V=np.linalg.eigh(m2);d2=V[:,:,1]
    et=ep[t].mean(1);lt=np.clip(ct*et,*Lt);tt=ten[t].mean(1);lf=np.maximum(lt,Lf*np.clip(.35+et/18,.35,1));kf,kt=(lf/6.283)**2,(lt/6.283)**2
    D=np.einsum('ti,tj->tij',d2,d2);H=kt[:,None,None]*np.eye(2)+(kf-kt)[:,None,None]*D
    S=np.einsum('tia,tab,tjb->tij',G,H,G)*(A2/2)[:,None,None];n_=len(v);I=np.repeat(t,3,1).ravel();Jj=np.tile(t,(1,3)).ravel();Ks=coo_matrix((S.ravel(),(I,Jj)),shape=(n_,n_)).tocsc()
    M=np.zeros(n_)
    for i in range(3):np.add.at(M,t[:,i],A2/6)
    M=np.maximum(M,.25*np.median(M));do=K(BV).query(v)[0] if fixe is None else fixe;W=1+400*np.exp(-(do/2.)**2)
    B=(diags(M*W)+Ks.T@diags(1/M)@Ks).tocsc();S_=pypardiso.PyPardisoSolver();B=B.tocsr();B.sort_indices();z=S_.solve(B,(M*W)[:,None]*v);S_.free_memory(everything=True);D_=z-v;q_=np.linalg.norm(D_,axis=1,keepdims=True);z=v+D_*np.minimum(1,10/(q_+1e-9))*(q_<40);return z,ep
NAP='obliquus_(ext|int)ernus_abd|transversus_abd|latissimus|trapezius|serratus|rhomboid|pectoralis_major'
def vol(v,t):q=v[t];return abs(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2])))/6000
def rug(v,t):
    """rugosité : écart type de la normale entre sommets voisins à 8 mm, en degrés"""
    n=normales(v,t);s=np.arange(0,len(v),max(1,len(v)//3000));d,i=K(v).query(v[s]+n[s]*0,k=2);T=K(v[s]);d,i=T.query(v[s],k=7);c=(n[s][i]*n[s][:,None]).sum(2);ok=c>0;return float(np.degrees(np.arccos(np.clip(c[ok],-1,1))).mean())
def un(a):
    f,o=a;z=np.load(f);v,t,p,T=z['v'],z['t'],z['p'],z['T'];import fast_simplification as fs
    if len(t)>90000:V,F=fs.simplify(np.ascontiguousarray(v,'f4'),np.ascontiguousarray(t.astype('i4')),target_count=90000,agg=3);i=K(v).query(V)[1];v,t,p,T=V,F,p[i],T[i]
    n=os.path.basename(f);x,ep=lisser(v,t,p,T,**(dict(Lf=150.,Lt=(30.,60.)) if re.search(NAP,n) else dict(Lf=float(np.clip(.6*np.linalg.norm(np.ptp(v,axis=0)),15,120)),ct=1.3,Lt=(4.,60.))));
    for _ in range(3):                                              # volume rendu par un décalage régulier de la surface
        q=x[t];S_=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2;x=x+normales(x,t)*np.clip((vol(v,t)-vol(x,t))*1000/S_,-.8,.8)
    k=(vol(v,t)/vol(x,t));dep=np.linalg.norm(x-v,axis=1);np.savez(f'{o}/{os.path.basename(f)}',v=x.astype('f4'),t=t,T=T,p=p.astype('f4'),ep=ep.astype('f4'));return os.path.basename(f)[:-4],len(t),rug(v,t),rug(x,t),1/k,np.percentile(dep,[50,95,100])
if __name__=='__main__':
    os.makedirs(sys.argv[2],exist_ok=True);L=[f for f in sorted(glob.glob(sys.argv[1]+'/*.npz')) if len(sys.argv)<4 or re.search(sys.argv[3],f)]
    with ProcessPoolExecutor(4) as E:
        for n,k,r0,r1,vv,d in E.map(un,[(f,sys.argv[2]) for f in L]):print(f'{n} {k} rugosité {r0:.1f} -> {r1:.1f} volume x{vv:.3f} déplacement {d.round(1)}',flush=True)
