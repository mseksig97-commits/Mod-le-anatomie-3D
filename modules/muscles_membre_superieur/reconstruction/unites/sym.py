"""Report de droite à gauche, os par os : miroir, recalage rigide de chaque os, mélange selon la distance, puis correction locale vers la surface de l'os."""
import sys,numpy as np;sys.path[:0]=['/tmp/mu']
from unite import BV,BN,norm_
from scipy.spatial import cKDTree as K
MIL=np.array([-1.,1,1]);_c={}
def paire(b):return b[:-3]+'_sn' if b.endswith('_dx') else b
def fit(a,b):
    ca,cb=a.mean(0),b.mean(0);U,_,Vt=np.linalg.svd((a-ca).T@(b-cb));d=np.sign(np.linalg.det(Vt.T@U.T));A=Vt.T@np.diag([1,1,d])@U.T;return A,cb-A@ca
def recale(b):
    if b not in _c:
        rng=np.random.default_rng(0);r=BV[b]*MIL;l=BV[paire(b)];s=r[rng.choice(len(r),min(5000,len(r)),replace=False)];T=K(l);A=np.eye(3);o=l.mean(0)-r.mean(0)
        for i in range(100):
            q=s@A.T+o;e,j=T.query(q);k=e<=np.percentile(e,90);A,o=fit(s[k],l[j[k]])
        q=r@A.T+o;e,j=T.query(q);w=l[j]-q;_c[b]=(A,o,float(np.median(e)),K(BV[b]),w)
    return _c[b]
_ct={}
def controles(b,n=120):
    if b not in _ct:
        A,o,_,T,w=recale(b);i=np.random.default_rng(1).choice(len(w),min(n,len(w)),replace=False);_ct[b]=(BV[b][i],(BV[b][i]*MIL)@A.T+o+w[i])
    return _ct[b]
def loin_des_os(p,os,pas=10.):
    """déplacement rigide local (moindres carrés mobiles) appuyé sur tous les os voisins à la fois : évite d'extrapoler loin d'un petit os"""
    P=np.concatenate([controles(b)[0] for b in os])*MIL;Q=np.concatenate([controles(b)[1] for b in os]);p=p*MIL;lo=p.min(0)-pas;n=np.ceil((p.max(0)-lo)/pas).astype(int)+2;g=np.stack(np.meshgrid(*[np.arange(x) for x in n],indexing='ij'),-1).reshape(-1,3);ut=K(p).query(g*pas+lo)[0]<pas*1.8;D=np.zeros((*n,3));out=[]
    for k in np.array_split(g[ut],max(1,ut.sum()//400)):
        x=k*pas+lo;d2=((x[:,None]-P[None])**2).sum(2);w=1/(d2+200.)**2;w/=w.sum(1,keepdims=True);ca=w@P;cb=w@Q;H_=np.einsum('ni,nij,nik->njk',w,P[None]-ca[:,None],Q[None]-cb[:,None]);H_+=np.eye(3)*20.;U,_,Vt=np.linalg.svd(H_);s=np.sign(np.linalg.det(np.einsum('nji,nkj->nik',Vt,U)));E=np.tile(np.eye(3),(len(k),1,1));E[:,2,2]=s;R=np.einsum('nji,njk,nlk->nil',Vt,E,U);D[tuple(k.T)]=np.einsum('nij,nj->ni',R,x-ca)+cb-x
    from scipy.ndimage import map_coordinates as mc
    c=((p-lo)/pas).T;return p+np.stack([mc(D[...,i],c,order=1) for i in range(3)],1)
def reporter(p,os,puis=3,locale=6.,loin=None):
    """p : points du côté droit ; os : os du côté droit (ou médians) qui portent la pièce"""
    os=[b for b in os if paire(b) in BV];W=[];Q=[];dm=np.full(len(p),1e9)
    for b in os:
        A,o,_,T,w=recale(b);d,i=T.query(p,k=8);g=np.exp(-(d/locale)**2);q=(p*MIL)@A.T+o+(w[i]*g[...,None]).sum(1)/(g.sum(1)+1.)[:,None];dm=np.minimum(dm,d[:,0]);Q.append(q);W.append(1/(d[:,0]+3)**puis)
    W=np.array(W);W/=W.sum(0);r=(np.array(Q)*W[...,None]).sum(0);a=np.clip((dm-6)/14,0,1);a=(a*a*(3-2*a))[:,None];return r*(1-a)+loin_des_os(p,sorted(set(os)|{b for b in(loin or[]) if paire(b) in BV}))*a if a.any() else r
if __name__=='__main__':
    for b in BN:
        if not b.endswith('_dx') and b.startswith(('vert','os_sac','man','corp')) or b.endswith('_dx') and b.startswith(('hum','scap','clav','ulna','rad','os_coxae','fem','tib','fib','costa','os_metac','os_metat','talus','calc')):
            q=BV[b]*MIL;l=BV[paire(b)];A,o,e,_,_=recale(b);v=l.mean(0)-q.mean(0);a=np.degrees(np.arccos(np.clip((np.trace(A)-1)/2,-1,1)));print(f'{b:28s} décalage {np.round(v,1)} rotation {a:4.1f}° écart après recalage {e:.2f}')
