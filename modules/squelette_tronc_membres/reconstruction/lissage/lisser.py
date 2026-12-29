"""Lisse le grain de chaque os, un par un (Taubin, sans retrait), sommets bornes autour de leur position d'origine.
Usage : lisser.py entree.npz sortie.npz [passes] [borne mm]"""
import sys,numpy as np;sys.path.insert(0,'/tmp/ep')
from concurrent.futures import ProcessPoolExecutor
from scipy.sparse import coo_matrix,diags
from scipy.spatial import cKDTree
E,S=sys.argv[1:3];K=int(sys.argv[3]) if len(sys.argv)>3 else 60;B=float(sys.argv[4]) if len(sys.argv)>4 else .5
def adj(n,t):
    e=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)).tocsr();A.data[:]=1;return diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def fn(v,t):return np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
def vol(v,t):return np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()/6
def l(a):return a/(np.linalg.norm(a,axis=1)[:,None]+1e-12)
def grain(v,t,A):   # angle median entre la normale d'un sommet et la moyenne de ses voisins, en degres
    N=np.zeros_like(v);f=fn(v,t);[np.add.at(N,t[:,i],f) for i in range(3)];N=l(N);return np.degrees(np.median(np.arccos(np.clip((N*l(A@N)).sum(1),-1,1)))),N
BB=None
def un(n):
    global BB
    Z=np.load(E)
    if BB is None:BB={k[:-2]:(Z[k].min(0),Z[k].max(0)) for k in Z.files if k.endswith('/v')}
    v0=Z[n+'/v'].astype(float);t=Z[n+'/t'];A=adj(len(v0),t);g0,N0=grain(v0,t,A)
    if vol(v0,t)<0:N0=-N0
    # lames minces : la borne suit l'epaisseur locale, pour que les deux faces ne se croisent pas
    T=cKDTree(v0);ep=np.full(len(v0),9.)
    for a in range(0,len(v0),40000):
        x=v0[a:a+40000];d,i=T.query(x,k=100,distance_upper_bound=3.);ok=i<len(v0);i=np.minimum(i,len(v0)-1);w=v0[i]-x[:,None];h=-np.einsum('ijk,ik->ij',w,N0[a:a+40000]);op=np.einsum('ijk,ik->ij',N0[i],N0[a:a+40000])<-.3
        ep[a:a+40000]=np.where(ok&op&(h>.6*d),h,9.).min(1)
    # contacts : pres d'un os voisin, la borne tombe a 0,4 fois l'intervalle, pour ne creer aucun chevauchement
    ec=np.full(len(v0),9.);lo,hi=v0.min(0)-3,v0.max(0)+3
    for m in {k.split('/')[0] for k in Z.files}-{n}:
        a,c=BB[m]
        if (a<hi).all() and (c>lo).all():
            w=Z[m+'/v'];w=w[((w>lo)&(w<hi)).all(1)]
            if len(w):ec=np.minimum(ec,cKDTree(w).query(v0,distance_upper_bound=3.)[0])
    ar=np.median(np.linalg.norm(v0[t[:,0]]-v0[t[:,1]],axis=1));cart=n.startswith('cartilago');k=160 if cart else int(min(K/ar**2,3.5*K if ar<.7 and n.startswith(('humerus','radius','ulna')) else 1.8*K))
    fin=n.startswith(('os_ethmo','os_lacri','os_palat','vomer','os_sphen','os_nasale'));k=15 if fin else k   # os papyraces : lissage minimal
    b=np.minimum(1. if cart else .15 if fin else B,np.minimum(.3*ep,.4*ec))[:,None];v=v0.copy()
    for _ in range(k):
        v=v+.5*(A@v-v);v=v-.52*(A@v-v);d=v-v0;r=np.linalg.norm(d,axis=1)[:,None];v=v0+d*np.minimum(1,b/np.maximum(r,1e-9))
    for _ in range(3):   # efface les marques de la borne, sauf aux contacts
        z=np.clip(b/B,0,1);v=v+.33*z*(A@v-v);v=v-.34*z*(A@v-v)
    # le lissage gonfle un peu les pieces fines : retour au volume d'origine par un decalage uniforme, hors contacts
    for _ in range(3):
        N1=grain(v,t,A)[1];N1=N1*np.sign(vol(v,t));f=np.linalg.norm(fn(v,t),axis=1)/6;pa=np.zeros(len(v));[np.add.at(pa,t[:,i],f) for i in range(3)];z=np.clip(b[:,0]/B,0,1);dv=abs(vol(v,t))-abs(vol(v0,t));v=v-N1*(z*np.clip(dv/max((pa*z).sum(),1e-9),-.15,.15))[:,None]
    g1,_=grain(v,t,A);d=np.linalg.norm(v-v0,axis=1);dn=np.abs(((v-v0)*N0).sum(1));fl=((l(fn(v,t))*l(N0[t].sum(1)*np.sign(vol(v0,t)))).sum(1)<0).sum()
    return n,v.astype(np.float32),(g0,g1,np.median(dn),np.percentile(dn,95),d.max(),100*(vol(v,t)/vol(v0,t)-1),fl,np.linalg.norm(v.mean(0)-v0.mean(0)),*(np.ptp(v,0)-np.ptp(v0,0)))
if __name__=='__main__':
    Z=np.load(E);N=sorted({k.split('/')[0] for k in Z.files});N=[n for n in N if len(sys.argv)<6 or any(n.startswith(a) for a in sys.argv[5:])]
    with ProcessPoolExecutor(4) as p:R=list(p.map(un,sorted(N,key=lambda n:-len(n))))
    o={k:Z[k] for k in Z.files if k.split('/')[0] in set(N)};o.update({n+'/v':v for n,v,_ in R});np.savez(S,**o)
    import pickle;pickle.dump({n:s for n,_,s in R},open(S+'.pkl','wb'));X=np.array([s[:8] for _,_,s in R]);print('grain avant/apres mediane %.1f %.1f deg'%tuple(np.median(X[:,:2],0)),'dep normal median %.3f p95 max %.3f max absolu %.2f'%(np.median(X[:,2]),X[:,3].max(),X[:,4].max()),'volume %% %.2f a %.2f'%(X[:,5].min(),X[:,5].max()),'faces retournees',X[:,6].sum(),'centre max %.3f mm'%X[:,7].max())
    for n,_,s in sorted(R,key=lambda r:-abs(r[2][5]))[:8]:print(n,np.round(s,2))
