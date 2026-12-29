import sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix,diags
PAS=.9375;O=-239.53125;Z=np.load('/tmp/ex4/tout.npz');U=None
noms=sorted({k.split('/')[0] for k in Z.files})
SANS=('costa','manubrium','corpus','humerus','radius','ulna','cartilago','processus_xi','vertebra_cervicalis_1','vertebra_cervicalis_2')
# os ou l'exces est confirme sur les cryosections (ou tubulaires de meme type) ; ailleurs, seulement la ou la corticale est dense
PLEIN=('femur','tibia','fibula','clavicula','scapula','os_coxae','os_metacarpi','os_metatarsi')
import json;CR={s['id'] for s in json.load(open('modules/crane/structures.json'))}
A_FAIRE=[n for n in noms if not n.startswith(SANS) and n not in CR]
def normales(v,t):
    a=v[t];n=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]);N=np.zeros_like(v);[np.add.at(N,t[:,i],n) for i in range(3)];N/=np.linalg.norm(N,axis=1)[:,None]+1e-9
    return N if np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()>0 else -N
def adj(n,t):
    e=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)).tocsr();A.data[:]=1;return diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def volume(v,t):a=v[t];return abs(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum())/6000
R=np.arange(-3,1.51,.125);I0=int(np.argmin(abs(R)))
def un(n):
    Z=np.load('/tmp/ex4/tout.npz');u=np.load('/tmp/ep/uh.npy',mmap_mode='r');v,t=Z[n+'/v'].astype(float),Z[n+'/t'];cb=Z[n+'/comble'].astype(float)
    lo=np.maximum(np.floor([(-138-v[:,2].max()),(v[:,1].min()-O)/PAS,(v[:,0].min()-O)/PAS]).astype(int)-8,0);hi=np.ceil([(-138-v[:,2].min()),(v[:,1].max()-O)/PAS,(v[:,0].max()-O)/PAS]).astype(int)+8
    b=u[tuple(slice(a,c) for a,c in zip(lo,hi))].astype(np.float32);N=normales(v,t);A=adj(len(v),t)
    P=v[:,None]+R[None,:,None]*N[:,None];c=nd.map_coordinates(b,[-138-P[...,2]-lo[0],(P[...,1]-O)/PAS-lo[1],(P[...,0]-O)/PAS-lo[2]],order=1,mode='nearest')
    i0=int(np.argmin(abs(R-.5)));pk=c[:,:i0+1].argmax(1);mx=c[np.arange(len(v)),pk]
    # le pic retenu est le premier pic en venant de l'exterieur (corticale), pas l'os spongieux profond
    th=np.clip(.5*mx,250,700);sous=(c<th[:,None])&(np.arange(len(R))[None]>=pk[:,None]);ok=sous.any(1);j=sous.argmax(1);j=np.maximum(j,1);i=np.arange(len(v))
    c1,c0=c[i,j],c[i,j-1];f=np.clip((c0-th)/np.maximum(c0-c1,1e-3),0,1);d=R[j-1]+f*.125
    m=np.where(np.arange(len(R))[None]>=pk[:,None],c,9e9).argmin(1);d=np.where(ok,d,np.clip(R[m],-.5,0));d=np.clip(d,-3,.5)
    # signal trop bas (corticale mince) : mi-hauteur non fiable, deplacement borne
    s=mx.copy()
    for _ in range(25):s=.4*s+.6*(A@s)
    fa=np.clip((s-700)/300,0,1);
    for _ in range(10):cb=np.maximum(cb,.9*(A@cb))
    fa=fa*(1-np.clip(cb,0,1));brut=d.copy();d=fa*d+(1-fa)*(np.clip(d,-.3,.2) if n.startswith(PLEIN) else 0)
    k=25
    for _ in range(k):d=.4*d+.6*(A@d)
    d=np.minimum(d,np.where(ok,.5,0))
    # lames minces : au plus un quart de l'epaisseur locale par face ; puis on relache la ou des faces se retournent
    ep=np.full(len(v),9.);sel=np.flatnonzero(d<-.05);T=cKDTree(v);dd,ii=T.query(v[sel],k=160,distance_upper_bound=4.);bon=ii<len(v);w=v[np.minimum(ii,len(v)-1)]-v[sel][:,None]
    h=-np.einsum('ijk,ik->ij',w,N[sel]);op=np.einsum('ijk,ik->ij',N[np.minimum(ii,len(v)-1)],N[sel])<-.3;h=np.where(bon&op&(h>0)&(h>.6*dd),h,9.);ep[sel]=h.min(1)
    for _ in range(3):ep=np.minimum(ep,.2*ep+.8*(A@ep))
    d=np.maximum(d,-.25*ep)
    fn=lambda x:np.cross(x[t[:,1]]-x[t[:,0]],x[t[:,2]]-x[t[:,0]])
    n0=fn(v);l=lambda a:a/(np.linalg.norm(a,axis=1)[:,None]+1e-12);avant=0;Ns=N.copy()
    for _ in range(6):Ns=l(.5*Ns+.5*(A@Ns))
    sgn=np.sign((l(fn(v))*l(Ns[t].sum(1))).sum());n0=sgn*l((Ns[t]).sum(1));q=v+Ns*d[:,None];agit=np.abs(d)>.03
    for it in range(40):   # lissage local (Taubin) la ou des faces se retournent
        mal=((l(fn(q))*n0).sum(1)<.2)&agit[t].any(1)
        if it==0:avant=mal.sum()
        if not mal.any():break
        z=np.zeros(len(v));z[t[mal]]=1
        for _ in range(3):z=np.maximum(z,.8*(A@z))
        z=np.clip(z*1.5,0,1)[:,None];q=q+.6*z*(A@q-q);q=q-.5*z*(A@q-q)
    n_mal=(((l(fn(q))*n0).sum(1)<.2)&agit[t].any(1)).sum();d=np.einsum('ij,ij->i',q-v,Ns);return n,q.astype(np.float32),d.astype(np.float32),(volume(v,t),volume(q,t),np.median(d),*np.percentile(d,(5,95)),fa.mean(),(~ok).mean(),avant,n_mal)
if __name__=='__main__':
    import os
    if not os.path.exists('/tmp/ep/uh.npy'):np.save('/tmp/ep/uh.npy',np.load('/tmp/sq/volume.npz')['uh'])
    cib=[n for n in A_FAIRE if len(sys.argv)<2 or any(a in n for a in sys.argv[1:])]
    with ProcessPoolExecutor(4) as p:r=list(p.map(un,cib))
    np.savez('/tmp/ep/minces.npz',**{f'{n}/{k}':a for n,q,d,_ in r for k,a in(('v',q),('d',d))})
    print(len(cib),'nom  vol av/ap  med p5 p95  part mi-hauteur  sans bord')
    for n,_,_,s in r:print(f'{n:38s}',*['%.2f'%x for x in s])
