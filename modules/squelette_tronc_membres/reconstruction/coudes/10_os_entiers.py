import sys,pickle,re,numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as Ro
from scipy.sparse import coo_matrix,diags
from skimage.measure import marching_cubes
s=sys.argv[1];z0=np.load('/tmp/sq/maillages.npz');u=np.load('/tmp/sq/volume.npz')['uh'];pas=.9375;O=-239.53;H=.5;out={}
src=open('/tmp/ret.py').read();exec(src[src.index('PL={'):src.index('for c,f in')])
def normales(v,t):
    a=v[t];n=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]);N=np.zeros_like(v);[np.add.at(N,t[:,i],n) for i in range(3)];N/=np.linalg.norm(N,axis=1)[:,None]+1e-9
    return N if np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()>0 else -N
def adj(n,t):
    e=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)).tocsr();A.data[:]=1;return diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def taubin(v,A,k):
    for _ in range(k):
        v=v+.5*(A@v-v);v=v-.53*(A@v-v)
    return v
def affiner(v,t):   # bord externe a mi-hauteur du signal, mesure le long de la normale
    N=normales(v,t);A=adj(len(v),t);r=np.arange(-3,1.51,.25);P=v[:,None]+r[None,:,None]*N[:,None]
    c=nd.map_coordinates(u.astype(np.float32),[-138-P[...,2],(P[...,1]-O)/pas,(P[...,0]-O)/pas],order=1,mode='nearest');th=np.clip(.5*c.max(1),250,700);k=c>=th[:,None];j=len(r)-1-k[:,::-1].argmax(1);d=np.clip(r[j],-3,.5);d[~k.any(1)]=0
    e_=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];o_=np.argsort(e_[:,0],kind='stable');mx=c.max(1)
    for _ in range(25):mx=.4*mx+.6*(A@mx)
    fa=np.clip((mx-700)/300,0,1);d=fa*d+(1-fa)*np.clip(d,-.3,.2)
    for _ in range(25):d=.4*d+.6*(A@d)
    return v+N*d[:,None],d
q=np.load(f'/tmp/cryo/recal5_{s}.npz')
for o,d in pickle.load(open(f'/tmp/cryo/fus_{s}.pkl','rb')).items():
    v0,t0=z0[f'{o}_{s}/v'].astype(float),z0[f'{o}_{s}/t'];v0,dep=affiner(v0,t0);N0=normales(v0,t0)
    f=nd.gaussian_filter(d['f'],1.3);p3=nd.gaussian_filter(d['f'],3. if s=='sn' else 4.5)
    if o=='humerus':
        b=nd.gaussian_filter(nd.binary_dilation(d['pont'],iterations=6 if s=='sn' else 9).astype(np.float32),2 if s=='sn' else 3);f=b*np.minimum(p3+.15,9)+(1-b)*f
        c={'dx':'g','sn':'d'}[s];K='humerusG_dx' if s=='dx' else 'humerusbas_sn';p=q[K];R=Ro.from_rotvec(p[:3]).as_matrix();k=sorted(PL[c]);pts=[]
        for i in np.arange(k[0]-4,k[-1]+4.1,.5):
            e=np.array([[np.interp(i,k,[PL[c][j][a][b_] for j in k]) for b_ in(0,1)] for a in(0,1)]);w=np.linspace(-.6,1.6,60)[:,None];l=e[0]*(1-w)+e[1]*w;pts.append(np.c_[(l[:,0]+(230 if c=='g' else 1500)-1024)*.33,-(l[:,1]-568)*.33,np.full(60,-437-i/3)])
        X=np.concatenate(pts);X=(X-p[6:9])@R.T+p[6:9]+p[3:6]
        e=np.ones(f.shape,bool);ix=np.round((X-d['lo'])/H).astype(int);e[tuple(ix.T)]=False;pl=nd.gaussian_filter(nd.distance_transform_edt(e,sampling=H).astype(np.float32),.8)-.85
        n0=(f<0);g=np.minimum(f,np.where(nd.distance_transform_edt(nd.distance_transform_edt(~n0,sampling=H)<=7,sampling=H)>7.3,pl,9));plancher=(g<0)&~n0;f=g;print(o,s,'plancher mm3',plancher.sum()*H**3)
    if o=='ulna' and s=='dx':   # 20 mm environ : bord lateral hors du scanner et hors des coupes, interpole entre deux sections entieres
        zz_=d['lo'][2]+np.arange(f.shape[2])*H;k1,k2=(int(np.argmin(abs(zz_-q_))) for q_ in(-652.,-675.));pas_=np.array([.276,-.66])   # deplacement de l'os (x, y) par mm vers le bas
        X_,Y_=np.meshgrid(np.arange(f.shape[0]),np.arange(f.shape[1]),indexing='ij');R_=np.hypot(d['lo'][0]+X_*H,d['lo'][1]+Y_*H)
        for k in range(k2+1,k1):
            w_=(k1-k)/(k1-k2);c_=lambda kk:nd.map_coordinates(f[:,:,kk],[X_-pas_[0]*(kk-k),Y_-pas_[1]*(kk-k)],order=1,mode='nearest')
            g_=(1-w_)*c_(k1)+w_*c_(k2);b_=np.clip((R_-233)/3,0,1);n_=b_*np.minimum(f[:,:,k],g_)+(1-b_)*f[:,:,k];d['ajout'][:,:,k]|=(n_<0)&(f[:,:,k]>=0);f[:,:,k]=n_
        f=nd.gaussian_filter(f,.7)
    lo=np.minimum(d['lo'],v0.min(0)-3);n=np.ceil((np.maximum(d['lo']+np.array(f.shape)*H,v0.max(0)+3)-lo)/H).astype(int);sh=np.round((d['lo']-lo)/H).astype(int);lo=d['lo']-sh*H
    F=np.full(n+2,6.,np.float32);s_=tuple(slice(a,a+b) for a,b in zip(sh,f.shape));zz=lo[2]+np.arange(F.shape[2])*H;z1,z2=d['lo'][2],d['lo'][2]+f.shape[2]*H
    m=np.zeros(F.shape,bool);ix=np.round((v0-lo)/H).astype(int);m[tuple(ix.T)]=True;m=nd.binary_dilation(m,iterations=5);J=np.argwhere(m);Q=lo+J*H
    D,k=cKDTree(v0).query(Q,k=3,workers=2);sd=np.einsum('ijk,ijk->ij',Q[:,None]-v0[k],N0[k]).mean(1);old=np.full(F.shape,6.,np.float32);old[tuple(J.T)]=np.clip(sd,-6,6);ii_=nd.distance_transform_edt(~m,return_distances=False,return_indices=True);old=np.where(m,old,np.where(old[tuple(ii_)]<0,-6,6));del ii_
    w=np.clip((z2-3-zz)/12,0,1) if o=='humerus' else np.clip((zz-z1-3)/12,0,1);w=w[None,None,:]
    new=np.full(F.shape,8.,np.float32);new[s_]=f;F=w*np.clip(new,-6,6)+(1-w)*old
    m=F<0;l,_=nd.label(m);t=np.bincount(l.ravel());t[0]=0;F=np.where(l==t.argmax(),F,np.maximum(F,.3));l,_=nd.label(F>=0);F[(l>0)&(l!=l[0,0,0])]=-.5
    F[[0,-1]]=6;F[:,[0,-1]]=6;F[:,:,[0,-1]]=6
    v,t,_,_=marching_cubes(F,0,gradient_direction='ascent');A=adj(len(v),t);v=taubin(v,A,12);i=np.clip(np.round(v).astype(int),0,np.array(F.shape)-1)
    W=np.zeros(F.shape,np.float32);W[s_]=d['wj'];W=W*w;cr_=W[tuple(i.T)];mk=np.zeros(F.shape,bool);mk[s_]=nd.binary_dilation(d['pont']|d['ajout']) if o!='humerus' else nd.binary_dilation(d['pont']|d['ajout']|plancher);v=v*H+lo
    a=v[t];sg=np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum();t=t if sg>0 else t[:,::-1];e=np.sort(np.r_[t[:,:2],t[:,1:],t[:,::2]],1);_,cn=np.unique(e,axis=0,return_counts=True)
    print(o,s,len(v),'ouvertes',(cn==1).sum(),'euler',len(v)-len(cn)+len(t),'vol cm3 %.1f'%(abs(sg)/6000),'deplacement median ancien %.2f'%np.median(dep),'z',v[:,2].min().round(),v[:,2].max().round(),flush=True)
    out[f'{o}_{s}/v']=v.astype(np.float32);out[f'{o}_{s}/t']=t.astype(np.int32);out[f'{o}_{s}/coupes']=cr_.astype(np.float32);out[f'{o}_{s}/comble']=mk[tuple(i.T)]
np.savez(f'/tmp/cryo/entier_{s}.npz',**out)
