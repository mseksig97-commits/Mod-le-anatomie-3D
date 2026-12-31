"""Refait la peau d'une pièce qui se recoupe : volume plein par nombre d'enroulement, nouvelle surface sans pli ni recoupement, morceaux détachés raccordés. remailler.py <finis.npz> <filtre> : côté droit"""
import sys,re,time,numpy as np,open3d as o3d,igl
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import distance_transform_edt as edt,map_coordinates,label,gaussian_filter,find_objects
from scipy.spatial import cKDTree as K
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
from scipy.interpolate import PchipInterpolator
from skimage.measure import marching_cubes
from champ import scene
from ecarter_f import croise,reparer
T3=lambda a:o3d.core.Tensor(np.asarray(a,'f4'))
F=dict(np.load(sys.argv[1]))
vol=lambda v,t:float(np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])))/6000
def morceaux(v,t):e=np.concatenate([t[:,:2],t[:,1:]]);return cc(coo_matrix((np.ones(len(e)),e.T),shape=(len(v),)*2),False)
COL={'musculus_flexor_carpi_radialis_dx':[(-648,-207,-32,1),(-638,-201,-29,.95),(-628,-194,-26,.8),(-620,-188,-21,.66),(-612,-183,-17.5,.5),(-604,-179,-16,.38),(-596,-176.5,-14,.3),(-588,-176,-10.5,.24),(-578,-178,-3,.2),(-570,-181,5,.17),(-564,-183,11,.15)]}      # col redessiné par réduction de la coupe la plus basse : z, x, y, échelle
PONTS={'musculus_biceps_brachii_dx':[[(-168,-12,-298,1.7),(-171,-13,-312,2.2),(-172,-12.5,-328,3),(-172,-15,-345,5),(-173,-20,-365,9)],[(-187,-19,-522,7),(-189,-21,-538,7.5),(-192,-25,-552,7),(-196,-31,-566,5)]]}      # tendons redessinés : x, y, z, rayon
import os
if os.path.exists('ecu_l.npy'):PONTS['musculus_extensor_carpi_ulnaris_dx']=[np.load('ecu_l.npy').tolist()]
def un(n):
    t0=time.time();v,t=F[n+'/v'].astype(float),F[n+'/t'].astype(np.int64);A=np.linalg.norm(np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]),axis=1).sum()/2;ep=2000*abs(vol(v,t))/A
    h=float(np.clip(min(.6*np.sqrt(A/len(v)),ep/5),.3,.5));lo=v.min(0)-4*h;s=np.ceil((v.max(0)+4*h-lo)/h).astype(int)+1;k0=croise(v,t)[1]
    if vol(v,t)<0:t=t[:,::-1]
    S=scene([(v,t)]);D=np.empty(s,'f4');gy,gz=np.meshgrid(np.arange(s[1]),np.arange(s[2]),indexing='ij')
    for i in range(0,s[0],24):
        x=np.arange(i,min(i+24,s[0]));P=np.stack(np.broadcast_arrays(x[:,None,None],gy[None],gz[None]),-1)*h+lo;D[x]=S.compute_distance(T3(P)).numpy()
    B=D<1.8*h;q=np.argwhere(B);W=np.concatenate([igl.fast_winding_number(v,t.astype(np.int64),q[i:i+400000]*h+lo) for i in range(0,len(q),400000)]);sg=np.ones(s,'f4');sg[tuple(q.T)]=np.where(np.abs(W)>.5,-1,1)
    l,k=label(~B);ob=find_objects(l)
    pt=np.array([np.argwhere(l[o]==i)[0]+[z.start for z in o] for i,o in enumerate(ob,1)]);si=np.r_[1.,np.where(np.abs(igl.fast_winding_number(v,t,pt*h+lo))>.5,-1.,1.)];sg[~B]=si[l[~B]]      # un seul appel pour toutes les régions
    D*=sg;nm,lm=morceaux(v,t)
    no=np.zeros(v.shape);cr=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);[np.add.at(no,t[:,i],cr) for i in range(3)];no/=np.linalg.norm(no,axis=1,keepdims=True)+1e-12      # parties minces : âme pleine de 1,6 pas de rayon
    th=S.cast_rays(T3(np.concatenate([v-no*1e-3,-no],1)))["t_hit"].numpy();th=np.where(np.isfinite(th),th,99.);j=(th<3.2*h)&(np.median(th[K(v).query(v,k=24)[1]],axis=1)<3.6*h)      # voisinage mince aussi : pas de grain isolé
    AME=np.full(s,9.,'f4')
    if j.any():
        ax=v[j]-no[j]*th[j,None]/2;ax=ax[np.unique(np.round(ax/(.5*h)).astype(int),axis=0,return_index=True)[1]];r=4;g=np.stack(np.meshgrid(*[np.arange(-r,r+1)]*3,indexing='ij'),-1).reshape(-1,3);c=np.round((ax-lo)/h).astype(int)
        for i in range(0,len(ax),50000):
            I=np.clip(c[i:i+50000,None]+g[None],0,s-1);d=(np.linalg.norm(I*h+lo-ax[i:i+50000,None],axis=-1)-1.7*h).astype('f4');np.minimum.at(AME,tuple(I.reshape(-1,3).T),d.ravel())
    if nm>1:                                                             # raccord : fuseau entre les points les plus proches
        g=np.bincount(lm).argmax()
        for c in range(nm):
            if c==g:continue
            a,b=v[lm==c],v[lm==g];d,i=K(b).query(a);j=np.argsort(d)[:40];p0,p1=a[j].mean(0),b[i[j]].mean(0);u=p1-p0;L=np.linalg.norm(u);u/=L+1e-9;p0-=u*3;p1+=u*3;r=1.6
            a0=np.maximum(((np.minimum(p0,p1)-6-lo)/h).astype(int),0);a1=np.minimum(((np.maximum(p0,p1)+6-lo)/h).astype(int),s);I=np.stack(np.meshgrid(*[np.arange(x,y) for x,y in zip(a0,a1)],indexing='ij'),-1)*h+lo
            z=np.clip((I-p0)@u,0,np.linalg.norm(p1-p0));e=np.linalg.norm(I-p0-z[...,None]*u,axis=-1)-r;o=tuple(slice(x,y) for x,y in zip(a0,a1));D[o]=np.minimum(D[o],e);print(n,'raccord de',round(float(L),1),'mm')
    for L_ in PONTS.get(n,[]):
        L_=np.array(L_,float);a0=np.maximum(((L_[:,:3].min(0)-14-lo)/h).astype(int),0);a1=np.minimum(((L_[:,:3].max(0)+14-lo)/h).astype(int),s);o=tuple(slice(x,y) for x,y in zip(a0,a1));I=np.stack(np.meshgrid(*[np.arange(x,y) for x,y in zip(a0,a1)],indexing='ij'),-1)*h+lo;e=np.full(I.shape[:3],99.)
        for p,q_ in zip(L_[:-1],L_[1:]):
            u=q_[:3]-p[:3];z=np.clip((I-p[:3])@u/(u@u),0,1);e=np.minimum(e,np.linalg.norm(I-p[:3]-z[...,None]*u,axis=-1)-(p[3]+z*(q_[3]-p[3])))
        if L_[0,2]<-500 and 'biceps' in n:
            for vo in('musculus_brachialis_dx','musculus_pronator_teres_dx'):e=np.maximum(e,.4-scene([(F[vo+'/v'].astype(float),F[vo+'/t'])]).compute_signed_distance(T3(I)).numpy())
        k_=7. if L_[0,2]<-500 and 'biceps' in n else 2.;x=D[o];m_=np.maximum(k_-np.abs(x-e),0)/k_;D[o]=np.minimum(x,e)-m_*m_*k_/4
    if n in COL:
        c=np.array(COL[n]);z0=int(round((c[0,0]-lo[2])/h));gx,gy_=np.meshgrid(np.arange(s[0])*h+lo[0],np.arange(s[1])*h+lo[1],indexing='ij')
        def ell(z):                                                       # ellipse de même aire et de même axe que la coupe
            m_=D[:,:,z]<0;p_=np.c_[gx[m_],gy_[m_]];ce=p_.mean(0);w_,V_=np.linalg.eigh(np.cov((p_-ce).T));ra=min(np.sqrt(w_[1]/w_[0]),1.8);b_=np.sqrt(m_.sum()*h*h/np.pi/ra);a_=b_*ra;q_=(np.stack([gx,gy_],-1)-ce)@V_;return (np.hypot(q_[...,0]/b_,q_[...,1]/a_)-1)*b_,ce
        nb=int(62/h);S0,ce=ell(z0-int(9/h));c[:,1:3]+=(ce-c[0,1:3])*np.linspace(1,0,len(c))[:,None]**2
        for z in range(z0-nb,z0):
            b_=(z-z0+nb)/nb;b_=b_*b_*(3-2*b_);E_=ell(z)[0]*(1-b_)+S0*b_;D[:,:,z]=np.clip(D[:,:,z],-9,9)*(1-b_)+np.clip(E_,-9,9)*b_;AME[:,:,z]=9. if b_>.3 else AME[:,:,z]
        Zz=np.arange(z0,s[2])*h+lo[2];p=[PchipInterpolator(c[:,0],c[:,i])(np.clip(Zz,c[0,0],c[-1,0])) for i in(1,2,3)]
        for i,z in enumerate(range(z0,s[2])):
            k=p[2][i];X=[((gx-p[0][i])/k+c[0,1]-lo[0])/h,((gy_-p[1][i])/k+c[0,2]-lo[1])/h];D[:,:,z]=np.maximum(map_coordinates(S0,X,order=1,mode='nearest')*k,Zz[i]-c[-1,0])
        D[...]=np.clip(D,-9,9)
    G_=gaussian_filter(np.clip(D,-4*h,4*h),1.);cr_,k_=croise(v,t.astype(np.int64))
    if len(cr_):                                                          # près des anciens recoupements : fentes comblées, raccord adouci
        R_=int(3.5/h);I=D<0;C_=edt(edt(~I)<R_)>R_;C_|=I;SD=gaussian_filter((edt(~C_)-edt(C_)).clip(-8,8).astype('f4'),1.8)*h;z=np.ones(s,bool);z[tuple(np.round((v[cr_]-lo)/h).astype(int).T)]=0;w_=np.clip((9-edt(z)*h)/5,0,1).astype('f4')
        tk=gaussian_filter(I.astype('f4'),2.5/h)>.6;tk=np.clip(gaussian_filter((edt(~tk)*h<3).astype('f4'),2),0,1);w_*=tk;G_=G_*(1-w_)+np.minimum(SD,G_)*w_
    AM=gaussian_filter(np.clip(AME,-4*h,4*h),.6)
    if n in COL:AM[:,:,z0-int(50/h):]=9.
    D=np.minimum(G_,AM)
    for _ in range(6):                                                    # morceaux du volume final : reliés au plus grand par un fuseau
        lb_,k_=label(D<0,np.ones((3,3,3)));c_=np.bincount(lb_.ravel());c_[0]=0;g_=c_.argmax();r_=[i for i in np.argsort(-c_) if i!=g_ and c_[i]>40]
        if not r_:break
        a=np.argwhere(lb_==r_[0])*h+lo;b=np.argwhere(lb_==g_)*h+lo;d,i=K(b).query(a);j=np.argsort(d)[:60];p0,p1=a[j].mean(0),b[i[j]].mean(0);u=p1-p0;L=np.linalg.norm(u);u/=L+1e-9;p0=p0-u*2.5;p1=p1+u*2.5
        if L>12:print(n,'morceau trop loin',L);break
        a0=np.maximum(((np.minimum(p0,p1)-6-lo)/h).astype(int),0);a1=np.minimum(((np.maximum(p0,p1)+6-lo)/h).astype(int),s);I=np.stack(np.meshgrid(*[np.arange(x,y) for x,y in zip(a0,a1)],indexing='ij'),-1)*h+lo
        z=np.clip((I-p0)@u,0,np.linalg.norm(p1-p0));e=np.linalg.norm(I-p0-z[...,None]*u,axis=-1)-1.5;o=tuple(slice(x,y) for x,y in zip(a0,a1));D[o]=np.minimum(D[o],e);print(n,'morceau de',c_[r_[0]],'raccordé sur',round(float(L),1),'mm en',p0.round(),flush=True)
    w,f,_,_=marching_cubes(D,1.3e-3,spacing=(h,)*3);w=w+lo;m,lb=morceaux(w,f)
    if m>1:
        print(n,'morceaux après',sorted(np.bincount(lb))[-4:],flush=True)
        g=np.bincount(lb).argmax();z=lb==g;ix=np.cumsum(z)-1;f=ix[f[z[f].all(1)]];w=w[z]
    M=o3d.geometry.TriangleMesh(o3d.utility.Vector3dVector(w),o3d.utility.Vector3iVector(f.astype('i4')));M=M.filter_smooth_taubin(15)
    M0=M
    for r_ in (1.05,1.2,1.4,1.7,2.2,9):
        M=M0 if len(f)<=len(t)*r_ else M0.simplify_quadric_decimation(int(len(t)*r_))
        M.remove_degenerate_triangles();M.remove_duplicated_vertices();M.remove_duplicated_triangles();M.remove_unreferenced_vertices()
        if M.is_edge_manifold(False) and M.is_vertex_manifold():break
    M.remove_degenerate_triangles();M.remove_duplicated_vertices();w,f=np.asarray(M.vertices).copy(),np.asarray(M.triangles).astype(np.int64)
    if vol(w,f)<0:f=f[:,::-1]
    w,_,k1=reparer(w,f);e=np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),1);_,c=np.unique(e[:,0]*(1<<32)+e[:,1],return_counts=True)
    d,i=K(v).query(w,k=4);pw=1/(d+.05);pw/=pw.sum(1,keepdims=True);R={'v':w.astype('f4'),'t':f.astype('i4')}
    if vol(F[n+'/v'].astype(float),F[n+'/t'])<0:R['t']=R['t'][:,::-1].copy()
    for a in('T','p'):
        if n+'/'+a in F:x=F[n+'/'+a];R[a]=((x[i]*pw).sum(1) if x.ndim==1 else (x[i]*pw[...,None]).sum(1)).astype(x.dtype)
    dv=K(w).query(v)[0]
    return n,R,f"{n[9:]} pas {h:.2f} faces {len(t)} -> {len(f)} recoupes {k0} -> {k1} volume {vol(w,f)/abs(vol(v,F[n+'/t'].astype(np.int64))):.3f} arêtes hors 2 : {int((c!=2).sum())} morceaux {morceaux(w,f)[0]} écart p99 {np.percentile(dv,99):.2f} max {dv.max():.2f} {time.time()-t0:.0f}s"
if __name__=='__main__':
    N=[k[:-2] for k in F if k.endswith('/v') and not k[:-2].endswith('_sn') and re.search(sys.argv[2],k)]
    with ProcessPoolExecutor(4) as X:
        for n,R,m in X.map(un,N):
            print(m,flush=True)
            for k in[k for k in F if k.rsplit('/',1)[0]==n]:
                if k.rsplit('/',1)[1] not in R:print('  clé non reprise',k)
            F.update({n+'/'+k:x for k,x in R.items()})
    np.savez(sys.argv[1],**F)
