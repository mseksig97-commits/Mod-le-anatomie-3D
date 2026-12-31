"""Extrémité antérieure des côtes 1 à 10 et cartilages costaux droits redessinés. La côte garde sa forme jusqu'à 45 mm environ du joint ;
au-delà, section ovale régulière qui prolonge la côte. Le cartilage part de la même section et va, d'un trait, au sternum ou au cartilage du dessus. cotes.py <entrée.npz> <sortie.npz> [os régularisés.npz, pour l'appui sur le sternum]"""
import sys;sys.path[:0]=['/tmp/ep1','/tmp/ct','/tmp/mu','/tmp/sy'];import numpy as np
from scipy.interpolate import CubicSpline,PchipInterpolator
from scipy.ndimage import gaussian_filter,gaussian_filter1d
from scipy.spatial import cKDTree as KD
import igl,open3d as o3d
from skimage.measure import marching_cubes
from champ import scene,champ
from mes import marche
T=o3d.core.Tensor;o=np.load(sys.argv[1]);PAS=.55
sg=lambda x,a,b:(lambda t:t*t*(3-2*t))(np.clip((x-a)/(b-a),0,1))
def sd(v,t,G):
    """distance signée sur la grille G, négative dedans, exacte près de la surface"""
    return -champ(scene([(v,t)]),G[0,0,0],G.shape[:3],PAS,b=4.)
def tube(C,a,b,dirA,n=48,e=2.4):
    """C centres, a demi-hauteur, b demi-épaisseur, dirA direction de la hauteur ; section superelliptique, bouts plats"""
    t=np.gradient(C,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True);A=dirA-(dirA*t).sum(1,keepdims=True)*t;A/=np.linalg.norm(A,axis=1,keepdims=True);Bv=np.cross(t,A);th=np.linspace(0,2*np.pi,n,endpoint=False);c,s=np.cos(th),np.sin(th);c=np.sign(c)*abs(c)**(2/e);s=np.sign(s)*abs(s)**(2/e)
    V=(C[:,None]+a[:,None,None]*c[None,:,None]*A[:,None]+b[:,None,None]*s[None,:,None]*Bv[:,None]);m=len(C);V=np.r_[V.reshape(-1,3),C[:1],C[-1:]];I=np.arange(m*n).reshape(m,n);J=np.roll(I,-1,1);F=[np.c_[I[:-1].ravel(),J[:-1].ravel(),J[1:].ravel()],np.c_[I[:-1].ravel(),J[1:].ravel(),I[1:].ravel()],np.c_[np.full(n,m*n),J[0],I[0]],np.c_[np.full(n,m*n+1),I[-1],J[-1]]];return V,np.concatenate(F)
def fil(P,pas=1.):
    P=np.array(P,float);s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];q=CubicSpline(s,P,bc_type='natural')(np.linspace(0,s[-1],600));L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))];u=np.linspace(0,L[-1],int(L[-1]/pas)+2);return np.stack([np.interp(u,L,q[:,i]) for i in range(3)],1),u
def mailler(f,lo,n):
    v,t,_,_=marching_cubes(f,0.);v=v*PAS+lo;m=o3d.geometry.TriangleMesh(o3d.utility.Vector3dVector(v),o3d.utility.Vector3iVector(t[:,::-1].astype(np.int32)));L,c,_=m.cluster_connected_triangles();L,c=np.asarray(L),np.asarray(c);m.remove_triangles_by_mask(L!=c.argmax());m.remove_unreferenced_vertices();m=m.filter_smooth_taubin(20).simplify_quadric_decimation(n);v,t=np.asarray(m.vertices),np.asarray(m.triangles)
    if np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()<0:t=t[:,::-1]
    return v,t
px=lambda x,y:(-55+(x-500)*.15,-540-(y-500)*.15)
cart=scene([(o[f'cartilago_costalis_{i:02d}_dx/v'],o[f'cartilago_costalis_{i:02d}_dx/t']) for i in range(1,11)])
def prof(x,z):
    """profondeur du cartilage actuel, au milieu de son épaisseur"""
    a=cart.cast_rays(T(np.array([[x,-150,z,0,1,0],[x,60,z,0,-1,0]],'f4')))['t_hit'].numpy();return (a[0]-150+60-a[1])/2 if np.isfinite(a).all() else None
st=np.concatenate([o[k+'/v'] for k in('manubrium_sterni','corpus_sterni','processus_xiphoideus')]);OS=np.load(sys.argv[3]) if len(sys.argv)>3 else o;ST=[(OS[k+'/v'].astype(float),OS[k+'/t']) for k in('manubrium_sterni','corpus_sterni','processus_xiphoideus')]
# trajets choisis de face (x, z), relevés sur l'axe des cartilages actuels ; 8 à 10 finissent contre le cartilage du dessus
VIA={6:[(435,302),(520,272),(600,205),(690,115)],7:[(330,545),(430,535),(520,470),(620,355),(720,235),(795,140)],8:[(205,795),(300,755),(395,690),(476,603),(536,510),(582,428)],9:[(140,945),(230,895),(312,815),(385,733)],10:[(75,1030),(122,995),(165,953)]}
R={}
def prepare(i):
    v=o[f'costa_{i:02d}_dx/v'].astype(float);c=o[f'cartilago_costalis_{i:02d}_dx/v'].astype(float);D,_=KD(c).query(v);J=v[D<2.].mean(0);s=np.linalg.norm(v-J,axis=1)
    p=v[(s>70)&(s<74)].mean(0);M=[m for m in marche(v,p,J-p) ];k=[j for j,m in enumerate(M) if np.linalg.norm(m[0]-J)<16];M=M[:k[0]] if k else M
    C=np.array([m[0] for m in M]);H=np.array([m[2] for m in M]);A=np.array([m[3] for m in M]);A*=np.sign((A*A[0]).sum(1,keepdims=True));return J,C,H,A
def trajet(i,J,C):
    if i<6:
        c=o[f'cartilago_costalis_{i:02d}_dx/v'].astype(float);d,_=KD(st).query(c);S=c[d<np.sort(d)[max(20,len(d)//50)]+1.].mean(0);S=S+(S-J)/np.linalg.norm(S-J)*3;m=(J+S)/2;w=c[np.abs((c-m)@((S-J)/np.linalg.norm(S-J)))<4];m2=w.mean(0) if len(w)>8 else m;return [J,(m+2*m2)/3,S]
    P=[J]
    for q in VIA[i]:
        x,z=px(*q);P.append([x,prof(x,z),z])
    if i<8:
        c=o[f'cartilago_costalis_{i:02d}_dx/v'].astype(float);b=st[np.abs(st[:,2]-(-474 if i==6 else -484))<3];b=b[b[:,0]<b[:,0].min()+3].mean(0);P.append(b+([2.5,0,0] if i==6 else [-1.5,0,2.5]))
    y=[p[1] for p in P];k=[j for j,q in enumerate(y) if q is not None];y=np.interp(range(len(y)),k,[y[j] for j in k]);y[1:-1]=(y[:-2]+2*y[1:-1]+y[2:])/4
    return [np.array([p[0],a,p[2]]) for p,a in zip(P,y)]
BASE=[(o[k+'/v'].astype(float),o[k+'/t']) for k in()]
fait={}
def bloc(I):
    for i in I:
        J,C,H,A=prepare(i);TR=trajet(i,J,C);s=np.linalg.norm(C-J,axis=1);g=(s>42);k0=np.where(g)[0]   # partie saine de la côte
        ref=(s>40)&(s<62);a0,b0=np.median(H[ref],0);b0=max(b0,2.4)
        # axe commun côte et cartilage : passe par la partie saine, puis le joint, puis le trajet du cartilage
        P=[C[j] for j in k0[::3]]+[C[np.argmin(abs(s-26))]*.5+.5*(C[k0[-1]]+(J-C[k0[-1]])*.42)]+TR
        X,u=fil(P);iJ=np.linalg.norm(X-J,axis=1).argmin();X=np.stack([gaussian_filter1d(X[:,k],4,mode='nearest') for k in range(3)],1);X[-1]=TR[-1];r=u-u[iJ]           # r<0 côte, r>0 cartilage
        L=u[-1]-u[iJ];a1=min(a0*1.06,8.);b1=np.clip(b0*1.25,3.6,4.6)            # section au joint, un peu élargie
        am={1:6.,2:5.6}.get(i,6.2 if i<8 else 5.8);bm=4.3;fin=1. if i<8 else .45
        a=np.interp(r,[-45,-12,0,min(12,L*.35),L*.75,L],[a0,a0*1.02,a1,(a1+am)/2,am,am*fin]);b=np.interp(r,[-45,-14,0,min(12,L*.35),L*.75,L],[b0,b0*1.05,b1,(b1+bm)/2,bm,bm*max(fin,.6)]);a,b=[gaussian_filter1d(z,3,mode='nearest') for z in(a,b)]
        dA=np.zeros_like(X);W=sg(r,-40,15 if L>25 else L*.6);Ac=np.array([A[np.linalg.norm(C-x,axis=1).argmin()] for x in X]);Ac=np.stack([gaussian_filter1d(Ac[:,k],5,mode='nearest') for k in range(3)],1)
        t=np.gradient(X,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True);F=np.cross(np.array([0,-1.,0]),t);F/=np.linalg.norm(F,axis=1,keepdims=True);F*=np.sign((F*Ac).sum(1).mean())     # hauteur dans le plan de la paroi
        dA=(1-W)[:,None]*Ac+W[:,None]*F
        n=f'costa_{i:02d}_dx';v,tt=o[n+'/v'].astype(float),o[n+'/t'];q0=r<=.01;j=(r>=-.01)
        def cadre(V):lo=V.min(0)-3;return lo,np.stack(np.meshgrid(*[np.arange(x,y,PAS) for x,y in zip(lo,V.max(0)+3)],indexing='ij'),-1)
        # côte
        tv,ttt=tube(X[q0],a[q0],b[q0],dA[q0]);lo,G=cadre(np.r_[v,tv]);Dq=KD(X[q0]);pr=np.full(G.shape[:3],-99.);near=np.linalg.norm(G-J,axis=-1)<62;dd,ii=Dq.query(G[near]);pr[near]=np.where(dd<16,r[q0][ii],-99.)
        do=sd(v,tt,G);w=sg(pr,-42,-24);z=do.copy();m=near&(w>0);dt=sd(tv,ttt,G);z[m]=(1-w[m])*do[m]+w[m]*dt[m]
        far=near&(np.einsum('...j,j->...',G-J,t[iJ])>0);z[far]=np.maximum(z[far],np.einsum('...j,j->...',G[far]-J,t[iJ]))
        z=gaussian_filter(z,.7);v2,t2=mailler(z,lo,len(tt));R[n+'/v'],R[n+'/t']=v2,t2
        # cartilage
        n=f'cartilago_costalis_{i:02d}_dx';cv,ct=tube(X[j],a[j],b[j],dA[j]);lo,G=cadre(cv);z=sd(cv,ct,G);
        if i>7 or i==1:                                        # bout arrondi
            pass
        z=gaussian_filter(z,.6);lim=[(sd(R[f'costa_{i:02d}_dx/v'],R[f'costa_{i:02d}_dx/t'],G),.05)]+[(sd(a_,b_,G),.05) for a_,b_ in ST]+[(sd(*fait[k],G),.1) for k in fait if k>=i-1 and i>5]
        z=np.maximum(z,lim[0][1]-lim[0][0]-.25)                # contre la côte : coupe franche, sans jour
        for d_,g_ in lim[1:]:c_=g_-gaussian_filter(d_,1.6);z=np.maximum(z,c_)+np.maximum(2.4-np.abs(z-c_),0)**2/9.6   # arête du bout arrondie
        z=gaussian_filter(z,.5)
        v2,t2=mailler(z,lo,7000 if i>5 else 4500);R[n+'/v'],R[n+'/t']=v2,t2;fait[i]=(v2,t2)
        print(i,'L cart',round(L),'section côte %.1f x %.1f'%(a0,b0),'joint %.1f x %.1f'%(a1,b1),'fin',X[-1].round(),flush=True)
    return R
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(3) as p:[R.update(x) for x in p.map(bloc,[(1,2,3),(4,5),(6,7,8,9,10)])]
    M=np.array([-1.,1,1])
    for k in[k[:-2] for k in list(R) if k.endswith('_dx/v')]:R[k[:-2]+'sn/v']=R[k+'/v']*M;R[k[:-2]+'sn/t']=R[k+'/t'][:,::-1]
    np.savez(sys.argv[2],**{**{k:o[k] for k in o.files if k not in R},**R})
