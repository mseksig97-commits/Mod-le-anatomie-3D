"""Coiffe des rotateurs droite reconstruite depuis les os : aucune surface de l'ancien muscle n'est reprise.
Chaque muscle est une nappe de fibres tendue de l'origine à la terminaison, posée sur l'os, épaissie par un profil régulier,
puis soustraite de l'os et du voisin déjà construit. coiffe.py [muscle ...]"""
import sys,numpy as np,open3d as o3d,igl
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter,gaussian_filter1d
from skimage.measure import marching_cubes
O=np.load('/tmp/ep/lisse.npz');T=o3d.core.Tensor
def sc(L):
    s=o3d.t.geometry.RaycastingScene()
    for v,t in L:s.add_triangles(T(np.asarray(v,'f4')),T(np.asarray(t,'u4')))
    return s
B={k:(O[k+'/v'],O[k+'/t']) for k in('scapula_dx','humerus_dx','clavicula_dx')}
P0,P1,PAS=np.array([-200,-40,-440.]),np.array([-40,112,-262.]),1.0
ax=[np.arange(a,b,PAS) for a,b in zip(P0,P1)];G=np.stack(np.meshgrid(*ax,indexing='ij'),-1).astype('f4')
from scipy.ndimage import map_coordinates
def champ(s,q=G):
    q=np.asarray(q,'f4');f=np.minimum.reduce([x.compute_signed_distance(T(q)).numpy() for x in s]);return f
S={k:sc([x]) for k,x in B.items()}
import os
if not os.path.exists('/tmp/ep1/brut.npy'):np.save('/tmp/ep1/brut.npy',champ([S['scapula_dx'],S['humerus_dx']]))
BRUT=np.load('/tmp/ep1/brut.npy');OS=gaussian_filter(BRUT,1.2)      # os adouci : le muscle ne recopie pas le grain de l'os
def lire(F,p):return map_coordinates(F,((p-P0)/PAS).reshape(-1,3).T,order=1,mode='nearest').reshape(p.shape[:-1])
GR=np.stack(np.gradient(OS,PAS),-1)
def grad(p):
    g=np.stack([lire(GR[...,i],p) for i in range(3)],-1);return g/np.maximum(np.linalg.norm(g,axis=-1,keepdims=True),1e-6)
def courbe(P,n,ext=(0,0)):
    P=np.array(P,float);s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];s/=s[-1]
    return CubicSpline(s,P,bc_type='natural')(np.linspace(-ext[0],1+ext[1],n)) if len(P)>2 else P[0]+(P[1]-P[0])*np.linspace(0,1,n)[:,None]
def tete(az,z,d=0.):
    """point de la surface humérale : azimut 0 latéral, 90 postérieur, 270 antérieur"""
    a=np.radians(az);u=np.array([-np.cos(a),np.sin(a),0]);c=np.array([-165,6,z]);t=S['humerus_dx'].cast_rays(T(np.r_[c+u*80,-u][None].astype('f4')))['t_hit'].numpy()[0]
    return c+u*(80-t+d)
def surf(p,d,ou='scapula_dx',l=60):
    """point de l'os le plus proche en venant du côté d"""
    p=np.array(p,float);d=np.array(d,float);d/=np.linalg.norm(d);t=S[ou].cast_rays(T(np.r_[p+d*l,-d][None].astype('f4')))['t_hit'].numpy()[0]
    return p+d*(l-t) if np.isfinite(t) else p
def lisser(X,n,ku=.5,kv=.5,fix=True):
    for _ in range(n):
        Y=X.copy();Y[1:-1]+=ku*.5*(X[2:]+X[:-2]-2*X[1:-1]);Z=Y.copy();Z[:,1:-1]+=kv*.5*(Y[:,2:]+Y[:,:-2]-2*Y[:,1:-1]);X[1:-1]=Z[1:-1]
    return X
def nappe(cs,nu=90,nv=60,garde=.3,it=60,ext=(0,0)):
    """cs : courbes transversales de l'origine à la terminaison ; rend la nappe posée sur l'os"""
    C=[courbe(c,nv,ext) for c in cs];X=np.zeros((nu,nv,3))
    s=np.r_[0,np.cumsum([np.linalg.norm(b-a,axis=1).mean() for a,b in zip(C,C[1:])])];s/=s[-1]
    X=CubicSpline(s,np.array(C),bc_type='natural')(np.linspace(0,1,nu)) if len(C)>2 else None
    for i in range(it):
        X=lisser(X,3);d=lire(OS,X);X[1:]+=(np.maximum(garde-d,0)[...,None]*grad(X))[1:]
    return X
def normales(X,vers):
    a=np.gradient(X,axis=0);b=np.gradient(X,axis=1);n=np.cross(a,b);n/=np.maximum(np.linalg.norm(n,axis=-1,keepdims=True),1e-9)
    if (n@np.array(vers,float)).mean()<0:n=-n
    for _ in range(8):n=lisser(n,1);n/=np.linalg.norm(n,axis=-1,keepdims=True)
    return n
def solide(X,N,H,D):
    """volume entre X-D·N et X+H·N, bords arrondis"""
    a,b=H,X-D[...,None]*N;nu,nv=D.shape;V=np.concatenate([a.reshape(-1,3),b.reshape(-1,3)]);I=np.arange(nu*nv).reshape(nu,nv);F=[]
    q=np.stack([I[:-1,:-1],I[1:,:-1],I[1:,1:],I[:-1,1:]],-1).reshape(-1,4);t=np.r_[q[:,[0,1,2]],q[:,[0,2,3]]];F=[t,t[:,::-1]+nu*nv]
    c=np.r_[I[:-1,0],I[-1,:-1],I[:0:-1,-1],I[0,:0:-1]];e=np.roll(c,-1);F+=[np.c_[c,c+nu*nv,e],np.c_[e,c+nu*nv,e+nu*nv]]
    return V,np.concatenate(F)
def sg(x,a,b):t=np.clip((x-a)/(b-a),0,1);return t*t*(3-2*t)
def dehors(V,F,q):
    """distance signée robuste (nombre d'enroulement)"""
    s=sc([(V,F)]);d=s.compute_distance(T(q.astype('f4'))).numpy().ravel();w=np.zeros(d.size);m=d<60
    w[m]=igl.fast_winding_number(V.astype(float),F.astype(np.int64),q.reshape(-1,3)[m].astype(float));return np.where(np.abs(w)>.5,-d,d).reshape(q.shape[:-1])
def mailler(f,pas,lo):
    from scipy.ndimage import label
    L,n=label(f<0)
    if n>1:f=np.where((L==1+np.argmax(np.bincount(L.ravel())[1:]))|(f>=0),f,1.)
    v,t,_,_=marching_cubes(f,0.);v=v*pas+lo;t=t[:,::-1].astype(int)
    m=o3d.geometry.TriangleMesh(o3d.utility.Vector3dVector(v),o3d.utility.Vector3iVector(t)).filter_smooth_taubin(12)
    m=m.simplify_quadric_decimation(min(36000,len(t)//2));v,t=np.asarray(m.vertices),np.asarray(m.triangles)
    if np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()<0:t=t[:,::-1]
    return v,t
def volume(v,t):return np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()/6000
