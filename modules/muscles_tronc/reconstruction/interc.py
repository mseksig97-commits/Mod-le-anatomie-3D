"""Muscles intercostaux externes et internes : nappes tendues entre deux côtes voisines (cartilages compris), par demi-plans autour de l'axe du thorax. Épaisseur choisie."""
import sys;sys.path[:0]=['/tmp/mus']
import json,numpy as np
from scipy import ndimage as nd
import tendons as TT
TT.R=json.load(open('/home/user/Mod-le-anatomie-3D/visionneuse/reliefs/reliefs.json'))
L=np.load('/tmp/ep/lisse.npz');H=2.2;PAS=.6;SK=set(L.files)
def ang(v):return np.degrees(np.arctan2(np.abs(v[:,0]),v[:,1]-5))
def rayon(v):return np.hypot(v[:,0],v[:,1]-5)
def pieces(i,c,cart):
    P=[]
    for n in [f'costa_{i:02d}_{c}']+([f'cartilago_costalis_{i:02d}_{c}'] if cart else []):
        if n+'/v' in SK:P.append(L[n+'/v'].astype(float))
    v=np.concatenate(P);sg=-1 if c=='dx' else 1;return v[sg*v[:,0]>-3]
def bord(v,A,bas):
    a=ang(v);Q=np.full((len(A),2),np.nan)
    for j,t in enumerate(A):
        q=v[np.abs(a-t)<.7]
        if len(q)<4:continue
        z=q[:,2];k=z<z.min()+1.5 if bas else z>z.max()-1.5;Q[j]=rayon(q[k]).mean(),(z.min()+.5 if bas else z.max()-.5)
    return Q
def lisse(x,s):
    w=np.isfinite(x).astype(float);return nd.gaussian_filter1d(np.nan_to_num(x),s,axis=0,mode='nearest')/np.maximum(nd.gaussian_filter1d(w,s,axis=0,mode='nearest'),1e-6)
def nappe(i,c,quel):
    A=np.arange(14,180,PAS);ext=quel=='ext';u=bord(pieces(i,c,not ext),A,True);d=bord(pieces(i+1,c,not ext),A,False)
    ok=np.isfinite(u).all(1)&np.isfinite(d).all(1);g=u[:,1]-d[:,1];ok&=(g>1.0)&(g<48)
    try:t0=ang(TT.zone(f'costa_{i:02d}_{c}','Angulus costae').mean(0)[None])[0]
    except Exception:t0=np.nan
    tu=ang(TT.zone(f'costa_{i:02d}_{c}','Tuberculum costae').mean(0)[None])[0] if i<11 else 34.
    if not np.isfinite(t0):t0=tu+16
    ok&=A>(tu+3 if ext else t0)
    l,n=nd.label(nd.binary_closing(np.pad(ok,9),iterations=5)[9:-9])
    if n==0:return None
    k=np.where(l==np.argmax(np.bincount(l.ravel())[1:])+1)[0];u,d=lisse(u[k],2.),lisse(d[k],2.);A=A[k];m=max(4,int(np.nanmax(u[:,1]-d[:,1])/1.3));s=np.linspace(0,1,m)[None,:]
    r=u[:,:1]*(1-s)+d[:,:1]*s;z=u[:,1:]*(1-s)+d[:,1:]*s;sg=-1 if c=='dx' else 1;t=np.radians(A)[:,None]
    f=lambda rr:np.stack([sg*rr*np.sin(t),5+rr*np.cos(t),z],-1)
    return f,r,s,A
def solide(f,r,a,b):
    # amincit les bords latéraux et ferme le volume
    n,m=r.shape;e=np.minimum(1,np.minimum(np.arange(n),np.arange(n)[::-1])/3.)[:,None]*.8+.2;c=(a+b)/2;P=np.concatenate([f(r+c+(b-c)*e).reshape(-1,3),f(r+c+(a-c)*e).reshape(-1,3)]);I=np.arange(n*m).reshape(n,m);N=n*m
    q=np.stack([I[:-1,:-1],I[:-1,1:],I[1:,1:],I[1:,:-1]],-1).reshape(-1,4);F=[q,q[:,::-1]+N]
    for w in(I[0],I[-1][::-1],I[:,0][::-1],I[:,-1]):F.append(np.stack([w[1:],w[:-1],w[:-1]+N,w[1:]+N],-1))
    q=np.concatenate(F);t=np.concatenate([q[:,[0,1,2]],q[:,[0,2,3]]]);x=P[t];V=np.einsum('ij,ij->',x[:,0],np.cross(x[:,1],x[:,2]))/6
    return P,(t[:,::-1] if V<0 else t),abs(V)/1000
if __name__=='__main__':
    O={};G={};R={}
    for q,nom,a,b in(('ext','musculus_intercostalis_externus',.1,H+.1),('int','musculus_intercostalis_internus',-H-.1,-.1)):
        for i in range(1,12):
            for c in('dx','sn'):
                x=nappe(i,c,q)
                if x is None:print('rien',q,i,c);continue
                f,r,s,A=x;P,t,V=solide(f,r,a,b);n=f'{nom}_{i:02d}_{c}';O[n+'/v'],O[n+'/t']=P.astype('f4'),t.astype('i4');G[n]=f(r+(a+b)/2),s;e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);k=np.unique(e,axis=0,return_counts=True)[1];print(n,'%.1f cm3 angles %d-%d'%(V,A[0],A[-1]),'ouvert' if (k!=2).any() else '')
    np.savez('/tmp/mus/interc.npz',**O)
    np.savez('/tmp/mus/interc_g.npz',**{n+s:x for n,(g,ss) in G.items() for s,x in(('/g',g),('/s',ss))})
