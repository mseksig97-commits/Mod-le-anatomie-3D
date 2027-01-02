"""Fléchisseur radial du carpe refait en fuseau continu : axe et aires lissés de la pièce, sections elliptiques perpendiculaires à l'axe, volume d'origine rendu."""
import sys,numpy as np
from scipy.ndimage import gaussian_filter1d as gf
from scipy.interpolate import interp1d
from scipy.spatial import cKDTree as K
n='musculus_flexor_carpi_radialis_dx';R=np.load('fcr.npz');F0=np.load('fcr0.npz');v,t=R[n+'/v'].astype(float),R[n+'/t'];O=np.load('/tmp/ep/lisse.npz')
vol=lambda v,t:abs(float(np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]]))))/6000
V0=24.2
z=np.arange(v[:,2].max()-1,v[:,2].min()+1,-2.);C=[];A=[]
for a in z:
    q=v[abs(v[:,2]-a)<1.6];C.append(np.r_[q.mean(0)[:2],a]);e=np.sqrt(np.maximum(np.linalg.eigvalsh(np.cov(q[:,:2].T))*2,.01));A.append(np.pi*e[0]*e[1])
C=np.array(C);A=np.array(A);c0,c1=C[0].copy(),C[-1].copy()
D=C-np.linspace(C[0],C[-1],len(C));D=gf(D,6,axis=0,mode='constant')*np.clip(np.minimum(np.arange(len(C)),np.arange(len(C))[::-1])/8,0,1)[:,None];C=np.linspace(c0,c1,len(C))+D
A=np.exp(gf(np.log(A),7,mode='nearest'));s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))]
# extrémités posées sur l'os
for i,b in((0,'humerus_dx'),(-1,'os_metacarpi_2_dx')):
    B=O[b+'/v'].astype(float);d,j=K(B).query(C[i]);print(b,'écart',round(float(d),1));w=np.exp(-((s-s[i])/8)**2)[:,None];C+=w*(B[j]-C[i])
s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))];g=np.arange(0,s[-1],1.);C=interp1d(s,C,axis=0)(g);A=interp1d(s,A)(g);A=np.maximum(A,7.)
T=np.gradient(C,axis=0);T/=np.linalg.norm(T,axis=1,keepdims=True);r=v[(v[:,2]<-640)&(v[:,2]>-690)];ax=np.linalg.eigh(np.cov((r-r.mean(0))[:,:2].T))[1][:,1];ax=np.r_[ax,0]
m=36;an=np.linspace(0,2*np.pi,m,endpoint=False);el=1+.45*np.clip((A-20)/150,0,1)
def tube(k):
    P=[]
    for c,tt,a,e in zip(C,T,A*k,el):
        u=ax-tt*(ax@tt);u/=np.linalg.norm(u);w=np.cross(tt,u);b=np.sqrt(a/np.pi/e);P.append(c+np.cos(an)[:,None]*u*b*e+np.sin(an)[:,None]*w*b)
    return np.concatenate([[C[0]],*P,[C[-1]]])
k=1.;N=len(C);i=(np.arange(N-1)[:,None]*m+np.arange(m)[None]).ravel()+1;j=(np.arange(N-1)[:,None]*m+(np.arange(m)+1)[None]%m).ravel()+1
f=np.concatenate([np.c_[i,j,j+m],np.c_[i,j+m,i+m],np.c_[np.zeros(m,int),(np.arange(m)+1)%m+1,np.arange(m)+1],np.c_[np.full(m,N*m+1),(N-1)*m+1+np.arange(m),(N-1)*m+1+(np.arange(m)+1)%m]])
for _ in range(12):
    w_=1/(1+np.exp(-(A-30)/8));A*=1+(V0/vol(tube(1),f)-1)*w_
P=tube(1);print('volume',vol(P,f),'longueur',s[-1].round(),'aire max',A.max().round())
if np.einsum('ij,ij->',P[f[:,0]],np.cross(P[f[:,1]],P[f[:,2]]))<0:f=f[:,::-1]
x=np.r_[0,np.repeat(g,m),g[-1]];Q=np.r_[A[0],np.repeat(A,m),A[-1]];te=np.clip((60-Q)/40,0,1);p=np.r_[[T[0]],np.repeat(T,m,0),[T[-1]]]
sg=np.sign((p*F0[n+'/p'][K(F0[n+'/v']).query(P)[1]]).sum(1).mean()) or 1
np.savez('fcr.npz',**{n+'/v':P.astype('f4'),n+'/t':f.astype('i4'),n+'/T':te.astype('f4'),n+'/p':(p*sg).astype('f4')})
