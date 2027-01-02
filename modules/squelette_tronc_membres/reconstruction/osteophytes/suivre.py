"""Les pièces molles suivent l'os lissé : chaque sommet reçoit le déplacement moyen de l'os voisin, nul au-delà de 7 mm.
Usage : suivre.py <os avant.npz> <os après.npz> <pièces.npz> <sortie.npz>"""
import sys,numpy as np
from scipy.spatial import cKDTree
A,B=np.load(sys.argv[1]),np.load(sys.argv[2]);P=[];D=[]
for k in A.files:
    if k.endswith('/v') and not k.startswith(('cartilago','dens')):P.append(A[k].astype(float));D.append(B[k].astype(float)-P[-1])
P,D=np.concatenate(P),np.concatenate(D);K=cKDTree(P)
def suivre(x):
    d,i=K.query(x,k=40,distance_upper_bound=9,workers=2);w=np.where(np.isfinite(d),np.exp(-((np.minimum(d,99)-np.minimum(d[:,:1],99))/2.)**2),0);u=(w[...,None]*D[np.minimum(i,len(P)-1)]).sum(1)/w.sum(1)[:,None].clip(1e-9);f=np.clip((7-np.minimum(d[:,0],7))/4,0,1);return x+(f*f*(3-2*f))[:,None]*u
if __name__=='__main__':
    S=dict(np.load(sys.argv[3]));J=[]
    seul=sys.argv[5] if len(sys.argv)>5 else ''
    for k in S:
        if k.endswith('/v') and k.startswith(seul):x=S[k].astype(float);y=suivre(x);S[k]=y.astype('f4');J.append((np.linalg.norm(y-x,axis=1).max().round(1),k[:-2]))
    n='ligamentum_longitudinale_anterius'
    if n+'/v' in S:                                           # le ligament passe en pont d'une vertèbre à l'autre, sans suivre chaque creux
        from scipy.ndimage import gaussian_filter1d as gf
        sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parents[3]/'ligaments/reconstruction'));from det import grille
        v=S[n+'/v'].astype(float);m,k,_=grille(v,S[n+'/t']);c=v[:m*k].reshape(m,k,3);q=k//2+1;F=c[:,:q];Bk=np.concatenate([F[:,:1],c[:,q:][:,::-1],F[:,-1:]],1);M=(F+Bk)/2;pas=np.median(np.linalg.norm(np.diff(M,axis=0),axis=2));N=np.cross(np.gradient(gf(M,6/pas,axis=0),axis=0),np.gradient(M,axis=1));N/=np.linalg.norm(N,axis=2)[...,None].clip(1e-9);N=N*np.sign((N[...,1]<0).mean()-.5);M0=M.copy()
        for _ in range(4):
            L=gf(M,7/pas,axis=0,mode='nearest')-M;h=(L*N).sum(2)[...,None];M=M+(L-h*N)+np.where(h>0,h,.35*h)*N
        D=gf(M-M0,3/pas,axis=0,mode='nearest');w=np.clip(np.minimum(np.arange(m),np.arange(m)[::-1])/8,0,1)[:,None,None];D=D*w;c=c+np.concatenate([D,D[:,-2:0:-1]],1);v[:m*k]=c.reshape(-1,3);S[n+'/v']=v.astype('f4');print('ligament longitudinal antérieur : écart max %.1f mm'%np.linalg.norm(D,axis=2).max())
    np.savez(sys.argv[4],**S);print(len(J),sorted(J,reverse=True)[:8])
