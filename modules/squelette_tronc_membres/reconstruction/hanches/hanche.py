"""Sépare à nouveau fémur et os coxal dans l'interligne de la hanche, sur le scanner.
Le long de chaque rayon partant du centre de la tête, la limite est le creux de densité entre les deux plaques osseuses."""
import sys,os,numpy as np;sys.path[:0]=['/home/user/Mod-le-anatomie-3D/modules/ligaments/reconstruction'];os.environ.setdefault('MAILLAGES','/tmp/ep/lisse.npz')
from scipy import ndimage as nd
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
from lig import voxel,os_,surf
u=np.load('/tmp/sq/volume.npz')['uh'];H=.5
def hu(P):return nd.map_coordinates(u,[-138-P[...,2],(P[...,1]+239.53)/.9375,(P[...,0]+239.53)/.9375],order=1,output='f4')
def centre(c):
    v=os_('femur_'+c)[0];q=v[v[:,2]>v[:,2].max()-45];s=1 if c=='dx' else -1;q=q[(q[:,0]*s)>(q[:,0]*s).max()-42];x0=np.r_[(q.max(0)+q.min(0))/2,23]
    r=least_squares(lambda p:np.linalg.norm(q-p[:3],axis=1)-p[3],x0,loss='soft_l1',f_scale=.4);C=r.x[:3]
    # affine le centre sur la plaque sous-chondrale du scanner
    n=4000;i=np.arange(n)+.5;ph=np.arccos(1-2*i/n);th=np.pi*(1+5**.5)*i;D=np.stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)],1)
    R=r.x[3]
    for _ in range(4):
        rr=np.arange(R-6,R+3.,.25);A=hu(C+D[:,None]*rr[:,None]);g=-np.gradient(nd.gaussian_filter1d(A,1.5,axis=1),axis=1);k=g.argmax(1);e=rr[k];ok=(D[:,0]*s>-.3)&(g.max(1)>15)&(k>1)&(k<len(rr)-2)
        S=C+D[ok]*e[ok,None];f=least_squares(lambda p:np.linalg.norm(S-p[:3],axis=1)-p[3],np.r_[C,R],loss='soft_l1',f_scale=.3);C,R=f.x[:3],f.x[3]
    return C,R,np.median(abs(f.fun)),D
if __name__=='__main__':
    for c in('dx','sn'):
        C,R,e,D=centre(c);print(c,C.round(1),'R',round(R,2),'residu',round(float(e),2))
        nt,np_=180,360;T=(np.arange(nt)+.5)*np.pi/nt;F=np.arange(np_)*2*np.pi/np_;s=1 if c=='dx' else -1
        # sphère : axe polaire latéral-médial, pôle 0 médial
        d=np.stack([s*np.cos(T)[:,None]*np.ones(np_),np.sin(T)[:,None]*np.cos(F),np.sin(T)[:,None]*np.sin(F)],-1);rr=np.arange(R-4,R+12,.2);A=hu(C+d[...,None,:]*rr[:,None]);np.savez(f'/tmp/cp/ray_{c}.npz',A=A,rr=rr,C=C,R=R,d=d)
        from PIL import Image
        im=[np.clip((A[:,p]+100)/900,0,1) for p in(0,45,90,135,180,225,270,315)];Image.fromarray((np.concatenate(im,1)*255).astype('uint8')).resize((8*160,360)).save(f'/tmp/cp/ray_{c}.png')
