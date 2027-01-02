"""Muscles du membre inférieur, côté droit : seg_j.py repères côté sortie ; mêmes règles que seg_tr.py, sans la cage thoracique."""
import sys,os,glob,numpy as np
sys.path[:0]=['/tmp/mus']
from scipy import ndimage as nd
from skimage.segmentation import watershed
from skimage.draw import line as ligne
from seg import lire,reech,os_masque
B0=1480
OSN=lambda c:[n for n in (os.path.basename(p)[4:-5] for p in glob.glob('/tmp/mus/rec_*.json')) if n.startswith(('os_sac','vertebra_l','vertebra_thoracica_1')) or (n.endswith(c) and n.startswith(('femur','tibia','fibula','patella','os_coxae','talus','calc','os_nav','os_cun','os_cub','os_metat','phalanx','os_sesamoideum_hal')) and 'manus' not in n)]
def nom(n):n=n.lstrip('!');return n[:-1] if n[-1] in 'bcdef' else n
def trace(G,L0,sh,x0,y0,z0,z1,lab=None):
    q=np.zeros(sh,'i1')
    for n,K in G.items():
        ks=sorted(K);i=L0.index(nom(n))+1
        for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
            p0=max(r for r in ks if r<=k);p1=min(r for r in ks if r>=k);w=0 if p0==p1 else (k-p0)/(p1-p0);p=reech(K[p0],15)*(1-w)+reech(K[p1],15)*w
            for u,v in zip(p[:-1],p[1:]):
                yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));ok=(yy>=0)&(xx>=0)&(yy<sh[1])&(xx<sh[2]);q[k-z0,yy[ok],xx[ok]]=i
    return q
def champs(zone,seuil=84):
    x0,x1,y0,y1,z0,z1=zone;I=np.load('/tmp/mus/vj.npy',mmap_mode='r')[z0-B0:z1-B0,y0-30:y1-30,x0-200:x1-200].astype('f4')
    R,G,B=(nd.gaussian_filter(I[...,k],(.5,.7,.7)) for k in range(3));M=(G<seuil)&(R>B*1.18)&(R>24);co=nd.gaussian_filter(I[...,1],(.3,.6,.6));return M,co-nd.grey_opening(co,(1,7,7))+.15*co
def main(f,c,sortie):
    zone,G=lire(f);x0,x1,y0,y1,z0,z1=zone;M,C=champs(zone);O=os_masque(OSN(c),x0,x1,y0,y1,z0,z1);M&=~O;M=nd.binary_opening(M,np.ones((1,2,2)))
    L0=list(dict.fromkeys(nom(k) for k in G));Q=trace(G,L0,M.shape,x0,y0,z0,z1);mk=np.where(M,Q,0).astype('i4');W=watershed(C,mk,mask=M)
    np.savez_compressed(sortie,W=W.astype('u1'),Q=Q,noms=L0,zone=zone,O=O,autres=[nom(n) for n in G if n[0]=='!']);print({n:round(float((W==i+1).sum()*.4356/1000),1) for i,n in enumerate(L0)})
if __name__=='__main__':main(*sys.argv[1:4])
