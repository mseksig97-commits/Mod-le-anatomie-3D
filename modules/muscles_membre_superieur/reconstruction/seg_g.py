"""seg_g.py marqueurs.npz os sortie [germes manuels] : partage des eaux à gauche"""
import sys,numpy as np
sys.path.insert(0,'/tmp/mus')
from seg import *
def main(f,os,sortie,man=None,seuil=72):
    A=np.load(f);x0,x1,y0,y1,z0,z1=A['zone'];mk=A['E'].astype('i4');L0=list(A['noms'])
    I=np.load('/tmp/mus/v.npy',mmap_mode='r')[z0-1200:z1-1200,y0:y1,x0:x1].astype('f4');R,Gr,B=[nd.gaussian_filter(I[...,i],(.4,.7,.7)) for i in range(3)]
    O=os_masque(os,x0,x1,y0,y1,z0,z1);M=(Gr<seuil)&(R>B*1.25)&(R>24)&~O;M=nd.binary_opening(M,np.ones((1,2,2)));mk[~M]=0
    if man:
        _,G=lire(man)
        for n,K in G.items():
            ks=sorted(K);i=L0.index(nom(n))+1
            for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
                a=max(q for q in ks if q<=k);c=min(q for q in ks if q>=k);w=0 if a==c else (k-a)/(c-a);p=reech(K[a])*(1-w)+reech(K[c])*w
                for u,v in zip(p[:-1],p[1:]):
                    yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0))
                    for d in(-1,0,1):mk[k-z0,yy+d,xx]=np.where(O[k-z0,yy+d,xx],0,i)
    cout=nd.gaussian_filter(I[...,1],(.3,.6,.6));th=cout-nd.grey_opening(cout,(1,7,7));M|=mk>0
    W=watershed(th+.15*cout,mk,mask=M);np.savez_compressed(sortie,W=W.astype('u1'),noms=L0,zone=A['zone'],O=O)
    print({n:round(float((W==i+1).sum()*.4356/1000),1) for i,n in enumerate(L0)})
if __name__=='__main__':main(*sys.argv[1:2],sys.argv[2].split(','),*sys.argv[3:])
