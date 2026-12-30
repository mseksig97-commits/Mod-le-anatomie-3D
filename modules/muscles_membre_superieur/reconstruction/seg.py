"""Séparation des muscles sur les cryosections : germes interpolés, puis ligne de partage des eaux 3D."""
import sys,json,numpy as np
from scipy import ndimage as nd
from skimage.segmentation import watershed
from skimage.draw import line as ligne,polygon
sys.path.insert(0,'/tmp/mus')
from ovl import transf,segs
from PIL import Image,ImageDraw
def lire(f):
    zone=None;G={}
    for l in open(f):
        l=l.split('#')[0].strip()
        if not l:continue
        if l.startswith('zone'):zone=list(map(int,l.split()[1:]));continue
        n,r=l.split(':');K={}
        for b in r.split('|'):
            b=b.split();K[int(b[0])]=np.array([list(map(float,q.split(','))) for q in b[1:]])
        G[n.strip()]=K
    return zone,G
def reech(p,n=9):
    if len(p)==1:return np.repeat(p,n,0)
    d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];s=np.linspace(0,d[-1],n);return np.stack([np.interp(s,d,p[:,i]) for i in(0,1)],1)
def nom(n):
    n=n.lstrip('!');return NOMS.get(n,n)
NOMS={'ADPb':'ADP','IOD2b':'IOD2','LU1b':'LU1','ODMb':'ODM','TENb':'TEN','FPLt':'TEN','APLd':'APL','FDSd':'FDS','SUPc':'SUP','FDPc':'FDP','FDPd':'FDP','FCUb':'FCU','SUPb':'SUP','APLb':'APL','APLc':'APL','FDPb':'FDP','FDSb':'FDS','FDSc':'FDS','PQb':'PQ','D2':'D','D3':'D','D4':'D','BRAb':'BRA','LDb':'LD','TRb':'TRA','SA2':'SA','SScb':'SSc','TLob':'TLo','BBd':'BB','BBc':'BB','LDc':'LD'}
def os_masque(noms,x0,x1,y0,y1,z0,z1):
    Z=np.load('/tmp/ep/lisse.npz');O=np.zeros((z1-z0,y1-y0,x1-x0),bool)
    for n in noms:
        v=transf(n,Z[n+'/v'].astype(float));t=Z[n+'/t'];lo,hi=963-v[:,2].max(),963-v[:,2].min()
        for k in range(max(z0,int(lo)+1),min(z1,int(hi)+1)):
            S=segs(v,t,963-k+1e-4)
            if not S:continue
            # remplissage pair-impair par balayage
            P=np.array(S);X=(1024+P[...,0]/.33)/2-.25-x0;Y=(568-P[...,1]/.33)/2-.25-y0
            for j in range(max(0,int(Y.min())),min(y1-y0,int(Y.max())+2)):
                a,b=Y[:,0]-j-1e-5,Y[:,1]-j-1e-5;c=(a>0)!=(b>0)
                if not c.any():continue
                xs=np.sort(X[c,0]+(X[c,1]-X[c,0])*a[c]/(a[c]-b[c]))
                for u,w in zip(xs[::2],xs[1::2]):O[k-z0,j,max(0,int(np.ceil(u))):max(0,int(w)+1)]=1
    return O
def main(f,os,sortie,seuil=72):
    (x0,x1,y0,y1,z0,z1),G=lire(f);I=np.load('/tmp/mus/v.npy',mmap_mode='r')[z0-1200:z1-1200,y0:y1,x0:x1].astype('f4')
    R,Gr,B=I[...,0],I[...,1],I[...,2];g=nd.gaussian_filter(Gr,(.4,.7,.7));r=nd.gaussian_filter(R,(.4,.7,.7));b=nd.gaussian_filter(B,(.4,.7,.7))
    # coupes abîmées : remplacées par interpolation des voisines
    O=os_masque(os,x0,x1,y0,y1,z0,z1)
    M=(g<seuil)&(r>b*1.25)&(r>24)&~O
    M=nd.binary_opening(M,np.ones((1,2,2)));L0=[n for n in dict.fromkeys(nom(k) for k in G)];mk=np.zeros(M.shape,'i4')
    for n,K in G.items():
        ks=sorted(K);i=L0.index(nom(n))+1
        for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
            a=max(q for q in ks if q<=k);c=min(q for q in ks if q>=k);w=0 if a==c else (k-a)/(c-a);p=reech(K[a])*(1-w)+reech(K[c])*w
            q=np.zeros(M.shape[1:],bool)
            for u,v in zip(p[:-1],p[1:]):
                yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));ok=(yy>=0)&(xx>=0)&(yy<q.shape[0])&(xx<q.shape[1]);q[yy[ok],xx[ok]]=1
            q&=~O[k-z0];h=mk[k-z0];h[q&(g[k-z0]<seuil+25)&(h==0)]=i
    cout=nd.gaussian_filter(Gr,(.3,.6,.6))
    # les cloisons fines sont des crêtes claires : chapeau haut-de-forme
    th=cout-nd.grey_opening(cout,(1,7,7));C=th+.15*cout
    M|=mk>0;W=watershed(C,mk,mask=M);np.savez_compressed(sortie,W=W.astype('u1'),noms=L0,zone=[x0,x1,y0,y1,z0,z1],O=O,autres=[nom(n) for n in G if n[0]=='!'],M=M)
    vx=.66*.66*1/1000;print({n:round((W==i+1).sum()*vx,1) for i,n in enumerate(L0)},'cm3 ; non attribué',round((M&(W==0)).sum()*vx,1))
if __name__=='__main__':main(sys.argv[1],sys.argv[2].split(','),sys.argv[3])
