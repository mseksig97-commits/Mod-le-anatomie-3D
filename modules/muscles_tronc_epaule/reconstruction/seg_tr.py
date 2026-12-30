"""Muscles du tronc rejoignant l'épaule : mêmes règles que seg.py ; muscles déjà relevés retirés, côtes et poumons servis en repères négatifs."""
import sys,glob,os,numpy as np
from scipy import ndimage as nd
from skimage.segmentation import watershed
from skimage.draw import line as ligne,polygon
sys.path.insert(0,'/tmp/mus')
from seg import lire,reech,NOMS
import seg
nom=lambda n:{'TMa':'TMA','TRAb':'TRA','LDb':'LD','LDc':'LD','PMAb':'PMA','ESb':'ES','EXO':'IN','LEVb':'LEV','LEVc':'LEV','RHb':'RH'}.get(n.lstrip('!'),n.lstrip('!'))
def cage(zone,c,O):
    """bande intercostale et thorax : polygone des milieux de côtes par coupe"""
    from ovl import transf
    x0,x1,y0,y1,z0,z1=zone;Z=np.load('/tmp/ep/lisse.npz');P=[]
    for i in range(1,13):
        v=transf(f'costa_{i:02d}_{c}',Z[f'costa_{i:02d}_{c}/v'].astype(float));P.append(np.stack([(1024+v[:,0]/.33)/2-.25,(568-v[:,1]/.33)/2-.25,963-v[:,2]],1))
    IN=np.zeros(O.shape,bool);BD=np.zeros(O.shape,bool);mx=535
    for k in range(z0,z1):
        q=[p[np.abs(p[:,2]-k)<1.5] for p in P];q=[a[:,:2] for a in q if len(a)>8]
        if len(q)<2:continue
        # section de chaque côte : ses deux extrémités, triées autour du centre du thorax
        C=np.array([mx,230.]);S=[]
        for a in q:
            t=np.arctan2(a[:,1]-C[1],np.abs(a[:,0]-C[0]));S.append((t.mean(),a[t<np.quantile(t,.12)].mean(0),a.mean(0),a[t>np.quantile(t,.88)].mean(0)))
        S.sort(key=lambda s:s[0]);L=np.array([p for s in S for p in s[1:]]);h=np.zeros(O.shape[1:],bool)
        for u,v in zip(L[:-1],L[1:]):
            yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));ok=(yy>=0)&(xx>=0)&(yy<h.shape[0])&(xx<h.shape[1]);h[yy[ok],xx[ok]]=1
        BD[k-z0]=h;pol=np.r_[L,[[mx,L[-1][1]],[mx,L[0][1]]]];yy,xx=polygon(pol[:,1]-y0,pol[:,0]-x0,h.shape);IN[k-z0][yy,xx]=1
    return IN|BD
def lignes(G,L0,shape,x0,y0,z0,z1):
    q=np.zeros(shape,'i1')
    for n,K in G.items():
        ks=sorted(K);i=L0.index(nom(n))+1
        for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
            p0=max(r for r in ks if r<=k);p1=min(r for r in ks if r>=k);w=0 if p0==p1 else (k-p0)/(p1-p0);p=reech(K[p0],13)*(1-w)+reech(K[p1],13)*w
            for u,v in zip(p[:-1],p[1:]):
                yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));q[k-z0,yy,xx]=i
    return q
def main(f,c,labs,sortie,seuil=80):
    zone,G=lire(f);x0,x1,y0,y1,z0,z1=zone;I=np.load('/tmp/mus/vt.npy',mmap_mode='r')[z0-1001:z1-1001,y0-30:y1-30,x0-130:x1-130].astype('f4')
    R,Gr,B=(nd.gaussian_filter(I[...,k],(.5,.7,.7)) for k in range(3))
    osn=[n[4:-5] for n in (os.path.basename(p) for p in glob.glob('/tmp/mus/rec_*.json')) if n.startswith(('rec_costa','rec_vert','rec_clav','rec_scap','rec_hum','rec_manu','rec_corp')) and not n.endswith(('_sn.json' if c=='dx' else '_dx.json'))]
    fo=f'/tmp/mus/o_tr{c}.npy';O=seg.os_masque(osn,x0,x1,y0,y1,z0,z1)
    A=np.load(labs);W0=A['W'];N=list(A['noms']);a=A['zone'];F=np.zeros(O.shape,bool);gard=[N.index(n)+1 for n in('SS','IS','TMi','SSc','D','CB','BB','TLo','TLa','TMe','BRA') if n in N]
    s=[slice(max(p,q),min(r,t)) for p,r,q,t in((z0,z1,a[4],a[5]),(y0,y1,a[2],a[3]),(x0,x1,a[0],a[1]))];F[tuple(slice(u.start-o,u.stop-o) for u,o in zip(s,(z0,y0,x0)))]=np.isin(W0[tuple(slice(u.start-o,u.stop-o) for u,o in zip(s,(a[4],a[2],a[0])))],gard)
    IN=cage(zone,c,O);M=(Gr<seuil)&(R>B*1.2)&(R>24)&~O&~F;M=nd.binary_opening(M,np.ones((1,2,2)))
    L0=list(dict.fromkeys(nom(k) for k in G));L0=[n for n in L0 if n!='IN']+['IN'];mk=np.zeros(M.shape,'i4');mk[IN&M]=len(L0)
    for n,K in G.items():
        ks=sorted(K);i=L0.index(nom(n))+1
        for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
            p0=max(q for q in ks if q<=k);p1=min(q for q in ks if q>=k);w=0 if p0==p1 else (k-p0)/(p1-p0);p=reech(K[p0],13)*(1-w)+reech(K[p1],13)*w;q=np.zeros(M.shape[1:],bool)
            for u,v in zip(p[:-1],p[1:]):
                yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));ok=(yy>=0)&(xx>=0)&(yy<q.shape[0])&(xx<q.shape[1]);q[yy[ok],xx[ok]]=1
            h=mk[k-z0];h[q&M[k-z0]&((h==0)|(h==len(L0)))]=i
    co=nd.gaussian_filter(I[...,1],(.3,.6,.6));C=co-nd.grey_opening(co,(1,7,7))+.15*co;W=watershed(C,mk,mask=M|(mk>0))
    np.savez_compressed(sortie,W=W.astype('u1'),noms=L0,zone=zone,O=O,autres=[nom(n) for n in G if n[0]=='!']+['IN']);v=.66*.66/1000;print({n:round((W==i+1).sum()*v,1) for i,n in enumerate(L0)})
if __name__=='__main__':main(*sys.argv[1:5])
