"""vm.py a.npz,b.npz sortie vues pas x0,x1,y0,y1,z0,z1 [inclure] [exclure] [os,...] : rendu avec teinte tendineuse et fibres"""
import sys,numpy as np,zlib
from PIL import Image,ImageDraw
from concurrent.futures import ThreadPoolExecutor
B=np.load('/tmp/ep/lisse.npz')
VU={'A':(0,1,1,-1),'P':(0,-1,1,1),'R':(1,-1,0,-1),'L':(1,1,0,1)}
def bruit(p,f):
    s=np.sin(p@np.array([[1.7,2.3,1.1],[-2.9,1.3,2.1],[1.9,-1.1,2.7],[4.1,3.3,-3.7],[-5.3,4.7,3.1]]).T*f);return s.mean(1)
def pts(v,t,A,pas):
    a,b,c=v[t[:,0]],v[t[:,1]],v[t[:,2]];n=np.cross(b-a,c-a);S=np.linalg.norm(n,axis=1);n/=S[:,None].clip(1e-12);k=np.maximum(1,np.ceil(S/2/pas**2*4)).astype(int);i=np.repeat(np.arange(len(t)),k);r=np.random.default_rng(0).random((len(i),2));m=r.sum(1)>1;r[m]=1-r[m]
    w=np.c_[1-r.sum(1),r];g=lambda X:(X[t[i]]*w[...,None]).sum(1);return g(v),g(norm(v,t)),[g(x) for x in A]
def norm(v,t):
    n=np.zeros_like(v);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    for i in range(3):np.add.at(n,t[:,i],f)
    return n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-9)
def rendre(P,vue,box,pas):
    h,sh,d,sd=VU[vue];lo=np.array(box[::2],float);hi=np.array(box[1::2],float);W=int((hi[h]-lo[h])/pas)+1;Hh=int((hi[2]-lo[2])/pas)+1;zb=np.full(W*Hh,-1e9);C=np.full((W*Hh,3),.16)
    for v,t,T,p,base in P:
        k=((v>lo)&(v<hi)).all(1)[t].any(1)
        if not k.any():continue
        q,n,at=pts(v,t[k],[T[:,None],p] if p is not None else [],pas);m=((q>lo)&(q<hi)).all(1);q,n=q[m],n[m]
        n=n*np.sign(n[:,d]*sd)[:,None];e=np.zeros(3);e[d]=sd;e[h]=-.4*sh;e[2]=.5;e/=np.linalg.norm(e);li=.18+.62*np.clip(n@e,0,1)+.25*np.abs(n[:,d]);he=e.copy();he[2]*=.6;he/=np.linalg.norm(he);sp=np.clip(n@he,0,1)**40
        if p is not None:
            T_,p_=at[0][m][:,0],at[1][m];b=bruit(p_,1.1);b2=bruit(p_,.35);x=np.clip((T_+.35*b-.3)/.4,0,1)[:,None];c=np.array(base)*(1+.28*b+.12*b2)[:,None]*(1-x)+np.array([.90,.87,.80])*(1+.09*b)[:,None]*x;c=c*li[:,None]+(.10+.12*x)*sp[:,None]
        else:c=np.array(base)*li[:,None]
        X=((q[:,h]-lo[h]) if sh>0 else (hi[h]-q[:,h]))/pas;Y=(hi[2]-q[:,2])/pas;j=Y.astype(int)*W+X.astype(int);z=q[:,d]*sd;o=np.argsort(z);j,z,c=j[o],z[o],c[o];g=z>zb[j];j,z,c=j[g],z[g],c[g];zb[j]=z;C[j]=c
    return Image.fromarray((np.clip(C,0,1).reshape(Hh,W,3)*255).astype('uint8'))
if __name__=='__main__':
    a=sys.argv;M={}
    import glob
    for f in a[1].split(','):
        for g in sorted(glob.glob(f)):
            z=np.load(g);d=g.split('/')[-1][:-4]+'/' if 'v' in z.files else '';M.update({d+k:z[k] for k in z.files if k not in('f','lo')})
    pas=float(a[4]);box=[float(x) for x in a[5].split(',')];inc=a[6].split(',') if len(a)>6 and a[6] else [''];exc=a[7].split(',') if len(a)>7 and a[7] else [];oss=a[8].split(',') if len(a)>8 and a[8] else ['']
    P=[]
    for k in M:
        if k[-2:]!='/v' or not any(i in k for i in inc) or any(i in k for i in exc):continue
        n=k[:-2];h=zlib.crc32(n[:-3].encode());base=(.50+.12*(h%97)/97,.10+.08*(h%31)/31,.09+.07*(h%53)/53);T=M.get(n+'/T');p=M.get(n+'/p');w=n.startswith(('tendo','apon','fasc','ret','lam'));P.append((M[k].astype(float),M[n+'/t'],T,None if p is None else p.astype(float),(.9,.87,.8) if w else base))
    for k in B.files:
        if k.endswith('/v') and any(i in k for i in oss):
            v=B[k].astype(float)
            if (v.max(0)<box[::2]).any() or (v.min(0)>box[1::2]).any():continue
            P.append((v,B[k[:-2]+'/t'],None,None,(.88,.82,.68)))
    with ThreadPoolExecutor(4) as X:I=list(X.map(lambda v:rendre(P,v,box,pas),a[3]))
    O=Image.new('RGB',(sum(i.width+4 for i in I),I[0].height));x=0
    for i in I:O.paste(i,(x,0));x+=i.width+4
    O.save(a[2]);print(O.size)
