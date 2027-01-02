import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np,open3d as o3d
from PIL import Image,ImageDraw
from champ import scene
o=np.load(sys.argv[1]);out=sys.argv[2];noms=sys.argv[3].split(',');n=330
def im(v,t,ax):
    s=scene([(v,t)]);ax=np.array(ax,float);ax/=np.linalg.norm(ax);up=np.array([0,0,1.]);u=np.cross(ax,up);u/=np.linalg.norm(u);w=np.cross(u,ax)
    # grand axe à la verticale
    P=np.c_[v@u,v@w];c=P.mean(0);U,S,W=np.linalg.svd(P[::7]-c,full_matrices=False);a=W[0]*(1 if W[0][1]>=0 else -1);b=np.array([a[1],-a[0]]);Q=np.c_[(P-c)@b,(P-c)@a];lo,hi=Q.min(0),Q.max(0);m=(lo+hi)/2;h=(hi-lo).max()/2*1.04
    X,Y=np.meshgrid(np.linspace(-h,h,n)+m[0],np.linspace(h,-h,n)+m[1]);q=c+X[...,None]*b+Y[...,None]*a;O=q[...,:1]*u+q[...,1:]*w+ax*((v@ax).min()-20)
    r=s.cast_rays(o3d.core.Tensor(np.concatenate([O,np.broadcast_to(ax,O.shape)],-1).astype('f4')));N=r['primitive_normals'].numpy();hit=np.isfinite(r['t_hit'].numpy());N=N*-np.sign(N@ax)[...,None];L=u*-.55+w*.6-ax*.6;L/=np.linalg.norm(L);sh=np.clip(N@L,0,1)*.85+.15
    return np.where(hit[...,None],(sh[...,None]*np.array([235,222,195])),18).astype('u1')
R=[]
for k in noms:
    v,t=o[k+'/v'].astype(float),o[k+'/t'];I=Image.fromarray(np.hstack([im(v,t,a) for a in((0,1,0),(0,-1,0),(1,.05,0),(-1,.05,0))]));ImageDraw.Draw(I).text((4,4),k,fill=(255,220,120));R.append(I)
c=int(sys.argv[4]) if len(sys.argv)>4 else 2;l=-(-len(R)//c);W=Image.new('RGB',(4*n*c,n*l))
for i,x in enumerate(R):W.paste(x,(i%c*4*n,i//c*n))
W.save(out)
