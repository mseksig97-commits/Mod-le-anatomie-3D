"""Coupes du scanner avec contours du modèle : cx.py sortie colonnes demi_largeur plan:x,y,z ..."""
import numpy as np,sys
from PIL import Image,ImageDraw
from scipy.ndimage import map_coordinates as mc
u=np.load('/tmp/sq/volume.npz')['uh'];M=dict(np.load(__import__('os').environ.get('BASE','/tmp/ep/lisse.npz')));import os
if os.environ.get('PLUS'):M.update(np.load(os.environ['PLUS']))
AX={'x':(1,2,0),'y':(0,2,1),'z':(0,1,2)}
def coupe(v,t,a,z):
    T=v[t];w=T[...,a]-z;k=(w.min(1)<0)&(w.max(1)>0);R=[]
    for tri,q in zip(T[k],w[k]):
        L=[tri[e]+q[e]/(q[e]-q[f])*(tri[f]-tri[e]) for e,f in((0,1),(1,2),(2,0)) if q[e]*q[f]<0]
        if len(L)==2:R.append(L)
    return R
o,nc,r=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]);V=sys.argv[4:];K=480;W=Image.new('RGB',(nc*K,-(-len(V)//nc)*K));k=K/(2*r)
for i,s in enumerate(V):
    pl,c=s.split(':');c=np.array([float(q) for q in c.split(',')]);h,w,d=AX[pl];g=np.linspace(-r,r,K);A,B=np.meshgrid(g,g);P=np.zeros((K,K,3));P[...,h]=c[h]+A;P[...,w]=c[w]+(B if w==1 else -B);P[...,d]=c[d]
    a=mc(u,[-138-P[...,2],(P[...,1]+239.53)/.9375,(P[...,0]+239.53)/.9375],order=1);im=Image.fromarray((np.clip((a+150)/750.,0,1)*255).astype('uint8')).convert('RGB');D=ImageDraw.Draw(im)
    for m in M:
        if m.endswith('/v'):
            v=M[m]
            if (v.min(0)<c+r).all() and (v.max(0)>c-r).all() and v[:,d].min()<c[d]<v[:,d].max():
                col=(255,140,0) if ('capsula' in m or 'labrum' in m) else (0,255,0)
                for L in coupe(v,M[m[:-2]+'/t'],d,c[d]):D.line([((p[h]-c[h]+r)*k,((p[w]-c[w]) if w==1 else -(p[w]-c[w]))*k+K/2) for p in L],fill=col)
    D.text((4,4),s,fill='yellow');W.paste(im,(i%nc*K,i//nc*K))
W.save(o)
