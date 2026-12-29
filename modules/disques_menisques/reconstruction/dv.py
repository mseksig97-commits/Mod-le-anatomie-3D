import sys;sys.path[:0]=['/tmp/lg','/tmp/men']
import numpy as np,pickle
from scipy.ndimage import map_coordinates as mc
from PIL import Image,ImageDraw
u=np.load('/tmp/sq/volume.npz')['uh'];D=np.load('/tmp/men/disques.npz');I=pickle.load(open('/tmp/men/disques.pkl','rb'));M=np.load('/tmp/ep/lisse.npz')
B=[(M[k],M[k[:-2]+'/t']) for k in M.files if k.endswith('/v') and k.startswith(('vertebra','os_sacrum'))]
def ligne(v,t,o,n):
    T=v[t];w=(T-o)@n;k=(w.min(1)<0)&(w.max(1)>0);r=[]
    for tri,q in zip(T[k],w[k]):
        L=[tri[e]+q[e]/(q[e]-q[f])*(tri[f]-tri[e]) for e,f in((0,1),(1,2),(2,0)) if q[e]*q[f]<0]
        if len(L)==2:r.append(L)
    return r
S=230;W=Image.new('RGB',(8*S,6*S))
for j,(nom,i) in enumerate(I.items()):
    o,E=i['o'],i['E'];R=34 if j>5 else 22;g=np.linspace(-R,R,S)
    for row,(a,b,n) in enumerate(((0,1,2),(1,2,0))):
        X,Y=np.meshgrid(g,g if row==0 else -g);p=o+X[...,None]*E[a]+Y[...,None]*E[b]
        im=mc(u,[-138-p[...,2],(p[...,1]+239.53)/.9375,(p[...,0]+239.53)/.9375],order=1);im=Image.fromarray((np.clip((im+150)/600,0,1)*255).astype('uint8')).convert('RGB');d=ImageDraw.Draw(im);d.text((3,3),nom[25:],fill='yellow')
        for (v,t),c in [((D[nom+'/v'],D[nom+'/t']),(0,255,0))]+([(x,(255,120,0)) for x in B if abs(x[0].mean(0)-o)[2]<45] if row else []):
            for L in ligne(v,t,o,E[n]):d.line([(((q-o)@E[a]+R)*S/2/R,(((q-o)@E[b]*(1 if row==0 else -1))+R)*S/2/R) for q in L],fill=c)
        W.paste(im,(j%8*S,(j//8*2+row)*S))
W.save('/tmp/men/dv.png')
