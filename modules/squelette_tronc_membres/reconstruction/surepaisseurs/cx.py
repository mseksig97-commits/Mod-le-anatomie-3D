import numpy as np
from PIL import Image,ImageDraw
u=np.load('/tmp/sq/volume.npz')['uh'];M=np.load('/tmp/ep/lisse.npz');N={k[:-2]:v for k,v in np.load('/tmp/men/corr.npz').items() if k.endswith('/v')};O=dict(np.load('/tmp/men/os.npz'))
def coupe(v,t,z):
    T=v[t];w=T[...,2]-z;k=(w.min(1)<0)&(w.max(1)>0);R=[]
    for tri,q in zip(T[k],w[k]):
        L=[tri[e]+q[e]/(q[e]-q[f])*(tri[f]-tri[e]) for e,f in((0,1),(1,2),(2,0)) if q[e]*q[f]<0]
        if len(L)==2:R.append(L)
    return R
V=[('tibia_sn',66,12,-1481),('tibia_dx',-81,30,-1495),('femur_sn',82,-20,-893),('os_coxae_dx',-85,-10,-873),('talus_dx',-51,33,-1648),('calcaneus_sn',34,18,-1641),('talus_dx',-51,33,-1642),('talus_sn',41,34,-1609)]
W=Image.new('RGB',(4*480,2*480));r=30
for i,(n,x,y,z) in enumerate(V):
    k=480/(2*r);X,Y=np.meshgrid(np.linspace(x-r,x+r,480),np.linspace(y-r,y+r,480));from scipy.ndimage import map_coordinates as mc
    a=mc(u[-138-z],[(Y+239.53)/.9375,(X+239.53)/.9375],order=1);im=Image.fromarray((np.clip((a+100)/700.,0,1)*255).astype('uint8')).convert('RGB');D=ImageDraw.Draw(im);D.text((4,4),f'{n} {z}',fill='yellow')
    b=n
    for m in M.files:
        if m.endswith('/v'):
            v=M[m]
            if v[:,2].min()<z<v[:,2].max() and abs(v[:,0]-x).min()<r and abs(v[:,1]-y).min()<r:
                t=M[m[:-2]+'/t']
                for vv,c in((v,(0,255,0)),(N.get(m[:-2]),(255,80,0))):
                    if vv is None:continue
                    for L in coupe(vv,t,z):D.line([((p[0]-x+r)*k,(p[1]-y+r)*k) for p in L],fill=c)
    W.paste(im,(i%4*480,i//4*480))
W.save('/tmp/men/cx.png')
