import numpy as np
from scipy import ndimage as nd
from PIL import Image
v=np.load('/tmp/sq/volume.npz');I=np.load('iso.npy');u=v['uh'];Z,Y,X=I.shape;h=.48828125
def ech(x0,y0,z):   # z mm
    yy,xx=np.mgrid[0:Y,0:X];xm=(xx+85-255.5)*h+x0;ym=(yy+10-255.5)*h+y0
    return nd.map_coordinates(u[int(-138-z)-1:int(-138-z)+3].astype(np.float32),[np.full(xm.shape,-138-z-(int(-138-z)-1)),(ym+239.53)/.9375,(xm+239.53)/.9375],order=1)
z=-38-150*1.;k=int(round(150*2.048));R=nd.gaussian_filter(np.clip(I[k].astype(np.float32),-500,1200),1)
b=min(((np.abs(nd.gaussian_filter(np.clip(ech(a,c,z),-500,1200),.3)-R).mean(),a,c) for a in np.arange(-1.5,1.6,.25) for c in np.arange(-1.5,1.6,.25)));print('decalage',b)
bz=min((np.abs(nd.gaussian_filter(np.clip(ech(b[1],b[2],z+d),-500,1200),.3)-R).mean(),d) for d in np.arange(-2,2.1,.5));print('dz',bz)
n1=Z;ex=[];zf=lambda k:-38-k/2.048
for k in range(Z-12,Z+90):ex.append(ech(b[1],b[2],zf(k)))
ex=np.stack(ex);W=np.concatenate([I,np.zeros((90,Y,X),np.int16)]);w=np.clip((np.arange(102)-1)/5,0,1)[:,None,None];W[Z-12:Z]=((1-w[:12])*I[Z-12:Z]+w[:12]*ex[:12]);W[Z:]=ex[12:]
np.save('iso2.npy',W.astype(np.int16));print(W.shape)
m=W[330:].max(2).astype(float);a=W[330:].max(1).astype(float);T=np.concatenate([np.pad(q,((0,0),(0,400-q.shape[1])))[:, :400] if q.shape[1]<400 else q[:,:400] for q in(m,a)],1);Image.fromarray((np.clip((T+100)/1600,0,1)*255).astype('uint8')).resize((1600,380)).save('bas.png')
