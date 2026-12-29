# cartes de surface du crane : image de profondeur + lame sombre, vues orthogonales, pour poser les sutures en coordonnees iso
import numpy as np
from scipy import ndimage as nd
from PIL import Image,ImageDraw
V=np.load('iso.npy').astype(np.float32);B=nd.gaussian_filter(V,.7)>250
V=nd.gaussian_filter(V,.5)
def vue(ax,sens,nom,rng=None):
    b=np.moveaxis(B,ax,0);v=np.moveaxis(V,ax,0)
    if sens<0:b=b[::-1];v=v[::-1]
    if rng:b=b[rng];v=v[rng]
    d=b.argmax(0);ok=b.any(0);yy,xx=np.indices(d.shape)
    # HU moyen juste sous la surface : les sutures paraissent sombres
    m=np.min([v[np.minimum(d+k,len(v)-1),yy,xx] for k in(2,3,4)],0)
    ds=nd.gaussian_filter(d.astype(float),.8);gy,gx=np.gradient(ds);sh=np.clip(1/np.sqrt(1+gx**2+gy**2)*(1-.3*gx-.3*gy),0,1.3)
    I=np.where(ok,np.clip(sh*160*np.clip((m+200)/1100,.15,1.4),0,255),0).astype('uint8');s=4
    t=Image.fromarray(I).resize((I.shape[1]*s,I.shape[0]*s),2).convert('RGB');D=ImageDraw.Draw(t)
    for q in range(0,I.shape[1],25):D.line([q*s,0,q*s,6 if q%50 else 12],fill='yellow');D.text((q*s+2,0),str(q),fill='yellow')
    for q in range(0,I.shape[0],25):D.line([0,q*s,6 if q%50 else 12,q*s],fill='cyan');D.text((8,q*s-5),str(q),fill='cyan')
    t.save(f'{nom}.png');np.save(f'{nom}_prof.npy',d if sens>0 else (B.shape[ax]-1-d));print(nom,t.size)
vue(1,-1,'s_ar')
# vue arriere : table externe, HU minimal profond (diploe franchi par une suture)
v=np.moveaxis(V,1,0)[::-1];b=np.moveaxis(B,1,0)[::-1];d=b.argmax(0);ok=b.any(0);yy,xx=np.indices(d.shape)
m=np.stack([v[np.minimum(d+k,len(v)-1),yy,xx] for k in range(1,16)]);f=m[1:4].min(0);loc=nd.gaussian_filter(f,8);I=np.where(ok,np.clip(150+(f-loc)*.35,0,255),0).astype('uint8')
Image.fromarray(I[60:330]).resize((1240,1080),2).save('ar2.png')
