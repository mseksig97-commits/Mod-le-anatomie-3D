import sys;sys.path.insert(0,'/tmp/men')
import numpy as np,pickle
from recal import pix,normales;from scipy.spatial.transform import Rotation as Ro;from scipy import ndimage as nd
from PIL import Image,ImageDraw
R=pickle.load(open('/tmp/men/recal.pkl','rb'));Z=np.load('/tmp/ep/lisse.npz');I=np.load('/tmp/men/w.npy',mmap_mode='r');F=np.load('/tmp/men/F1.npy',mmap_mode='r')
def applique(n,v):
    p,o=R[n];return (v-o)@Ro.from_rotvec(p[3:]/50).as_matrix().T+o+p[:3]
if __name__=='__main__':
    W=Image.new('RGB',(1500,1080));Q={}
    for n in R:
        v=applique(n,Z[n+'/v'].astype(float));t=Z[n+'/t'];Q[n]=(pix(v),t);nn=normales(v,t)
        k=(v[:,2]<v[:,2].min()+30) if 'fem' in n else (v[:,2]>v[:,2].max()-30);v2,n2=v[k][::7],nn[k][::7]
        d=np.arange(-2.5,2.51,.1);P=np.stack([nd.map_coordinates(F,pix(v2+n2*x),order=1) for x in d]);b=d[P.argmax(0)];ok=P.max(0)>8
        print(n,'bord - modele, quartiles mm',np.percentile(b[ok],(25,50,75)).round(2),'part nette',ok.mean().round(2))
    j=0
    for c,x0,ys,xs in(('dx',60,(165,205,245),(160,280)),('sn',460,(205,245,285),(570,700))):
        for ax,val in [(1,y) for y in ys[:3]]:
            a=I[60:200,val,x0:x0+330];im=Image.fromarray(np.asarray(a)).resize((495*1,210*1));s=1.5
            im=Image.fromarray(np.asarray(a)).resize((495,210),3);D=ImageDraw.Draw(im)
            for n in('femur_'+c,'tibia_'+c):
                q,t=Q[n];T=q.T[t];u=T[...,1]-val;
                for tri,w in zip(T[(u.min(1)<0)&(u.max(1)>0)],u[(u.min(1)<0)&(u.max(1)>0)]):
                    L=[]
                    for e,f in((0,1),(1,2),(2,0)):
                        if w[e]*w[f]<0:h=w[e]/(w[e]-w[f]);m=tri[e]+h*(tri[f]-tri[e]);L.append(((m[2]-x0)*s,(m[0]-60)*s))
                    if len(L)==2:D.line(L,fill=(0,255,0))
            W.paste(im.resize((750,318)),(0 if c=='dx' else 750,(j%3)*330));j+=1
    W.save('/tmp/men/ver.png')
