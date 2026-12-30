"""vue3.py labels.npz noms sortie : aperçu 3D ombré (marche des cubes) sous 4 angles."""
import sys,numpy as np
from skimage.measure import marching_cubes
from scipy import ndimage as nd
from PIL import Image
A=np.load(sys.argv[1]);W=A['W'];N=list(A['noms']);sel=sys.argv[2].split(',');cols=[(200,70,60),(230,220,200),(90,160,220),(120,200,110),(230,170,60),(180,110,200),(240,130,130),(100,210,210),(160,160,90),(220,90,160),(140,140,240)]
P=[];C=[];NN=[]
for i,n in enumerate(sel):
    m=(W==N.index(n)+1).astype('i4');b=nd.find_objects(m)[0];q=nd.gaussian_filter(np.pad(m[b],3).astype('f4'),(1,1.3,1.3));v,f,no,_=marching_cubes(q,.5,spacing=(1,.66,.66),step_size=1);v+=np.array([b[0].start,b[1].start*.66,b[2].start*.66]);P.append(v);NN.append(-no);C.append(np.tile(cols[i%11],(len(v),1)))
P=np.vstack(P);NN=np.vstack(NN);C=np.vstack(C).astype(float);c=(P.max(0)+P.min(0))/2;P=P-c;R=np.abs(P).max()*1.05;S=520;O=Image.new('RGB',(4*S,S))
for j,(u,v,w) in enumerate((((0,0,1),(1,0,0),(0,1,0)),((0,0,-1),(1,0,0),(0,-1,0)),((0,1,0),(1,0,0),(0,0,-1)),((0,0,1),(0,1,0),(-1,0,0)))):
    u,v,w=map(np.array,(u,v,w));x=((P@u)/R*.5+.5)*S;y=((P@v)/R*.5+.5)*S;d=P@w;o=d.argsort();sh=np.clip(np.abs(NN@w)*.75+.25,0,1);im=np.zeros((S+2,S+2,3),'u1')
    for a in(0,1):
        for b in (0,1):im[(y[o].astype(int)+a).clip(0,S),(x[o].astype(int)+b).clip(0,S)]=(C*sh[:,None])[o]
    O.paste(Image.fromarray(im[:S,:S]),(j*S,0))
O.save(sys.argv[3])
