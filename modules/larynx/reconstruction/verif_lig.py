import sys;sys.path[:0]=['/tmp/lx','/tmp/lg']
import numpy as np,pickle
from PIL import Image,ImageDraw
from scipy.spatial.transform import Rotation as Ro
R=pickle.load(open('/tmp/lx/l.pkl','rb'));p,o=pickle.load(open('/tmp/lx/recal.pkl','rb'))['tout'];M=Ro.from_rotvec(p[3:]/40).as_matrix()
def inv(q):
    w=(q-o-p[:3])@M+o;return np.stack([w[:,0]/.33+1024-860,108-w[:,1]/.33,(-227-w[:,2])*3],1)
L=np.load('/tmp/lx/lisse.npz');W=np.load('/tmp/lx/w.npy',mmap_mode='r');S=[(inv(x['v']),x['t'],'#ff0' if 'voc' in n else '#0ff' if 'vest' in n else '#0f0') for n,x in R.items()]+[(inv(L[k].astype(float)),L[k[:-1]+'t'],'#f0f') for k in L.files if k.endswith('/v') and 'hyoid' not in k and 'tritic' not in k]
I=[];s=5
for k in map(int,sys.argv[1].split(',')):
    m=Image.fromarray(W[k,95:215,115:250]).resize((135*s,120*s),3).point(lambda v:min(255,int(v*1.5)));m2=m.copy();d=ImageDraw.Draw(m2);d.text((5,5),f'k{k}',fill='yellow')
    for v,f,c in S:
        t=v[f];h=t[:,:,2]-k-.013
        for q,g in zip(t[(h.min(1)<0)&(h.max(1)>0)],h[(h.min(1)<0)&(h.max(1)>0)]):
            P=[tuple(((q[i]+g[i]/(g[i]-g[j])*(q[j]-q[i]))[:2]-[115,95]+.5)*s) for i,j in((0,1),(1,2),(2,0)) if g[i]*g[j]<0]
            if len(P)==2:d.line(P,fill=c)
    I.append(m2)
w,h=I[0].size;X=Image.new('RGB',(3*w,-(-len(I)//3)*h))
for i,m in enumerate(I):X.paste(m,(i%3*w,i//3*h))
X.save(sys.argv[2])
