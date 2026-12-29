"""Superpose le modèle aux cryosections : sup.py sortie colonnes region:z ... ; PLUS=pièces supplémentaires npz"""
import sys,os,pickle,numpy as np;sys.path.insert(0,'/tmp/cp')
from recal import *;from PIL import Image,ImageDraw
Z=dict(np.load('/tmp/cp/lisse_h.npz'));R=pickle.load(open('/tmp/cp/recal.pkl','rb'))
if os.environ.get('PLUS'):
    q=np.load(os.environ['PLUS']);Z.update({k:q[k] for k in q.files})
def tr(T,a,z):
    w=T[...,a]-z;k=(w.min(1)<0)&(w.max(1)>0);o=[]
    for tri,q in zip(T[k],w[k]):
        L=[tri[e]+q[e]/(q[e]-q[f])*(tri[f]-tri[e]) for e,f in((0,1),(1,2),(2,0)) if q[e]*q[f]<0]
        if len(L)==2:o.append(L)
    return o
nc=int(sys.argv[2]);V=sys.argv[3:];K=1.9;W=None;cache={}
for i,s in enumerate(V):
    r,z=s.split(':');z=float(z);I=np.load(f'/tmp/cp/w_{r}.npy',mmap_mode='r');k=int(round(963-z-REG[r][0]));a=np.asarray(I[k]);h,w=a.shape[:2];im=Image.fromarray(a[::-1]).resize((int(w*K),int(h*K)),3);D=ImageDraw.Draw(im);reg,c=r.split('_');P={'hanche':'os_coxae','epaule':'scapula'}[reg]+'_'+c;D.text((4,4),s,fill='yellow')
    for n in Z:
        if not n.endswith('/v'):continue
        n=n[:-2];b=n[:-3];piece='capsula' in n or 'labrum' in n
        if not(n==P or (n[-2:]==c and (piece or b in('femur','humerus')))):continue
        if (n,r) not in cache:v=applique(R,P,Z[n+'/v'].astype(float));cache[n,r]=pix(v,r).T[Z[n+'/t']]
        col=(0,255,0) if n==P else (255,255,0) if 'labrum' in n else (0,230,255) if piece else (120,255,120)
        for L in tr(cache[n,r],0,k):D.line([(p[2]*K,(h-1-p[1])*K) for p in L],fill=col)
    if W is None:W=Image.new('RGB',(nc*(im.width+4),-(-len(V)//nc)*(im.height+4)))
    W.paste(im,(i%nc*(im.width+4),i//nc*(im.height+4)))
W.save(sys.argv[1]);print(W.size)
