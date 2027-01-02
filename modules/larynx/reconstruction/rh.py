import sys;sys.path.insert(0,'/tmp/lx')
from recal import *
from PIL import Image,ImageDraw
import pickle
a=pickle.load(open('/tmp/lx/recal.pkl','rb'))['tout'];Zh=np.load('/tmp/lx/ct_h.npz')
im=[];L=np.load('/tmp/ep/lisse.npz')
Q=np.load('/tmp/lx/brut.npz');S=[(transf(monde(M[n][0]),*a),M[n][1],'#0f0') for n in C]+[*[(Q[n[:-2]+'/v'].astype(float),Q[n[:-2]+'/t'],'#f0f') for n in Q.files if n.endswith('/v') and ('hyo' in n or 'tritic' in n) and 'thyreo' not in n]]
for zz in(-229,-231,-233,-234,-235,-236,-237,-238,-240,-242,-243,-244,-246,-248,-251,-253):
    k=int(-217-zz);m=Image.fromarray((np.clip((Zh['V'][k,60:185,50:225]+100)/800,0,1)*255).astype('uint8')).resize((525,375)).convert('RGB');d=ImageDraw.Draw(m);d.text((5,5),f'z{zz}',fill='yellow')
    for v,f,co in S:
        t=v[f];h=t[:,:,2]-zz
        for q,g in zip(t[(h.min(1)<0)&(h.max(1)>0)],h[(h.min(1)<0)&(h.max(1)>0)]):
            P=[]
            for i,j in((0,1),(1,2),(2,0)):
                if g[i]*g[j]<0:w=g[i]/(g[i]-g[j]);r=q[i]+w*(q[j]-q[i]);P.append((((r[0]-x[0])/.4-50+.5)*3,((r[1]-y[0])/.4-60+.5)*3))
            if len(P)==2:d.line(P,fill=co)
    im.append(m)
W=Image.new('RGB',(2100,1500))
for i,m in enumerate(im):W.paste(m,(i%4*525,i//4*375))
W.save('/tmp/lx/rh.png')
