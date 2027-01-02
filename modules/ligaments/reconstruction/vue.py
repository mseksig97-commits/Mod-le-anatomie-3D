"""Vues orthographiques rapides avec graduations en mm, pour relever des points sur les os."""
import os,numpy as np
from PIL import Image,ImageDraw,ImageFont
import glob
_z=np.load(os.environ['MAILLAGES']);Z={k:_z[k] for k in _z.files}
class _D(dict):
    files=property(lambda s:list(s))
Z=_D(Z)
_c={}
def os_(n):
    if n not in _c:_c[n]=(Z[n+'/v'].astype(float),Z[n+'/t'].astype(np.int64))
    return _c[n]
NOMS=sorted({k[:-2] for k in Z.files if k.endswith('/v')})
F=ImageFont.truetype([g for g in glob.glob('/usr/share/fonts/truetype/*/*.ttf') if 'DejaVuSans.ttf' in g or 'LiberationSans-Regular' in g][0],13)
# vue : (axe horizontal, signe, axe vertical, signe, axe de profondeur, signe : +1 = l'observateur est du côté positif)
V={'A':(0,1,2,1,1,-1),'P':(0,-1,2,1,1,1),'R':(1,-1,2,1,0,-1),'L':(1,1,2,1,0,1),'S':(0,-1,1,-1,2,1),'I':(0,1,1,-1,2,-1)}
PAL=[(.90,.83,.68),(.80,.86,.92),(.86,.92,.80),(.93,.80,.76),(.84,.80,.92),(.95,.90,.70),(.76,.90,.90)]
def points(v,t,pas):
    a,b,c=v[t[:,0]],v[t[:,1]],v[t[:,2]];n=np.cross(b-a,c-a);A=np.linalg.norm(n,axis=1);n=n/A[:,None].clip(1e-12);k=np.maximum(1,np.ceil(A/2/pas**2*5)).astype(int);i=np.repeat(np.arange(len(t)),k)
    r=np.random.default_rng(0).random((len(i),2));m=r.sum(1)>1;r[m]=1-r[m];return a[i]+r[:,:1]*(b[i]-a[i])+r[:,1:]*(c[i]-a[i]),n[i]
def rendre(pieces,vue,lo,hi,pas=.25,rep=None,gr=10,couleurs=None):
    """pieces : [(v,t)] ; lo, hi : boîte dans le repère rep=(O,M) (lignes de M = axes locaux)."""
    h,sh,w,sw,d,sd=V[vue];lo,hi=np.array(lo,float),np.array(hi,float);W,H=int((hi[h]-lo[h])/pas)+1,int((hi[w]-lo[w])/pas)+1
    zb=np.full(W*H,-1e9);C=np.zeros((W*H,3));C[:]=(.2,.22,.26)
    for i,(v,t) in enumerate(pieces):
        q=v if rep is None else (v-rep[0])@rep[1].T;m=((q[t]>=lo-2)&(q[t]<=hi+2)).all(2).any(1)
        if not m.any():continue
        p,n=points(q,t[m],pas);k=((p>=lo)&(p<=hi)).all(1);p,n=p[k],n[k];n=n*np.sign(n[:,d]*sd+1e-9)[:,None];x=((p[:,h]-lo[h]) if sh>0 else (hi[h]-p[:,h]))/pas;y=(hi[w]-p[:,w])/pas if sw>0 else (p[:,w]-lo[w])/pas
        if w==1:y=(p[:,1]-lo[1])/pas                                     # antérieur en haut
        j=y.astype(int)*W+x.astype(int);z=p[:,d]*sd;o=np.argsort(z);j,z,n=j[o],z[o],n[o];g=z>zb[j];j,z,n=j[g],z[g],n[g];zb[j]=z
        e=np.zeros(3);e[d]=sd;e[h]=-.45*sh;e[w]=.45*(sw if w==2 else -1);e/=np.linalg.norm(e);s=np.abs(n@np.eye(3)[d])*.35+np.clip(n@e,0,1)*.6+.12;c=(couleurs or PAL)[i%len(couleurs or PAL)];C[j]=np.array(c)*s[:,None]
    I=Image.fromarray((np.clip(C,0,1).reshape(H,W,3)*255).astype('uint8'));f=2 if W<450 and pas>=.25 else 1;I=I.resize((W*f,H*f));D=ImageDraw.Draw(I)
    for a in np.arange(np.ceil(lo[h]/gr)*gr,hi[h],gr):
        x=((a-lo[h]) if sh>0 else (hi[h]-a))/pas*f;D.line([x,0,x,H*f],fill=(90,110,140));D.text((x+2,0),f'{"xyz"[h]}{a:.0f}',font=F,fill='yellow')
    for a in np.arange(np.ceil(lo[w]/gr)*gr,hi[w],gr):
        y=((hi[w]-a) if w==2 else (a-lo[w]))/pas*f;D.line([0,y,W*f,y],fill=(90,110,140));D.text((2,y+1),f'{"xyz"[w]}{a:.0f}',font=F,fill='cyan')
    D.text((W*f-22,H*f-18),vue,font=F,fill='white');return I
def planche(L,out,n=2):
    r=[L[i:i+n] for i in range(0,len(L),n)];W=max(sum(i.width+6 for i in q) for q in r);H=sum(max(i.height for i in q)+6 for q in r);P=Image.new('RGB',(W,H));y=0
    for q in r:
        x=0
        for i in q:P.paste(i,(x,y));x+=i.width+6
        y+=max(i.height for i in q)+6
    P.save(out);print(out,P.size)
