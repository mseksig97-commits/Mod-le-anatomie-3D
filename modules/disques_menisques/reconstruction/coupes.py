import sys;sys.path.insert(0,__file__.rsplit('/',3)[0]+'/ligaments/reconstruction')
from lig import *
from PIL import Image,ImageDraw
_o={}
def coupe(oss,c,h,w,R=16,pas=.1,extra=[],f=1,titre=''):
    """section des os dans le plan (h,w) passant par c ; couleurs par os"""
    n=int(2*R/pas);g=(np.arange(n)-n/2)*pas;X=c+g[None,:,None]*h+(-g[:,None,None])*w;I=np.zeros((n,n,3))+.15
    lo,hi=X.reshape(-1,3).min(0)-3,X.reshape(-1,3).max(0)+3
    for k,o in enumerate(oss+extra):
        if isinstance(o,str):
            v,t=os_(o)
        else:v,t=o
        m=((v[t].max(1)>=lo)&(v[t].min(1)<=hi)).all(1)
        if not m.any():continue
        tr=v[t[m]];N=np.cross(h,w);d=(tr-c)@N
        s=(np.sign(d+1e-9)!=np.sign(d+1e-9)[:,[1,2,0]]);im=Image.new('L',(n,n));D=ImageDraw.Draw(im)
        for q,dd,ss in zip(tr,d,s):
            if ss.sum()!=2:continue
            p=[]
            for i in np.where(ss)[0]:
                j=(i+1)%3;x=q[i]+(q[j]-q[i])*dd[i]/(dd[i]-dd[j])-c;p.append((x@h/pas+n/2,-(x@w)/pas+n/2))
            D.line(p,fill=255,width=2)
        I[np.array(im)>0]=[(.95,.9,.7),(.5,.8,1),(.6,1,.6),(1,.7,.7),(.8,.6,1)][k] if isinstance(o,str) else (1,.5,.1)
    J=Image.fromarray((I*255).astype('uint8'));D=ImageDraw.Draw(J)
    for a in range(-int(R)+int(R)%5,int(R),5):D.line([a/pas+n/2,n-6,a/pas+n/2,n],fill='yellow');D.line([0,-a/pas+n/2,6,-a/pas+n/2],fill='yellow')
    D.text((8,4),titre,fill='white');return J
x,y,z=np.eye(3)
def mont(L,k,out):
    w,h=L[0].size;W=Image.new('RGB',(k*(w+4),(len(L)+k-1)//k*(h+4)))
    for i,a in enumerate(L):W.paste(a,(i%k*(w+4),i//k*(h+4)))
    W.save(out);print(W.size)
if __name__=='__main__':
    L=[]
    for s,c,sc,ac in(('dx',(-57,-27,-170),(-28.4,-35.5,-353),(-135,8,-290)),('sn',(43,-23,-171),(20.3,-36.8,-351),(116,8,-288))):
        c,sc,ac=map(lambda q:np.array(q,float),(c,sc,ac));A=['mandibula','os_temporale_'+s]
        L+=[coupe(A,c,-y,z,titre=f'ATM {s} sag, avant a droite'),coupe(A,c,x,z,titre='ATM front'),coupe(['manubrium_sterni','clavicula_'+s,'cartilago_costalis_01_'+s],sc,x,z,titre='SC front'),coupe(['manubrium_sterni','clavicula_'+s],sc,x,-y,titre='SC axial'),coupe(['scapula_'+s,'clavicula_'+s],ac,x,z,titre='AC front'),coupe(['scapula_'+s,'clavicula_'+s],ac,x,-y,titre='AC axial')]
    mont(L,6,'cp1.png')
