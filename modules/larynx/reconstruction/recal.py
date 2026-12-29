"""Recale les cartilages relevés sur les cryosections vers le scanner (repère du modèle) : rigide, d'après leurs parties ossifiées."""
import sys;sys.path.insert(0,'/tmp/lx')
import numpy as np,pickle
from masque import maille,C
from scipy.ndimage import map_coordinates as mc,gaussian_filter
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro
Z=np.load('/tmp/lx/ct.npz');I=np.clip(Z['V'],0,700);z,x,y=Z['z'],Z['x'],Z['y']
def monde(p):return np.stack([(860+p[:,0]-1024)*.33,(108-p[:,1])*.33,-227-p[:,2]/3],1)
def ech(J,q):return mc(J,[z[0]-q[:,2],(q[:,1]-y[0])/.4,(q[:,0]-x[0])/.4],order=1,mode='constant')
M={n:maille(n) for n in C}
def nuage(noms):
    A=[];B=[];rg=np.random.default_rng(0)
    for n in noms:
        v,f=M[n];v=monde(v);t=v[f];c=t.mean(1);w=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);l=np.linalg.norm(w,axis=1);w/=l[:,None]+1e-9
        if np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()<0:w=-w
        k=rg.choice(len(c),4000,p=l/l.sum());A.append(c[k]-.5*w[k]);B.append(c[k]+1.8*w[k])
    return np.concatenate(A),np.concatenate(B)
def recaler(noms,p0=None,titre=''):
    A,B=nuage(noms);o=A.mean(0);T=lambda q,p:(q-o)@Ro.from_rotvec(p[3:]/40).as_matrix().T+o+p[:3];best=None
    for s in(2.5,1.,.5):
        J=gaussian_filter(I,(s,s/.4,s/.4));f=lambda p:-(ech(J,T(A,p)).mean()-ech(J,T(B,p)).mean())
        if best is None:
            S=[]
            if p0 is not None:best=p0.copy();r=minimize(f,best,method='Powell',options=dict(xtol=.01,ftol=1e-4));best=r.x;continue
            for dy in(-25,-20,-30):
                for dz in(-8,0,8,16):
                    for r in(-8,8):S.append(minimize(f,np.array([0,dy,dz,r,0,0.]),method='Powell',options=dict(maxiter=6,xtol=.05,ftol=1e-3)))
            S.sort(key=lambda r:r.fun);print([(round(r.fun),r.x.round(1).tolist()) for r in S[:4]]);best=S[0].x
        r=minimize(f,best,method='Powell',options=dict(xtol=.005,ftol=1e-5));best=r.x
    print(titre,'score',round(-r.fun),'param',best.round(2),'dedans',ech(I,T(A,best)).mean().round(),'dehors',ech(I,T(B,best)).mean().round());return best,o
def transf(q,p,o):return (q-o)@Ro.from_rotvec(p[3:]/40).as_matrix().T+o+p[:3]
if __name__=='__main__':
    b=recaler(['cartilago_thyreoidea'],titre='thyroide')
    def depuis(o2):p=b[0].copy();q=transf(o2[None],*b)[0];p[:3]=q-o2;return p
    G=['cartilago_cricoidea','cartilago_arytenoidea_dx','cartilago_arytenoidea_sn'];c=recaler(G,depuis(nuage(G)[0].mean(0)),'cricoide+arytenoides')
    H=['cartilago_thyreoidea']+G;a=recaler(H,depuis(nuage(H)[0].mean(0)),'tout')
    A=nuage(G)[0];d=transf(A,*b)-transf(A,*c);print('écart thyroïde/cricoïde mm',np.linalg.norm(d,axis=1).mean().round(2),d.mean(0).round(2));d=transf(A,*b)-transf(A,*a);print('écart thyroïde/tout',np.linalg.norm(d,axis=1).mean().round(2))
    print('tiers',[round(ech(I,transf(monde(M[n][0]),*a)).mean()) for n in C])
    pickle.dump(dict(tout=a,thyr=b,cric=c),open('/tmp/lx/recal.pkl','wb'))
    from PIL import Image,ImageDraw
    from skimage.measure import find_contours
    im=[];L=np.load('/tmp/ep/lisse.npz')
    S=[(transf(monde(M[n][0]),*a),M[n][1],'#0f0') for n in C]+[(L['os_hyoideum/v'].astype(float),L['os_hyoideum/t'],'#f0f')]
    for zz in(-232,-236,-240,-244,-248,-252,-256,-260,-264,-268,-272,-276,-280,-284,-288,-292):
        k=int(z[0]-zz);m=Image.fromarray((np.clip((Z['V'][k,60:185,50:225]+100)/800,0,1)*255).astype('uint8')).resize((525,375)).convert('RGB');d=ImageDraw.Draw(m);d.text((5,5),f'z{zz}',fill='yellow')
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
    W.save('/tmp/lx/rc.png')
