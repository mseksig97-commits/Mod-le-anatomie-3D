"""Textures procédurales répétables : fibres parallèles (ligaments, capsules) et lamelles croisées (disques). Dessinées par calcul, sans photo ni texture d'un tiers."""
import numpy as np,sys
from PIL import Image
N=512
def bruit(su,sv,g,pente=0.):
    """bruit gaussien répétable, sigma su (travers) x sv (long) en pixels ; pente : inclinaison des fibres"""
    r=np.random.default_rng(g).standard_normal((N,N));f=np.fft.fftfreq(N)*2*np.pi;a,b=np.meshgrid(f,f);k=np.exp(-.5*((a*su)**2+((b+pente*a)*sv)**2))
    x=np.fft.ifft2(np.fft.fft2(r)*k).real;return (x-x.mean())/x.std()
def onde(h,d):
    """décale les fibres latéralement selon d (pixels) pour une légère ondulation"""
    y,x=np.mgrid[:N,:N];q=x+d;i=np.floor(q).astype(int);w=q-i;return h[y,i%N]*(1-w)+h[y,(i+1)%N]*w
def fibres(g=1):
    h=.55*bruit(5,170,g)+.55*bruit(2.2,120,g+1)+.45*bruit(1.0,70,g+2);h=onde(h,2.2*bruit(60,45,g+3)+.8*bruit(25,30,g+5));h=np.tanh(h*.75);return h,bruit(38,60,g+4),bruit(16,200,g+6)
def lamelles(g=20):
    # deux familles de fibres obliques (environ 30 degrés) vues par plages
    y,x=np.mgrid[:N,:N]/N*2*np.pi;r=np.random.default_rng(g);F=[]
    for s in(1,-1):
        h=np.zeros((N,N))
        for _ in range(60):
            a=int(r.integers(18,70));b=int(round(a*.577+r.normal(0,2)));h+=np.cos(a*y+s*b*x+r.uniform(0,6.3))/np.sqrt(a/18)
        F.append(h/h.std())
    m=1/(1+np.exp(-3*bruit(34,34,g+1)));h=np.tanh((F[0]*m+F[1]*(1-m))*.6+.35*bruit(200,3,g+2));return h,bruit(40,40,g+3),bruit(120,8,g+4)
def ecrire(nom,h,l,m,sombre,clair,froid,rel):
    c=np.array(sombre)+(np.array(clair)-np.array(sombre))*np.clip(.62+.34*h,0,1)[...,None];c=c+np.array(froid)*(np.clip(l,-2,2)*.5)[...,None];c=c*(1+.035*np.clip(m,-2,2))[...,None]
    Image.fromarray((np.clip(c,0,1)*255).astype('uint8')).save(nom+'_couleur.jpg',quality=84)
    gx=(np.roll(h,-1,1)-np.roll(h,1,1))/2*rel;gy=(np.roll(h,-1,0)-np.roll(h,1,0))/2*rel;n=np.stack([-gx,gy,np.ones_like(h)],-1);n/=np.linalg.norm(n,axis=2)[...,None]
    Image.fromarray(((n*.5+.5)*255).round().astype('uint8')).save(nom+'_relief.jpg',quality=86)
if __name__=='__main__':
    ecrire('fibres',*fibres(),(.70,.71,.73),(1.,1.,.985),(-.014,0,.014),2.2);ecrire('lamelles',*lamelles(),(.55,.62,.70),(.86,.91,.95),(-.015,0,.015),1.8)
