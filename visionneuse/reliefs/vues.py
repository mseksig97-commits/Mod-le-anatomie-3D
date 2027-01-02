"""Vues graduées d'un os (0 à 100 sur chaque axe) et relevé d'un point de surface à partir d'une vue.
Vues : A avant (ou palmaire), P arrière (ou dorsale), D côté droit (latéral d'un os droit), G côté gauche (médial), S dessus, I dessous."""
import sys,bpy,numpy as np
from mathutils.bvhtree import BVHTree
from mathutils import Vector as Ve
from PIL import Image,ImageDraw,ImageFont
class _Z:                                                  # un descripteur de fichier par processus
    p=None
    def __getitem__(s,k):
        import os
        if s.p!=os.getpid():s.f=np.load(os.environ['MAILLAGES']);s.p=os.getpid();s.m={}
        if k not in s.m:s.m[k]=s.f[k]
        return s.m[k]
Z=_Z();_c={}
def os_(n):
    if n not in _c:
        v,t=Z[n+'/v'].astype(float),Z[n+'/t'].astype(int);c=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
        if np.einsum('ij,ij->',v[t[:,0]]-v[0],c)<0:t=t[:,::-1];c=-c
        N=np.stack([np.bincount(t.ravel(),np.repeat(c[:,i],3),len(v)) for i in range(3)],1);N/=np.linalg.norm(N,axis=1)[:,None].clip(1e-12)
        _c[n]=(v,t,N,BVHTree.FromPolygons(v.tolist(),t.tolist()))
    return _c[n]
u_=lambda a:a/np.linalg.norm(a)
def main_rep(c):
    m=lambda n:Z[n+'_'+c+'/v'].astype(float).mean(0);P=m('os_capitatum');z=u_(P-m('phalanx_proximalis_manus_3'));x=m('os_metacarpi_5')-m('os_metacarpi_2');x=u_(x-z*(x@z));y=np.cross(z,x)*(1 if c=='dx' else -1);return np.stack([x,y,z])
def pied_rep(c):
    m=lambda n:Z[n+'_'+c+'/v'].astype(float).mean(0);y=u_(m('calcaneus')-m('os_metatarsi_2'));x=m('os_metatarsi_1')-m('os_metatarsi_5');x=u_(x-y*(x@y));z=np.cross(x,y)*(1 if c=='dx' else -1);return np.stack([x,y,z])
CARPE=('os_scaph','os_lun','os_triq','os_pisi','os_trap','os_capit','os_ham','os_metacarpi','phalanx','os_sesamoideum_p','os_sesamoideum_i')
PIED=('talus','calcaneus','os_navic','os_cunei','os_cuboid','os_metatarsi','os_sesamoideum_h')
def repere(n):
    """x médial (gauche du sujet pour les os impairs), y arrière, z haut ; main : y dorsal, z proximal ; pied : y proximal, z dorsal"""
    c=n[-2:]
    if n.startswith(PIED) or 'pedis' in n:R=pied_rep(c)
    elif n.startswith(CARPE):R=main_rep(c)
    else:
        R=np.eye(3)
        if c=='sn':R[0]*=-1
    if n.startswith(('phalanx','os_metacarpi','os_metatarsi')) or n[:5] in('humer','radiu','ulna_','femur','tibia','fibul'):   # axe propre de l'os long
        v=Z[n+'/v'].astype(float);a=np.linalg.svd(v[::5]-v.mean(0),full_matrices=False)[2][0];k=1 if ('pedis' in n or 'metatarsi' in n) else 2;a=a*np.sign(a@R[k]);o=0;x=u_(R[o]-a*(a@R[o]));m=3-k
        s=np.sign(np.linalg.det(R));S=np.zeros((3,3));S[k]=a;S[o]=x;y=np.cross(a,x) if k==2 else np.cross(x,a);S[m]=u_(y)*np.sign(y@R[m]);R=S
    return R
#            regard (vers l'os), droite, haut
VUE={'A':((0,1,0),(1,0,0),(0,0,1)),'P':((0,-1,0),(-1,0,0),(0,0,1)),'D':((1,0,0),(0,-1,0),(0,0,1)),'G':((-1,0,0),(0,1,0),(0,0,1)),'S':((0,0,-1),(1,0,0),(0,-1,0)),'I':((0,0,1),(1,0,0),(0,1,0))}
def cadre(n,w):
    R=repere(n);v=os_(n)[0];q=v@R.T;lo,hi=q.min(0),q.max(0);d,r,h=(np.array(a,float) for a in VUE[w[0]]);c=(lo+hi)/2;e=(hi-lo).max()*1.04
    if len(w)>1:                                         # vue oblique, ex. A+30 : tourne autour de la verticale ; A^30 : regarde de plus haut
        import re
        for s,g in re.findall(r'([+^-])(-?\d+)',w):
            g=np.radians(float(g))*(-1 if s=='-' else 1)
            if s=='^':d,h=d*np.cos(g)-h*np.sin(g),h*np.cos(g)+d*np.sin(g)
            else:d,r=d*np.cos(g)-r*np.sin(g),r*np.cos(g)+d*np.sin(g)
    return R.T@d,R.T@r,R.T@h,R.T@c,e
def point(n,w,x,y,fond=False):
    d,r,h,c,e=cadre(n,w);o=c+r*(x/100-.5)*e+h*(y/100-.5)*e-d*e;k=os_(n)[3].ray_cast(Ve(o),Ve(d))
    if k[0] is None:                                      # à côté : point visible le plus proche dans le plan de la vue
        v,_,N,_b=os_(n);a=(v-o);p=np.hypot(a@r,a@h);i=np.where(p<p.min()+.3)[0];i=i[np.argmin((v[i]@d))];return v[i],N[i]
    return np.array(k[0]),np.array(k[1])
F=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',11)
def image(n,w,T=420,marques=(),z=None):
    x0,x1,y0,y1=z or (0,100,0,100);d,r,h,c,e=cadre(n,w);v,t,N,b=os_(n);s=(x1-x0)/100*e
    im=np.full((T,T,3),(40,14,18),float);X=np.arange(0,T,2);L1=u_(-d+.5*h-.5*r)
    for j in X:
        for i in X:
            o=c+r*((x0/100-.5)*e+i/T*s)+h*((y1/100-.5)*e-j/T*s)-d*e;k=b.ray_cast(Ve(o),Ve(d))
            if k[0] is None:continue
            m=np.array(k[1]);f=t[k[2]];m=u_(N[f].mean(0));l=.25+.75*max(0,m@L1)**.9;im[j:j+2,i:i+2]=np.array((236,215,180))*l
    I=Image.fromarray(im.clip(0,255).astype('u1'));D=ImageDraw.Draw(I,'RGBA');g=10 if x1-x0>50 else 5
    for k in range(0,101,g):
        if x0<=k<=x1:q=(k-x0)/(x1-x0)*T;D.line([q,0,q,T],fill=(0,255,255,45 if k%20 else 90));(k%20==0 or g==5) and D.text((q+2,T-13),str(k),fill=(0,255,255),font=F)
        if y0<=k<=y1:q=T-(k-y0)/(y1-y0)*T;D.line([0,q,T,q],fill=(0,255,255,45 if k%20 else 90));(k%20==0 or g==5) and D.text((2,q-12),str(k),fill=(0,255,255),font=F)
    D.text((4,2),f'{n} {w}  {e:.0f} mm',fill='white',font=F);return I
def _im(a):
    try:return image(*a)
    except Exception as x:print(a[:2],repr(x));raise
def planche(L,f,col=6,T=420):
    from multiprocessing import get_context
    with get_context('fork').Pool(4) as p:I=p.starmap(image,[(a[0],a[1],T,(),a[2] if len(a)>2 else None) for a in L],1)
    W=Image.new('RGB',(col*T,-(-len(I)//col)*T));[W.paste(i,(k%col*T,k//col*T)) for k,i in enumerate(I)];W.save(f);print(W.size)
if __name__=='__main__':
    f=sys.argv[1];L=[]
    for a in sys.argv[2:]:
        n,w=a.split(':')
        for x in w.split(','):L.append((n,x) if '@' not in x else (n,x.split('@')[0],tuple(map(float,x.split('@')[1].split('/')))))
    planche(L,f,min(4,len(L)))
