"""Ménisques : contours radiaux -> surface fermée, ramenée dans le repère du modèle avec le recalage du tibia."""
import sys;sys.path.insert(0,'/tmp/men')
import numpy as np,pickle
from scipy.interpolate import PchipInterpolator as Pc
from scipy.spatial.transform import Rotation as Ro
from scipy.spatial import cKDTree
from profils import P;from cornes import CORNES;import rad;from recal import normales;from retablir import lisseur
R=pickle.load(open('/tmp/men/recal.pkl','rb'));M=np.load('/tmp/ep/lisse.npz')
ORD={'dm':(246,112+360),'sm':(60,300),'dl':(90,355),'sl':(180,110+360)}
NOM={'dm':('meniscus_medialis_dx','dx'),'sm':('meniscus_medialis_sn','sn'),'dl':('meniscus_lateralis_dx','dx'),'sl':('meniscus_lateralis_sn','sn')}
def monde(x,y,z):
    X=600+x;Y=200+y;n=2222+z/3;return np.stack([(X-1024)*.33,(568-Y)*.33,963-n],-1)
def stations(c):
    """Toutes les coupes d'un ménisque dans l'ordre, en pixels : (n, 5, 3)."""
    A=sorted((a if a>=ORD[c][0] else a+360) for a in P[c]);cx,cy=rad.C[c];S=[]
    for a in A:
        q=np.array(P[c][a%360 if a%360 in P[c] else a]);w=np.radians(a);S.append(np.c_[cx+q[:,0]*np.cos(w),cy+q[:,0]*np.sin(w),q[:,1]])
    S=np.array(S)
    if c in CORNES:
        H=np.array(CORNES[c]);d=[np.linalg.norm(S[e].mean(0)-H[0].mean(0)) for e in(0,-1)]
        S=np.r_[H[::-1],S] if d[0]<d[1] else np.r_[S,H]
    return S
def retour(q,cote):
    p,o=R['tibia_'+cote];return (q-o-p[:3])@Ro.from_rotvec(p[3:]/50).as_matrix()+o
def surface(c,na=120,m=8):
    S=stations(c);u=np.r_[0,np.cumsum(np.linalg.norm(np.diff(S[:,2:4].mean(1),axis=0),axis=1))];f=Pc(u,S.reshape(len(S),-1));Q=f(np.linspace(0,u[-1],na)).reshape(na,5,3)
    # adoucit les relevés le long de l'arc
    from scipy.ndimage import gaussian_filter1d;Q=gaussian_filter1d(Q,2,axis=0,mode='nearest')
    ring=[]
    for q in Q:
        t,mh,h,b,mb=q;s=np.linspace(0,1,m,endpoint=False)[:,None];cu=lambda p0,p1,p2:(1-s)*(1-2*s)*p0+4*s*(1-s)*p1+s*(2*s-1)*p2
        e=((h+b)/2-t)*[1,1,0];out=(h+b)/2+.6*e/max(np.linalg.norm(e),1e-6);ring.append(np.r_[cu(t,mh,h),cu(h,out,b),cu(b,mb,t)])
    ring=np.array(ring);k=ring.shape[1];V=monde(*np.moveaxis(ring,-1,0));v=V.reshape(-1,3);F=[]
    for i in range(na-1):
        for j in range(k):
            a,b,cc,d=i*k+j,i*k+(j+1)%k,(i+1)*k+j,(i+1)*k+(j+1)%k;F+=[[a,b,d],[a,d,cc]]
    e0,e1=len(v),len(v)+1;v=np.r_[v,[V[0].mean(0)],[V[-1].mean(0)]]
    for j in range(k):F+=[[e0,(j+1)%k,j],[e1,(na-1)*k+j,(na-1)*k+(j+1)%k]]
    return v,np.array(F)
def dedans(p,n):
    v=M[n+'/v'].astype(float);T=cKDTree(v);nn=normales(v,M[n+'/t']);d,j=T.query(p,k=4);return (((p[:,None]-v[j])*nn[j]).sum(-1)).mean(1),nn[j[:,0]]
if __name__=='__main__':
    O={}
    for c in P:
        nom,co=NOM[c];v,f=surface(c);v=retour(v,co);W=lisseur(len(v),f)
        for _ in range(4):v=v+.5*(W@v-v);v=v-.52*(W@v-v)
        s=[];mx=[]
        for o in('femur','tibia'):
            d,_=dedans(v,f'{o}_{co}');s.append((d<0).mean());mx.append(d.min())
        vol=abs(np.einsum('ij,ij->i',v[f[:,0]],np.cross(v[f[:,1]],v[f[:,2]])).sum()/6)
        x=v[:-2].reshape(-1,24,3);ep=np.linalg.norm(x[:,8]-x[:,16],axis=1);la=np.linalg.norm(x[:,0]-(x[:,8]+x[:,16])/2,axis=1)
        print(nom,'volume mm3 %.0f'%vol,'dans femur/tibia %.3f %.3f'%tuple(s),'profondeur %.1f %.1f'%tuple(mx),'hauteur externe mm',np.percentile(ep,(10,50,90)).round(1),'largeur',np.percentile(la,(10,50,90)).round(1),'etendue',np.ptp(v,0).round(1))
        O[nom+'/v'],O[nom+'/t']=v.astype('f4'),f.astype('i4')
    np.savez('/tmp/men/meniscus.npz',**O)
