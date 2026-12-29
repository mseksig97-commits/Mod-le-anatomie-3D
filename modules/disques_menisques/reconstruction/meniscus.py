"""Ménisques : contours radiaux -> surface fermée, ramenée dans le repère du modèle avec le recalage du tibia."""
import sys;sys.path.insert(0,'/tmp/men')
import numpy as np,pickle
from scipy.interpolate import PchipInterpolator as Pc
from scipy.spatial.transform import Rotation as Ro
from scipy.spatial import cKDTree
from profils import P;import rad;from recal import normales;from retablir import lisseur
R=pickle.load(open('/tmp/men/recal.pkl','rb'));M=np.load('/tmp/ep/lisse.npz')
ORD={'dm':(246,112+360),'sm':(60,300),'dl':(90,355),'sl':(180,110+360)}
NOM={'dm':('meniscus_medialis_dx','dx'),'sm':('meniscus_medialis_sn','sn'),'dl':('meniscus_lateralis_dx','dx'),'sl':('meniscus_lateralis_sn','sn')}
def monde(c,a,r,z):
    cx,cy=rad.C[c];x=cx+r*np.cos(a);y=cy+r*np.sin(a);X=600+x;Y=200+y;n=2222+z/3
    return np.stack([(X-1024)*.33,(568-Y)*.33,963-n],-1)
def retour(q,cote):
    p,o=R['tibia_'+cote];return (q-o-p[:3])@Ro.from_rotvec(p[3:]/50).as_matrix()+o
def surface(c,na=120,m=8):
    A=sorted((a if a>=ORD[c][0] else a+360) for a in P[c]);Q=np.array([[xy for xy in P[c][a%360 if a%360 in P[c] else a]] for a in A]);f=Pc(A,Q.reshape(len(A),-1))
    aa=np.linspace(A[0],A[-1],na);Q=f(aa).reshape(na,5,2)
    # adoucit les relevés le long de l'arc
    from scipy.ndimage import gaussian_filter1d;Q=gaussian_filter1d(Q,2,axis=0,mode='nearest')
    ring=[]
    for q in Q:
        t,mh,h,b,mb=q;s=np.linspace(0,1,m,endpoint=False)[:,None];cu=lambda p0,p1,p2:(1-s)*(1-2*s)*p0+4*s*(1-s)*p1+s*(2*s-1)*p2
        out=(h+b)/2+np.array([.6,0]);ring.append(np.r_[cu(t,mh,h),cu(h,out,b),cu(b,mb,t)])
    ring=np.array(ring);k=ring.shape[1];V=np.array([monde(c,np.radians(a),r[:,0],r[:,1]) for a,r in zip(aa,ring)]);v=V.reshape(-1,3);F=[]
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
