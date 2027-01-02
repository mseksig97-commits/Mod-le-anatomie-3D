"""Dimensions des cartilages dans le modèle (mm)."""
import sys;sys.path[:0]=['/tmp/lx','/tmp/lg']
import numpy as np,pickle
from recal import monde,transf
L=np.load(sys.argv[1] if len(sys.argv)>1 else '/tmp/lx/lisse.npz');v=lambda n:L[n+'/v'].astype(float);R0=pickle.load(open('/tmp/lx/recal.pkl','rb'))['tout'];px=lambda *p:transf(monde(np.array([p],float)),*R0)[0]
T=v('cartilago_thyreoidea');C=v('cartilago_cricoidea');E=v('cartilago_epiglottica');o={}
m=T[:,0].mean()
for c,s in(('dx',T[:,0]<-9),('sn',T[:,0]>-5)):
    q=T[s];h=[]
    for y in np.arange(-48,-34,1.):
        w=q[abs(q[:,1]-y)<.5];h.append(np.ptp(w[:,2]))
    o['hauteur lame '+c]=(round(float(np.median(h)),1),[round(float(x),1) for x in(min(h),max(h))])
    p=q[(q[:,2]<-266)&(q[:,2]>-274)];a=p[p[:,1].argmin()];b=p[p[:,1].argmax()];o['largeur lame '+c]=round(float(np.linalg.norm((b-a)[:2])),1)
an=[]
from numpy.linalg import svd
D=[]
for s in(T[:,0]<-11,T[:,0]>-5):
    w=T[s&(T[:,2]<-266)&(T[:,2]>-274)&(T[:,1]<-33)&(T[:,1]>-50)];d=svd(w[:,:2]-w[:,:2].mean(0),full_matrices=False)[2][0];D.append(d*np.sign(d[1]))
o['angle lames']=round(float(np.degrees(np.arccos(D[0]@D[1]))),1)
f=T[(abs(T[:,0]+8.5)<1.5)&(T[:,1]<-40)];ac=px(188,188,161);o['hauteur mediane (incisure-bord inf)']=round(float(np.ptp(f[:,2])),1);o['commissure ant - bord inf']=round(float(ac[2]-f[:,2].min()),1)
o['longueur AP larynx (proeminence - cricoide post)']=round(float(C[:,1].max()-T[:,1].min()),1)
l=C[(C[:,1]>-30)&(abs(C[:,0]+8)<4)];o['hauteur lame cricoide']=round(float(np.ptp(l[:,2])),1);r=C[(C[:,1]<-42)&(abs(C[:,0]+8)<3)];o['hauteur arc cricoide']=round(float(np.ptp(r[:,2])),1);o['cricoide largeur, AP']=(round(float(np.ptp(C[:,0])),1),round(float(np.ptp(C[:,1])),1))
for c in('dx','sn'):A=v('cartilago_arytenoidea_'+c);o['arytenoide h '+c]=round(float(np.ptp(A[:,2])),1)
u=E-E.mean(0);d=svd(u[::20],full_matrices=False)[2];pr=u@d.T;o['epiglotte long, larg']=(round(float(np.ptp(pr[:,0])),1),round(float(np.ptp(E[:,0])),1));o['epaisseur epiglotte approx']=round(756/ (np.ptp(pr[:,0])*np.ptp(E[:,0])*.7),1)
H=v('os_hyoideum');o['hyoide largeur, AP']=(round(float(np.ptp(H[:,0])),1),round(float(np.ptp(H[:,1])),1))
for k,x in o.items():print(k,x)
