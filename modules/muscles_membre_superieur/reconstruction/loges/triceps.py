"""Triceps brachial : chefs long et latéral accolés dès le tiers supérieur du bras, réunis sur une aponévrose commune à la face postérieure ; chef médial en dessous, contre l'humérus.
Les deux chefs superficiels se partagent l'espace à mi-distance de leurs axes. L'aponévrose est la couche superficielle commune, en pointe vers le haut, prolongée par un tendon plat jusqu'à l'olécrâne."""
import numpy as np
from scipy.interpolate import PchipInterpolator as PC
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree as K
from coiffe import dehors,mailler,volume,O,sg,sc,T
S={
'longum':[((-145.5,26,-335),6,2,(.4,-.6,.7),1),((-150,33.2,-348),6.5,2.8,(.8,-.6,.2),.9),((-159.5,37.5,-368),10.5,5.8,(1,-.35,0),.2),((-166.5,37.3,-392),17,9.6,(1,-.42,0),0),((-171.3,36.8,-425),21.3,12,(1,-.48,0),0),((-177.3,37.3,-460),22,12,(1,-.48,0),0),((-183.8,36.8,-490),20,10.3,(1,-.42,0),0),((-190.7,35,-514),15.5,7.3,(1,-.3,0),0),((-197,33,-532),10.5,3.7,(1,-.15,0),.1),((-200.5,32,-545),6,1.4,(1,-.1,0),1)],
'laterale':[((-178,16.5,-355),6.5,2.4,(1,.3,0),.3),((-183,20,-376),11,6.5,(1,.4,0),0),((-190.5,26.5,-402),17.3,10.4,(1,.5,0),0),((-198,31.6,-432),21,12,(1,.52,0),0),((-205,34,-466),21.5,12,(1,.48,0),0),((-210.5,34,-498),19,10.3,(1,.42,0),0),((-213.5,32.3,-522),15,7.3,(1,.32,0),0),((-214,30.4,-541),10,3.6,(1,.2,0),.1),((-212.5,29.6,-553),5,1.4,(1,.1,0),1)],
'mediale':[((-183,17,-400),5,2,(1,0,0),.2),((-182,21,-425),12,6.5,(1,0,0),0),((-185,25,-455),18,9.5,(1,0,0),0),((-193,27.5,-490),23,10,(1,0,0),0),((-200,26,-520),23.5,8.8,(1,0,0),0),((-203.5,24.6,-540),20,6.6,(1,0,0),.05),((-206.5,24,-553),14.5,4,(1,0,0),.4),((-207.5,24.3,-560),10.5,1.6,(1,0,0),1)]}
# bords qui enveloppent l'humérus : le chef latéral en dehors, le chef médial en dedans
FLANC={'laterale':[((-202,20,-410),4,2.5,(-.3,1,0),0),((-204.8,16.6,-435),10,6.3,(-.35,1,0),0),((-208.8,16,-465),12.5,7.6,(-.35,1,0),0),((-214.8,18,-495),12,7,(-.4,1,0),0),((-221,22.5,-520),9,4.3,(-.3,1,0),0),((-221.5,25.5,-540),5.5,2.2,(0,1,0),0)],
'mediale':[((-176,18,-418),5,2.5,(.3,1,0),0),((-177,15,-435),9,4.8,(.35,1,0),0),((-179,14.3,-458),11.3,6.3,(.35,1,0),0),((-182.8,15,-487),12,6.8,(.35,1,0),0),((-186.5,17.5,-513),10.5,6,(.3,1,0),0),((-189.5,20,-535),7.5,3.8,(.1,1,0),0),((-191.5,22,-548),4.5,1.8,(0,1,0),0)]}
# aponévrose : hauteur, milieu en x, demi-largeur
APO=np.array([(-431,-191,7.5),(-445,-193.4,8.2),(-470,-198,10),(-495,-201.5,12),(-520,-205,13.5),(-540,-206.8,13),(-556,-207.8,11.6),(-575,-209.5,9)])
# face postérieure du tendon plat, au bas du bras et sur l'olécrâne : hauteur, y au milieu
FACE=np.array([(-500,45),(-520,41.5),(-535,37.3),(-546,34.2),(-556,32.7),(-564,32.5),(-575,31.9)])
SOMMET=-431          # au-dessus, l'aponévrose se ferme en arrondi : demi-largeur 7,5 mm, hauteur 9,4 mm
EP=1.7;PAS=.55
def smin(a,b,k):h=np.clip(.5+.5*(a-b)/k,0,1);return a*(1-h)+b*h-k*h*(1-h)
def construire(tube,avant,sortie):
    TB={n:tube(s) for n,s in S.items()};TF={n:tube(x) for n,x in FLANC.items()};A=[t[0] for t in(*TB.values(),*TF.values())];lo,hi=np.min([a.min(0) for a in A],0)-5,np.max([a.max(0) for a in A],0)+5;lo[2]=min(lo[2],-580)
    gr=lambda p:np.stack(np.meshgrid(*[np.arange(a,b,p) for a,b in zip(lo,hi)],indexing='ij'),-1)
    bv=[(O[b+'/v'],O[b+'/t'].astype(int)) for b in('scapula_dx','humerus_dx','ulna_dx')]
    milieu=lambda z:[PC(-APO[:,0],APO[:,i])(np.clip(-z,431,575)) for i in(1,2)]
    # carte de la face postérieure commune : relief des deux chefs en haut, tendon plat en bas, passage progressif
    p=1.;gx,gz=np.meshgrid(np.arange(lo[0],hi[0],p),np.arange(lo[2],hi[2],p),indexing='ij');H=np.full(gx.shape,-99.)
    for n in('longum','laterale'):
        t=sc([TB[n][:2]]).cast_rays(T(np.stack([gx,np.full(gx.shape,120.),gz,0*gx,0*gx-1,0*gx],-1).astype('f4')))['t_hit'].numpy();H=np.maximum(H,np.where(np.isfinite(t),120-t,-99.))
    cx,w=milieu(gz);dx=gx-cx;base=PC(-FACE[:,0],FACE[:,1])(np.clip(-gz,500,575))-.9*np.minimum((dx/np.maximum(w,6))**2,3);k=sg(-gz,492,546);k=np.where(H<-50,1.,k);H=np.where(H<-50,base,H);H=gaussian_filter(H*(1-k)+base*k,(4,4))
    def champs(q):
        L,Tl,M=[dehors(x[0],x[1],q) for x in(TB['longum'],TB['laterale'],TB['mediale'])];Tl,M=[smin(a,dehors(*TF[n][:2],q),5.) for a,n in((Tl,'laterale'),(M,'mediale'))];z=q[...,2]
        os=np.min([dehors(v,t,q) for v,t in bv],0);vo=np.min([dehors(a,b,q) for a,b in avant if ((a.max(0)>lo)&(a.min(0)<hi)).all()],0)
        h=map_coordinates(H,np.stack([(q[...,0]-lo[0])/p,(z-lo[2])/p]).reshape(2,-1),order=1,mode='nearest').reshape(z.shape);cx,w=milieu(z);s=np.abs(q[...,0]-cx)-w;s=np.where(z>SOMMET,np.hypot(q[...,0]-cx,.8*(z-SOMMET))-7.5,s);s=np.where(z<-566,np.hypot(np.maximum(s+7,0),np.maximum(-566-z,0))-7,s);y=q[...,1]
        bande=np.maximum.reduce([s,y-h,h-EP-y,.15-os])
        lim=np.where(z<SOMMET+8,y-h-.8*np.maximum(s,0),-9.);lim=np.where(s>5,-9.,lim)                                # près de l'aponévrose, la chair ne la dépasse pas
        com=np.maximum.reduce([smin(L,Tl,6*sg(-z,385,430)+.01),lim,.12-bande,.2-os,.4-vo])
        sous=np.where(s<0,y-(h-EP),-9.);com=np.maximum(com,sous)                                                   # rien derrière l'aponévrose
        c=(L-Tl)/2;f=.15+.5*np.exp(-np.maximum(-com,0)/2.)*sg(z,-545,-500)          # sillon peu profond entre les chefs
        f=f+3.2*sg(z,-421.5,-398)*np.exp(-np.maximum(-com,0)/9.)                              # les chefs se séparent juste au-dessus de l'arrondi
        lg=np.maximum.reduce([com,c+f,L-4]);lt=np.maximum.reduce([com,-c+f,Tl-4])
        md=np.maximum.reduce([M,.2-os,.4-vo,.35-lg,.35-lt,.15-bande,sous]);return np.stack([lg,lt,md,bande],-1)
    q3=gr(2.5);D=champs(q3);q=gr(PAS);R={}
    Z=np.stack([map_coordinates(D[...,i],((q-lo)/2.5).reshape(-1,3).T,order=1,mode='nearest').reshape(q.shape[:-1]) for i in range(4)],-1);m=(np.abs(Z)<3).any(-1);Z[m]=champs(q[m])
    for i,(n,k) in enumerate((('longum','musculus_triceps_brachii_caput_longum_dx'),('laterale','musculus_triceps_brachii_caput_laterale_dx'),('mediale','musculus_triceps_brachii_caput_mediale_dx'),('apo','aponeurosis_tricipitis_brachii_dx'))):
        v,t=mailler(gaussian_filter(Z[...,i],(.55 if n=='apo' else .7)/PAS),PAS,lo);print(n,'volume',round(volume(v,t),1),'faces',len(t),flush=True)
        if n=='apo':R[k+'/v'],R[k+'/t']=v,t;continue
        V,F,C,W,N,a,b,te=TB[n];j=K(C).query(v)[1];r=v-C[j];x=(r*W[j]).sum(1)/a[j];y=(r*N[j]).sum(1)/b[j]
        R[k+'/v'],R[k+'/t'],R[k+'/T'],R[k+'/p']=v,t,sg(te[j],.25,.75),np.c_[x*a.max()*1.2,y*b.max()*1.2,np.zeros(len(v))]
    sortie.update(R);return R
