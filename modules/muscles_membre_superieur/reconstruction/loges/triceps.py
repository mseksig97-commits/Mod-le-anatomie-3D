"""Triceps brachial : chefs long et latéral accolés dès le tiers supérieur du bras, réunis sur une aponévrose commune à la face postérieure ; chef médial en dessous, contre l'humérus.
Les deux chefs superficiels se partagent l'espace à mi-distance de leurs axes. L'aponévrose est la couche superficielle commune, en pointe vers le haut, prolongée par un tendon plat jusqu'à l'olécrâne."""
import numpy as np
from scipy.interpolate import PchipInterpolator as PC
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree as K
from coiffe import dehors,mailler,volume,O,sg,sc,T
S={
'longum':[((-145.5,26,-335),6,2,(.4,-.6,.7),1),((-150,33.2,-348),6.5,2.8,(.8,-.6,.2),.9),((-159.5,38,-368),10.5,5.8,(1,-.35,0),.2),((-167,38.5,-392),16.5,10.2,(1,-.38,0),0),((-172.5,39,-425),20,12.8,(1,-.4,0),0),((-179,39.8,-460),20.5,12.8,(1,-.4,0),0),((-185.5,39,-490),18.5,11,(1,-.35,0),0),((-192,36.7,-514),14.5,7.6,(1,-.25,0),0),((-197.5,33.8,-532),10,3.8,(1,-.15,0),.1),((-200.5,32,-545),6,1.4,(1,-.1,0),1)],
'laterale':[((-178,16.5,-355),6.5,2.4,(1,.3,0),.3),((-183,20,-376),11,6.5,(1,.4,0),0),((-190,27.3,-402),16.5,10.8,(1,.48,0),0),((-197,33.2,-432),19.5,12.8,(1,.45,0),0),((-204,36,-466),20,13,(1,.4,0),0),((-209.5,36,-498),17.5,11,(1,.35,0),0),((-212.5,33.8,-522),14,7.6,(1,.25,0),0),((-213.5,31,-541),9.5,3.6,(1,.15,0),.1),((-212.5,29.6,-553),5,1.4,(1,.1,0),1)],
'mediale':[((-183,17,-400),5,2,(1,0,0),.2),((-182,21,-425),12,6.5,(1,0,0),0),((-185,25,-455),18,9.5,(1,0,0),0),((-193,27.5,-490),23,10,(1,0,0),0),((-200,26,-520),23.5,8.8,(1,0,0),0),((-203.5,24.6,-540),20,6.6,(1,0,0),.05),((-206.5,24,-553),14.5,4,(1,0,0),.4),((-207.5,24.3,-560),10.5,1.6,(1,0,0),1)]}
# aponévrose : hauteur, milieu en x, demi-largeur
APO=np.array([(-428,-188,.6),(-445,-191.5,4),(-470,-197,8.5),(-495,-201.5,12),(-520,-205,13.5),(-540,-206.8,13),(-556,-207.8,11.6),(-575,-209.5,9)])
# face postérieure du tendon plat, au bas du bras et sur l'olécrâne : hauteur, y au milieu
FACE=np.array([(-500,45),(-520,41.5),(-535,37.3),(-546,34.2),(-556,32.7),(-564,32.5),(-575,31.9)])
EP=1.7;PAS=.7
def smin(a,b,k):h=np.clip(.5+.5*(a-b)/k,0,1);return a*(1-h)+b*h-k*h*(1-h)
def construire(tube,avant,sortie):
    TB={n:tube(s) for n,s in S.items()};A=[t[0] for t in TB.values()];lo,hi=np.min([a.min(0) for a in A],0)-5,np.max([a.max(0) for a in A],0)+5;lo[2]=min(lo[2],-580)
    gr=lambda p:np.stack(np.meshgrid(*[np.arange(a,b,p) for a,b in zip(lo,hi)],indexing='ij'),-1)
    bv=[(O[b+'/v'],O[b+'/t'].astype(int)) for b in('scapula_dx','humerus_dx','ulna_dx')]
    milieu=lambda z:[PC(-APO[:,0],APO[:,i])(np.clip(-z,428,575)) for i in(1,2)]
    # carte de la face postérieure commune : relief des deux chefs en haut, tendon plat en bas, passage progressif
    p=1.;gx,gz=np.meshgrid(np.arange(lo[0],hi[0],p),np.arange(lo[2],hi[2],p),indexing='ij');H=np.full(gx.shape,-99.)
    for n in('longum','laterale'):
        t=sc([TB[n][:2]]).cast_rays(T(np.stack([gx,np.full(gx.shape,120.),gz,0*gx,0*gx-1,0*gx],-1).astype('f4')))['t_hit'].numpy();H=np.maximum(H,np.where(np.isfinite(t),120-t,-99.))
    cx,w=milieu(gz);dx=gx-cx;base=PC(-FACE[:,0],FACE[:,1])(np.clip(-gz,500,575))-.9*np.minimum((dx/np.maximum(w,6))**2,3);k=sg(-gz,492,546);k=np.where(H<-50,1.,k);H=np.where(H<-50,base,H);H=gaussian_filter(H*(1-k)+base*k,(4,4))
    def champs(q):
        L,Tl,M=[dehors(x[0],x[1],q) for x in(TB['longum'],TB['laterale'],TB['mediale'])];z=q[...,2]
        os=np.min([dehors(v,t,q) for v,t in bv],0);vo=np.min([dehors(a,b,q) for a,b in avant if ((a.max(0)>lo)&(a.min(0)<hi)).all()],0)
        h=map_coordinates(H,np.stack([(q[...,0]-lo[0])/p,(z-lo[2])/p]).reshape(2,-1),order=1,mode='nearest').reshape(z.shape);cx,w=milieu(z);s=np.abs(q[...,0]-cx)-w;s=np.where(z>-428,np.maximum(s,z+428),s);s=np.where(z<-566,np.hypot(np.maximum(s+7,0),np.maximum(-566-z,0))-7,s);y=q[...,1]
        bande=np.maximum.reduce([s,y-h,h-EP-y,.15-os])
        lim=np.where(z<-428,y-h-.8*np.maximum(s,0),-9.);lim=np.where(s>5,-9.,lim)                                # près de l'aponévrose, la chair ne la dépasse pas
        com=np.maximum.reduce([smin(L,Tl,6*sg(-z,385,430)+.01),lim,.12-bande,.2-os,.4-vo])
        sous=np.where(s<0,y-(h-EP),-9.);com=np.maximum(com,sous)                                                   # rien derrière l'aponévrose
        c=(L-Tl)/2;f=.15+.5*np.exp(-np.maximum(-com,0)/2.)*sg(z,-545,-500)          # sillon peu profond entre les chefs
        lg=np.maximum.reduce([com,c+f,L-4]);lt=np.maximum.reduce([com,-c+f,Tl-4])
        md=np.maximum.reduce([M,.2-os,.4-vo,.35-lg,.35-lt,.15-bande,sous]);return np.stack([lg,lt,md,bande],-1)
    q3=gr(2.5);D=champs(q3);q=gr(PAS);R={}
    Z=np.stack([map_coordinates(D[...,i],((q-lo)/2.5).reshape(-1,3).T,order=1,mode='nearest').reshape(q.shape[:-1]) for i in range(4)],-1);m=(np.abs(Z)<3).any(-1);Z[m]=champs(q[m])
    for i,(n,k) in enumerate((('longum','musculus_triceps_brachii_caput_longum_dx'),('laterale','musculus_triceps_brachii_caput_laterale_dx'),('mediale','musculus_triceps_brachii_caput_mediale_dx'),('apo','aponeurosis_tricipitis_brachii_dx'))):
        v,t=mailler(gaussian_filter(Z[...,i],(.45 if n=='apo' else .7)/PAS),PAS,lo);print(n,'volume',round(volume(v,t),1),'faces',len(t),flush=True)
        if n=='apo':R[k+'/v'],R[k+'/t']=v,t;continue
        V,F,C,W,N,a,b,te=TB[n];j=K(C).query(v)[1];r=v-C[j];x=(r*W[j]).sum(1)/a[j];y=(r*N[j]).sum(1)/b[j]
        R[k+'/v'],R[k+'/t'],R[k+'/T'],R[k+'/p']=v,t,sg(te[j],.25,.75),np.c_[x*a.max()*1.2,y*b.max()*1.2,np.zeros(len(v))]
    sortie.update(R);return R
