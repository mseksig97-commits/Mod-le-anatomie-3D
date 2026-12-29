import numpy as np,json
from scipy import ndimage as nd
z=np.load('mailles.npz');T=lambda l:np.concatenate([z[n+'/v'] for n in l]).astype(float);h=.48828125
noms=[k[:-2] for k in z.files if k.endswith('/v')];V=T([n for n in noms if n not in('mandibula','os_hyoideum') and not n.startswith('dens')])
mm=lambda x,y,k:np.array([(x+85-255.5)*h,(y+10-255.5)*h,-38-k*h])
br,na=mm(155,0,0),None
# points cranio
f,o=z['os_frontale/v'],z['os_occipitale/v'];nz=np.concatenate([z['os_nasale_dx/v'],z['os_nasale_sn/v']])
pd,ps=z['os_parietale_dx/v'],z['os_parietale_sn/v']
from scipy.spatial import cKDTree as K
sag=pd[K(ps).query(pd)[0]<1.2];d=K(f).query(sag)[0];b=sag[d<1.5];bregma=b[b[:,2].argmax()]
nn=nz[K(f).query(nz)[0]<1.2];nasion=nn[nn[:,1].argmin()]
xm=(bregma[0]+nasion[0])/2
# trou occipital : anneau minimal, contour interieur dans le plan le plus etroit
L=np.load('LL.npy',mmap_mode='r');Tt=np.load('T.npy',mmap_mode='r')
occ=o[(abs(o[:,0]-xm)<2)];zlow=occ[occ[:,1]>-20]
ant=occ[(occ[:,1]<0)&(occ[:,1]>-35)];basion=ant[ant[:,2].argmin()]
post=occ[(occ[:,1]>basion[1]+20)];q=post[post[:,1]<basion[1]+50];opist=q[np.argmin(np.linalg.norm(q-basion,axis=1))]
gl=f[(abs(f[:,0]-nasion[0])<4)&(f[:,2]<nasion[2]+25)&(f[:,2]>nasion[2])];g=gl[gl[:,1].argmin()]
oc=T(['os_occipitale','os_parietale_dx','os_parietale_sn']);op=oc[abs(oc[:,0]-xm)<3];lon=np.linalg.norm(op-g,axis=1).max()
zy=T([n for n in noms if n.startswith(('os_zyg','os_temp'))]);zy=zy[(zy[:,1]<basion[1]-15)&(zy[:,2]<nasion[2]-15)]
vo=T(['os_parietale_dx','os_parietale_sn','os_temporale_dx','os_temporale_sn']);vo=vo[vo[:,2]>nasion[2]-8]
r=lambda a,b_:round(float(np.linalg.norm(a-b_)),1)
M={'bregma':bregma.round(1).tolist(),'nasion':nasion.round(1).tolist(),'basion':basion.round(1).tolist(),'opisthion':opist.round(1).tolist(),'glabelle':g.round(1).tolist(),'longueur_max':round(lon,1),'largeur_max_voute':round(float(np.ptp(vo[:,0])),1),'bizygomatique':round(float(np.ptp(zy[:,0])),1),'basion_bregma':r(basion,bregma),'basion_nasion':r(basion,nasion),'trou_occipital_longueur':r(basion,opist)}
mi=(basion+opist)/2;ax=(opist-basion);ax/=np.linalg.norm(ax);c=o[(abs((o-mi)@ax)<3)];n=np.cross(ax,[1,0,0]);c=c[abs((c-mi)@n)<4];M['trou_occipital_largeur']=round(float(c[c[:,0]>mi[0]][:,0].min()-c[c[:,0]<mi[0]][:,0].max()),1)
ma=z['mandibula/v'];s=ma[:,0]>xm;co=[ma[s==i][ma[s==i][:,1]>ma[s==i][:,1].min()+60] for i in(0,1)];M['bicondylien']=round(float(max(c[c[:,2]>c[:,2].max()-15][:,0].max() for c in co)-min(c[c[:,2]>c[:,2].max()-15][:,0].min() for c in co)),1)
no=T(['maxilla_dx','maxilla_sn']);w=no[abs(no[:,1]-(nasion[1]+8))<200];
print(json.dumps(M,ensure_ascii=False,indent=0));json.dump(M,open('mesures.json','w'))
