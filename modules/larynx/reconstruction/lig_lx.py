"""Ligaments et membranes du larynx, tendus entre les cartilages du sujet. usage : lig_lx.py sortie.pkl [vue]"""
import sys;sys.path[:0]=['/tmp/lx','/tmp/lg']
import numpy as np,pickle,vue
L=np.load('/tmp/lx/lisse.npz')
for k in L.files:vue.Z[k]=L[k]
LX=sorted(k[:-2] for k in L.files if k.endswith('/v'))
import lig
from lig import bande,snap,reech
from recal import monde,transf
R0=pickle.load(open('/tmp/lx/recal.pkl','rb'))['tout']
px=lambda *p:transf(monde(np.atleast_2d(np.array(p,float))),*R0)
v=lambda n:vue.os_(n)[0]
TH,CR,EP,HY='cartilago_thyreoidea','cartilago_cricoidea','cartilago_epiglottica','os_hyoideum'
AR,CO,CU,TT=('cartilago_'+x for x in('arytenoidea_','corniculata_','cuneiformis_','cartilago_'))
TT='cartilago_triticea_'
C0=np.array([-9.5,-24.])   # centre des angles ; 0 = en avant, positif = gauche du sujet
C1=np.array([-8.,-33.])   # centre de l'anneau cricoïdien
def ang(q,c=C0):return np.degrees(np.arctan2(q[:,0]-c[0],-(q[:,1]-c[1])))
def bord(n,A,haut=True,tol=.8,interne=False,zmin=-1e9,zmax=1e9,pas=2.5,c=C0):
    """point du bord supérieur (ou inférieur) de n à chaque angle"""
    q=v(n);q=q[(q[:,2]>zmin)&(q[:,2]<zmax)];a=ang(q,c);o=[]
    for t in A:
        p=q[abs(a-t)<pas]
        if not len(p):continue
        z=p[:,2] if haut else -p[:,2];p=p[z>z.max()-tol];r=np.hypot(*(p[:,:2]-c).T);o.append(p[r.argmin()] if interne else p[np.abs(r-np.median(r)).argmin()])
    return np.array(o)
def lisse(x,s=1.5):
    from scipy.ndimage import gaussian_filter1d as g
    y=g(reech(x,40),s*2,axis=0,mode='nearest');y[0],y[-1]=x[0],x[-1];return y
D={}
OB=[n for n in LX if not n.startswith(('cartilago_cunei','cartilago_corni','cartilago_tritic'))]
def aj(n,na,nb,a,b,e,via=None,ob=None,colle=True,**k):
    a,b=np.atleast_2d(a),np.atleast_2d(b)
    if colle:a,b=snap(na,a)[0],snap(nb,b)[0]
    D[n]=dict(na=na,nb=nb,A=a,B=b,via=via,e=e,obst=ob or OB,marge=.1,**k)
# --- membrane thyrohyoïdienne : bord supérieur du cartilage thyroïde -> bord supérieur, face postérieure, de l'os hyoïde
for c,s in(('dx',-1),('sn',1)):
    A=s*np.arange(14,75,4.);a=bord(TH,A,zmin=-268,zmax=-255.5);b=bord(HY,A,interne=True,tol=1.6)
    aj('membrana_thyreohyoidea_'+c,TH,HY,lisse(a,2),lisse(b,2),.8)
# ligament médian : incisure -> corps de l'os hyoïde
a=bord(TH,np.arange(-12,13,4.),zmax=-255);b=bord(HY,np.arange(-12,13,4.),interne=True,tol=1.6)
aj('ligamentum_thyreohyoideum_medianum',TH,HY,a,b,1.4)
# ligaments latéraux : corne supérieure (droite) ou angle postéro-supérieur de la lame (gauche, corne absente) -> grande corne, par le corps triticé
q=v(TH);cd=q[q[:,2].argmax()];g=q[(q[:,0]>5)];g=g[g[:,2]>g[:,2].max()-1.5];cg=g[g[:,1].argmax()]
h=v(HY);hd=h[h[:,0]<-28];hd=hd[hd[:,1].argmax()];hg=h[h[:,0]>9];hg=hg[hg[:,1].argmax()]
td,tg=v(TT+'dx').mean(0),v(TT+'sn');ti,ts=tg[tg[:,2]<tg[:,2].min()+1].mean(0),tg[tg[:,2]>tg[:,2].max()-2].mean(0)
print('corne dx',cd.round(1),'angle sn',cg.round(1),'hyoide',hd.round(1),hg.round(1),'triticea',td.round(1),ti.round(1),ts.round(1))
aj('ligamentum_thyreohyoideum_laterale_dx',TH,HY,cd,hd,1.6,via=None)
aj('ligamentum_thyreohyoideum_laterale_sn',TH,TT+'sn',cg,ti,1.6)
aj('ligamentum_thyreohyoideum_laterale_pars_superior_sn',TT+'sn',HY,ts,hg,1.4)
# --- épiglotte
e=v(EP);pt=e[e[:,2]<e[:,2].min()+.6].mean(0)
aj('ligamentum_thyreoepiglotticum',EP,TH,pt,px(188,188,150.5)[0],1.8)
b=bord(HY,np.arange(-20,21,5.),interne=True,tol=1.2);ep=[]
for x in np.linspace(b[0,0]*.9-.9,b[-1,0]*.9-.9,9):
    m=e[(abs(e[:,0]-x)<.6)&(abs(e[:,2]+247)<.7)];ep.append(m[m[:,1].argmin()])
aj('ligamentum_hyoepiglotticum',EP,HY,np.array(ep),b,1.2)
# --- étage supérieur : membrane quadrangulaire, ligaments vestibulaires
VO={'dx':(180,150,155),'sn':(195,147.5,155)};VE={'dx':(177,145,141),'sn':(198,144,141)};MI={'dx':[(177.8,157,142.5),(177,169,144),(180.5,181,149)],'sn':[(193.5,157,142.5),(190,170,144),(190.5,181,149)]}
for c,s in(('dx',-1),('sn',1)):
    ar=snap(AR+c,px(VE[c]))[0][0];co=v(CO+c);co=co[co[:,2].argmax()];x0=e[:,0].mean()
    # bord latéral de l'épiglotte
    E=[]
    for z in np.arange(-241,-261,-1.5):
        m=e[abs(e[:,2]-z)<.5];E.append(m[(m[:,0]*s).argmax()])
    E=np.array(E)
    va=px((184.5 if c=='dx' else 191.5,186,154))[0];va=snap(TH,va)[0]
    # bord postérieur : sommet du corniculé, puis bord antérieur de l'aryténoïde jusqu'au-dessus du processus vocal
    ay=v(AR+c);B=[co]
    for z in np.linspace(-259.5,ar[2]+1,6):
        m=ay[abs(ay[:,2]-z)<.5];B.append(m[m[:,1].argmin()])
    B=np.array(B+[ar])
    D['membrana_quadrangularis_'+c]=dict(na=EP,nb=AR+c,A=lisse(E),B=lisse(B),via=None,e=.6,obst=[EP,TH,AR+c,CR],marge=.05)
    aj('ligamentum_vestibulare_'+c,AR+c,TH,ar,va,1.6,via=[px(*MI[c])[[0]],px(*MI[c])[[1]]],w=1)if 0 else None
    D['ligamentum_vestibulare_'+c]=dict(na=AR+c,nb=TH,A=ar[None],B=va[None],via=[px(p) for p in MI[c]],e=1.6,fixe=True,obst=OB,marge=.1)
    # --- étage inférieur : ligament vocal puis cône élastique
    vo=snap(AR+c,px(VO[c]))[0][0];ac=snap(TH,px((185.5 if c=='dx' else 191.8,188 if c=='dx' else 186,161)))[0][0]
    D['ligamentum_vocale_'+c]=dict(na=AR+c,nb=TH,A=vo[None],B=ac[None],via=None,e=1.8,obst=OB,marge=.1)
    # bord supérieur du cricoïde, de l'avant jusqu'à l'articulation
    A=s*np.arange(24,122,6.);a=bord(CR,A,interne=True,tol=.8,c=C1);j=len(a)
    hautv=np.stack([ac+(vo-ac)*t for t in np.linspace(.03,1,j)])
    D['conus_elasticus_'+c]=dict(na=CR,nb=AR+c,A=lisse(a,2),B=hautv-np.array([0,0,.9]),via=None,e=.8,obst=OB,marge=.05)
    # --- articulations
    q=v(TH);q=q[(q[:,0]<-15) if c=='dx' else (q[:,0]>0)];ci=q[q[:,2].argmin()]+np.array([0,0,1.2]);ci=snap(TH,ci+np.array([0,1.,0]))[0]
    cr=snap(CR,ci+np.array([-s*4.,6.,.5]))[0]
    D['ligamentum_ceratocricoideum_'+c]=dict(na=TH,nb=CR,A=np.atleast_2d(ci),B=np.atleast_2d(cr),via=None,e=1.2,obst=OB,marge=.1)
    y=v(AR+c);m=y[y[:,2]<y[:,2].min()+3.5];md=m[((m[:,1])*1.-s*m[:,0]*.8).argmax()]
    q=v(CR);q=q[(q[:,2]>q[:,2].max()-5)&(q[:,1]>-29)];cc=q[np.linalg.norm(q-(md+np.array([-s*2.,2.5,-4])),axis=1).argmin()]
    D['ligamentum_cricoarytenoideum_'+c]=dict(na=CR,nb=AR+c,A=cc[None],B=md[None],via=None,e=1.2,obst=OB,marge=.1)
A=np.arange(-22,23,5.5);aj('ligamentum_cricothyreoideum_medianum',CR,TH,bord(CR,A,tol=.6,c=C1),bord(TH,A*.75,haut=False,tol=.6,zmin=-282,c=C1),1.5)
# trace du cône élastique relevée sur les coupes : bord médial du muscle thyroaryténoïdien (x, y) par coupe k
TR={'dx':{162:[(185.5,185),(185.3,170),(185,158),(181,148),(177,142),(173,138)],167:[(185,180),(185.5,165),(183,153),(177,145),(174,141)],172:[(185,179),(184,165),(181,155),(175,146),(172,140)],178:[(185,178),(180,168),(175.5,160),(172.5,153)],184:[(184,178),(178,168),(172,158),(168,151)],192:[(181,172),(172,163),(168,157)]},
'sn':{162:[(192.3,184),(192.5,172),(189.5,156),(192,145),(198,138)],167:[(192,180),(191,165),(191.5,155),(195,145),(198,140)],172:[(193,177),(194,165),(195,153),(198,144),(201,139)],178:[(194.5,175),(197.5,165),(200,155),(202,145)],184:[(195,177),(199,167),(202,158),(203.5,152)],192:[(197,171),(204,163),(205,157)]}}
from scipy.spatial.transform import Rotation as Ro
def inv(q):
    p,o=R0;w=(q-o-p[:3])@Ro.from_rotvec(p[3:]/40).as_matrix()+o;return np.stack([w[:,0]/.33+164,108-w[:,1]/.33,(-227-w[:,2])*3],1)
def surtrace(c,q):
    K=sorted(TR[c]);G=np.array([np.c_[reech(np.c_[np.array(TR[c][k],float),np.zeros(len(TR[c][k]))],60)[:,:2],np.full(60,k)] for k in K]);w=inv(q);o=[]
    for x in w:
        k=np.clip(x[2],K[0],K[-1]);i=min(np.searchsorted(K,k,side='right')-1,len(K)-2);f=(k-K[i])/(K[i+1]-K[i]);l=G[i]*(1-f)+G[i+1]*f;j=np.hypot(*(l[:,:2]-x[:2]).T).argmin();o.append([l[j,0],l[j,1],x[2]])
    return px(*np.array(o)) if 0 else transf(monde(np.array(o)),*R0)
for c in('dx','sn'):
    d=D['conus_elasticus_'+c];a,b=reech(d['A'],24),reech(d['B'],24);d['via']=[lisse(surtrace(c,a+(b-a)*f),3) for f in(.15,.3,.45,.6,.75,.9)];d['fixe']=True
W=dict(ligamentum_thyreohyoideum_laterale_dx=2,ligamentum_thyreohyoideum_laterale_sn=2,ligamentum_thyreohyoideum_laterale_pars_superior_sn=1.6,ligamentum_thyreoepiglotticum=2.6,ligamentum_vestibulare=2.2,ligamentum_vocale=2.2,ligamentum_ceratocricoideum=3,ligamentum_cricoarytenoideum=3)
for n,d in D.items():
    if len(d['A'])==1:
        w=next(W[k] for k in W if n.startswith(k));ax=(d['B'].mean(0)-d['A'].mean(0));ax/=np.linalg.norm(ax)
        d['A']=lig.largeur(d['na'],d['A'][0],ax,w);d['B']=lig.largeur(d['nb'],d['B'][0],ax,w)
    if d['via']:d['via']=[x if len(x)>1 else lig.largeur_libre(x[0],(lambda t:t/np.linalg.norm(t))(d['B'].mean(0)-d['A'].mean(0)),d['A'],2.) for x in d['via']]
if __name__=='__main__':
    lig.NOMS[:]=OB
    for n in set(OB):lig.surf(n)
    R=lig.faire(D);pickle.dump(R,open(sys.argv[1],'wb'))
    if len(sys.argv)>2:
        from vue import rendre,planche
        C=[(.35,.75,.95),(.98,.55,.45),(.55,.88,.45),(.85,.55,.95),(.98,.80,.25)]
        S=list(R);P=[vue.os_(n) for n in LX]+[(R[k]['v'],R[k]['t']) for k in S];col=[(.86,.84,.78)]*len(LX)+[C[i%5] for i in range(len(S))]
        lo,hi=[-42,-65,-298],[24,-18,-226];I=[rendre(P,q,lo,hi,.11,None,10,col) for q in'ALP']
        # demi-larynx gauche vu de l'intérieur
        K=[i for i,n in enumerate(LX+S) if not n.endswith('_dx') and n not in(TH,CR,HY,EP)];Q=[P[i] for i in K];qc=[col[i] for i in K]
        def coupe(n,x0=-8.6):
            a,t=vue.os_(n);return a,t[(a[t][:,:,0]>x0).all(1)]
        Q+=[coupe(n) for n in(TH,CR,HY,EP)];qc+=[(.86,.84,.78)]*4;I.append(rendre(Q,'R',[-9.5,-65,-298],hi,.11,None,10,qc))
        planche(I,sys.argv[2],2)
