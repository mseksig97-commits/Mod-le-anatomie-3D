import numpy as np,sys
from scipy import ndimage as nd
from skimage.segmentation import watershed
V=np.load('iso2.npy').astype(np.float32);Z,Y,X=V.shape
G=nd.gaussian_filter(V,.6)
# --- masque osseux
os_=G>230
fz,fy,fx=slice(180,335),slice(15,152),slice(70,255)
f=G[fz,fy,fx];th=f-nd.grey_opening(f,size=(7,7,7));os_[fz,fy,fx]|=(f>115)&(th>75)
os_&=np.ones_like(os_)
l,k=nd.label(os_,np.ones((3,3,3)));t=np.bincount(l.ravel());t[0]=0;os_=t[l]>60;del l
PR={n:np.load(f'{n}_prof.npy') for n in('s_dx','s_sn','s_av','s_ar')}
def dx(p):return [(PR['s_dx'][z,y],y,z) for y,z in p]
def sn(p):return [(PR['s_sn'][z,y],y,z) for y,z in p]
def ar(p):return [(x,PR['s_ar'][z,x],z) for x,z in p]
def sph(p):   # azimut, elevation -> premiere rencontre depuis l'exterieur
    o=[]
    for a,e in p:
        a,e=np.radians((a,e));d=np.array([np.sin(a)*np.cos(e),-np.cos(a)*np.cos(e),-np.sin(e)]);r=np.arange(230,60,-.5);q=np.array([155,225,153.6])+r[:,None]*d;i=np.round(q[:,::-1]).astype(int)
        ok=((i>=0)&(i<V.shape)).all(1);v=np.zeros(len(r),bool);v[ok]=os_[tuple(i[ok].T)];o.append(tuple(q[v.argmax()]))
    return o
C0=np.array([155,215,165.])
def rad(p,dehors=5,dedans=26):  # coupe perpendiculaire a la voute
    p=np.array(p,float);u=p-C0;u/=np.linalg.norm(u,axis=1)[:,None];return p+u*dehors,p-u*dedans
B=np.zeros(V.shape,bool);prov={}
def pol(p,n):
    p=np.array(p,float);s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];q=np.linspace(0,s[-1],n);return np.stack([np.interp(q,s,p[:,i]) for i in range(3)],1)
def coupe(nom,a,b,stat):
    a,b=np.array(a,float),np.array(b,float);L=max(np.linalg.norm(np.diff(a,axis=0),axis=1).sum(),np.linalg.norm(np.diff(b,axis=0),axis=1).sum());n=int(L*2.5)+2;A,D=pol(a,n),pol(b,n);m=int(np.linalg.norm(A-D,axis=1).max()*2.5)+2
    w=np.linspace(0,1,m)[:,None,None];P=(A*(1-w)+D*w).reshape(-1,3);i=np.round(P[:,::-1]).astype(int);ok=((i>=0)&(i<V.shape)).all(1);B[tuple(i[ok].T)]=True;prov[nom]=stat
def rideau(nom,ligne,z0,z1,stat):  # polyligne axiale (x,y) tiree en z
    coupe(nom,[(x,y,z0) for x,y in ligne],[(x,y,z1) for x,y in ligne],stat)
# --- voute
breg=(10,64.6)
cor_d=[(-55,3),(-55,10),(-53,25),(-53,40),(-51,41),(-40,49.6),(-32,60),(-18,61),breg];cor_g=[breg,(19.4,63),(37,58.6),(43.5,50.7),(48.7,46),(54,28),(57,15),(60,3)]
coupe('coronale_dx',*rad(sph(cor_d)),'visible');coupe('coronale_sn',*rad(sph(cor_g)),'partiel')
top=[(645,350),(660,480),(655,540),(620,550),(640,610),(650,680),(630,770),(600,850),(605,920),(580,1000),(580,1060)]
def tp(p):
    o=[]
    for x,y in p:
        u,v=x-600,-(y-600);r=np.hypot(u,v)/10;a=np.degrees(np.arctan2(u,v));o.append((a,90-r))
    return o
sag=sph(tp(top))+ar([(154,75),(155,91)]);coupe('sagittale',*rad(sag),'partiel')
lam_d=ar([(155,91),(142,107),(125,125),(100,140),(90,147),(72,155),(55,168),(48,185)])+dx([(300,207),(292,218),(288,222)])
lam_g=ar([(155,91),(172,110),(185,125),(205,142),(212,155),(227,172),(236,185),(246,197),(260,207)])+sn([(318,218),(308,222)])
coupe('lambdoide_dx',*rad(lam_d),'partiel');coupe('lambdoide_sn',*rad(lam_g),'partiel')
sqo_d=dx([(143,153),(160,153),(175,157),(190,162),(205,167),(220,175),(235,188),(250,203),(265,213),(280,220),(288,222)])
sqi_d=dx([(145,190),(160,187),(175,185),(190,185),(205,187),(220,192),(235,200),(250,212),(265,218),(280,223),(288,224)])
sqo_g=sn([(147,168),(160,162),(175,160),(190,163),(205,167),(220,173),(235,183),(250,198),(265,209),(280,216),(300,222),(308,222)])
sqi_g=sn([(147,190),(160,191),(175,190),(190,188),(205,190),(220,190),(235,196),(250,207),(265,214),(280,219),(300,223),(308,224)])
def biseau(o,i,s,p=14):
    o=np.array(o,float);i=np.array(i,float);o[:,0]-=s*4;i[:,0]+=s*p;return o,i
coupe('squameuse_dx',*biseau(sqo_d,sqi_d,1),'partiel');coupe('squameuse_sn',*biseau(sqo_g,sqi_g,-1),'partiel')
# sphenoide lateral
coupe('sphenosquameuse_dx',*[[(x+k,y,z) for x,y,z in dx([(143,153),(150,162),(153,185),(155,210),(158,235),(160,250)])] for k in(-5,22)],'extrapole')
coupe('sphenosquameuse_sn',*[[(x-k,y,z) for x,y,z in sn([(147,167),(154,175),(158,190),(161,212),(164,235),(166,250)])] for k in(-5,22)],'extrapole')
rideau('sphenosquameuse_base_dx',[(46,160),(64,162),(80,172),(92,190),(97,196)],240,285,'extrapole');rideau('sphenosquameuse_base_sn',[(270,166),(252,167),(236,176),(222,193),(217,199)],240,285,'extrapole')
rideau('sphenopetreuse_dx',[(97,196),(110,186),(133,170),(138,176)],238,285,'visible');rideau('sphenopetreuse_sn',[(217,199),(205,188),(183,172),(177,177)],238,285,'visible')
po=[(136,168),(135,195),(130,215),(118,226),(104,232),(88,240)];pb=[(130,164),(124,190),(107,211),(101,226),(94,236),(84,244)]
pg=[(179,168),(180,195),(185,215),(196,227),(211,234),(228,242)];pf=[(185,164),(191,190),(208,212),(214,228),(222,238),(232,246)]
for s,u,w in(('dx',po,pb),('sn',pg,pf)):
    rideau('petrooccipitale_'+s,u,232,262,'visible');coupe('petrooccipitale_bas_'+s,[(x,y,262) for x,y in u],[(x,y,279) for x,y in w],'visible')
rideau('apex_dx',[(138,176),(147,186)],205,255,'extrapole');rideau('apex_sn',[(177,177),(170,186)],205,255,'extrapole')
omd=[(88,240,278),(76,248,285),(64,262,280),(48,276,262),*dx([(284,240),(288,222)])];omg=[(228,242,278),(240,250,285),(252,266,280),(266,284,262),*sn([(301,245),(308,222)])]
coupe('occipitomastoidienne_dx',*rad(omd,12,22),'partiel');coupe('occipitomastoidienne_sn',*rad(omg,12,22),'partiel')
coupe('spheno_occipitale',[(125,204,252),(192,204,252)],[(125,174,282),(192,174,282)],'convention')
# frontal / sphenoide
coupe('sphenofrontale_dx',[(30,143,152),(38,136,161),(46,124,178),(52,112,190),(62,104,196),(82,104,197)],[(62,150,152),(68,146,161),(74,138,178),(78,132,190),(84,130,194),(100,128,194)],'partiel')
coupe('sphenofrontale_sn',[(284,147,167),(278,140,172),(268,126,184),(262,114,196),(252,106,200),(236,108,201)],[(252,152,167),(248,148,172),(242,140,184),(238,134,196),(232,132,198),(216,130,198)],'partiel')
rideau('spheno_front_orbite_dx',[(80,104),(92,117),(104,124),(118,128),(136,127)],176,214,'extrapole');rideau('spheno_front_orbite_sn',[(236,108),(224,120),(212,126),(202,129),(190,128)],176,214,'extrapole')
rideau('sphenoethmoidale',[(120,127),(150,125),(175,125),(205,128)],196,262,'visible')
coupe('frontoethmoidale',[(130,48,206),(130,128,207)],[(196,48,206),(196,128,207)],'extrapole')
# face
coupe('frontozygomatique_dx',[(48,55,201),(48,102,201)],[(82,55,201),(82,102,201)],'extrapole');coupe('frontozygomatique_sn',[(275,55,203),(275,104,203)],[(238,55,214),(238,104,212)],'visible')
rideau('sphenozygomatique_dx',[(70,102),(90,97)],199,222,'partiel');coupe('sphenozygomatique_dx2',[(68,103,222),(74,112,240),(78,116,256)],[(92,97,222),(94,99,240),(98,102,256)],'partiel')
rideau('sphenozygomatique_sn',[(252,106),(234,100)],207,222,'partiel');coupe('sphenozygomatique_sn2',[(252,107,222),(246,116,240),(243,120,256)],[(232,101,222),(229,104,240),(226,107,256)],'partiel')
coupe('zygomaticomaxillaire_dx',[(110,40,246),(108,40,256),(100,42,270),(91,48,298)],[(84,102,246),(82,102,256),(79,102,270),(77,104,298)],'extrapole')
coupe('zygomaticomaxillaire_sn',[(212,40,246),(214,40,256),(224,42,270),(236,50,298)],[(238,104,246),(240,104,256),(243,104,270),(246,106,298)],'extrapole')
coupe('zygomaticotemporale_dx',[(20,127,246),(20,143,278)],[(62,127,246),(62,143,278)],'extrapole');coupe('zygomaticotemporale_sn',[(292,137,246),(292,153,278)],[(252,137,246),(252,153,278)],'extrapole')
coupe('frontonasale',[(134,28,207),(196,28,207)],[(134,62,207),(196,62,207)],'extrapole')
coupe('nasomaxillaire_dx',[(153,20,205),(149,20,221),(144,14,242)],[(156,52,205),(154,54,221),(152,54,242)],'extrapole');coupe('nasomaxillaire_sn',[(177,20,205),(181,20,221),(187,14,242)],[(173,52,205),(176,54,221),(178,54,242)],'extrapole')
coupe('internasale',[(163,18,205),(166,12,242)],[(164,60,205),(166,60,242)],'extrapole')
for s,(x0,x1) in(('dx',(130,145)),('sn',(182,198))):
    coupe(f'lacrymomaxillaire_{s}',[(x0,59,208),(x0,59,250)],[(x1,59,208),(x1,59,250)],'extrapole');coupe(f'lacrymoethmoidale_{s}',[(x0,72,208),(x0,72,250)],[(x1,72,208),(x1,72,250)],'extrapole');coupe(f'lacrymo_bas_{s}',[(x0,57,249),(x0,74,249)],[(x1+3,57,249),(x1+3,74,249)],'extrapole')
coupe('ethmoidomaxillaire_dx',[(118,72,247),(126,126,240)],[(145,72,247),(146,126,247)],'extrapole');coupe('ethmoidomaxillaire_sn',[(212,72,247),(208,126,236)],[(180,72,247),(180,126,247)],'extrapole')
coupe('intermaxillaire',[(163,28,292),(158,136,296)],[(161,28,338),(158,136,338)],'partiel')
rideau('palatomaxillaire',[(128,113),(192,113)],290,316,'extrapole')
rideau('palatomaxillaire_dx',[(112,133),(128,130),(130,117),(141,117)],246,334,'extrapole');rideau('palatomaxillaire_sn',[(212,133),(196,130),(194,117),(181,117)],246,334,'extrapole')
rideau('pterygopalatine_dx',[(112,134),(141,137)],246,334,'extrapole');rideau('pterygopalatine_sn',[(212,134),(181,137)],246,334,'extrapole')
coupe('vomer_palais',[(150,40,297),(150,136,297)],[(170,40,297),(170,136,297)],'extrapole')
coupe('vomer_ethmoide',[(152,45,290),(152,140,240)],[(176,45,290),(176,140,240)],'extrapole')
coupe('vomer_sphenoide',[(148,140,238),(148,152,262),(148,158,276)],[(178,140,238),(178,152,262),(178,158,276)],'extrapole')
np.save('B.npy',B)
Bd=nd.binary_dilation(B,np.ones((3,3,3)))
# --- germes (x,y,z)
S={1:('os_frontale',[(155,40,120),(100,45,150),(210,45,150),(110,70,182),(215,75,182),(70,90,170),(250,95,175),(164,38,195),(140,60,200),(188,65,200)]),
2:('os_parietale_dx',[(60,220,80),(30,240,130),(100,250,40),(60,320,100)]),3:('os_parietale_sn',[(250,220,80),(285,240,130),(215,250,40),(250,320,100)]),
4:('os_occipitale',[(155,390,200),(155,300,300),(100,330,270),(210,330,270),(150,205,275),(112,232,285),(195,235,288)]),
5:('os_sphenoidale',[(100,130,235),(222,130,235),(155,185,245),(120,140,206),(200,142,206),(118,160,256),(190,160,256),(60,145,215),(258,150,220),(125,148,285),(190,150,285),(155,130,225)]),
6:('os_temporale_dx',[(25,200,220),(30,240,270),(100,215,250),(45,180,255),(30,160,262)]),7:('os_temporale_sn',[(285,205,220),(280,245,270),(215,215,250),(265,185,255),(285,170,262)]),
8:('os_ethmoidale',[(137,100,225),(190,100,225),(160,85,215),(150,95,230),(181,88,222),(160,75,200)]),
9:('maxilla_dx',[(125,60,285),(115,75,325),(145,40,312),(140,42,240),(110,120,300),(145,80,303),(120,85,250)]),10:('maxilla_sn',[(200,60,285),(208,75,325),(180,40,312),(190,45,240),(212,120,300),(178,80,303),(205,85,250)]),
11:('os_zygomaticum_dx',[(65,80,225),(75,75,265),(45,110,258)]),12:('os_zygomaticum_sn',[(258,85,225),(250,80,265),(275,120,258)]),
13:('os_palatinum_dx',[(135,125,280),(145,122,303)]),14:('os_palatinum_sn',[(188,125,280),(175,122,303)]),
15:('os_nasale_dx',[(158,32,220),(157,28,232)]),16:('os_nasale_sn',[(172,32,220),(174,28,232)]),
17:('os_lacrimale_dx',[(137,65,230)]),18:('os_lacrimale_sn',[(190,65,230)]),
19:('vomer',[(160,120,280),(161,145,262),(158,90,290)])}
M=np.zeros(V.shape,np.int32);ar_=np.argwhere(os_&~Bd)
for n,(o,P) in S.items():
    for x,y,z in P:
        a,b,c=slice(max(z-7,0),z+8),slice(max(y-7,0),y+8),slice(max(x-7,0),x+8);w=np.argwhere((os_&~Bd)[a,b,c]) if 0 else np.argwhere(os_[a,b,c]&~Bd[a,b,c])
        if not len(w):print('germe vide',o,(x,y,z));continue
        q=w[np.linalg.norm(w-[z-a.start,y-b.start,x-c.start],axis=1).argmin()]+[a.start,b.start,c.start];M[tuple(q)]=n
# articulations : partage par l'interligne (ligne de partage des eaux sur la densite), quatre groupes
HC={30:[(50,190,272),(42,182,278),(58,195,275),(260,196,274),(270,192,275),(250,202,275),(50,170,340),(250,172,345),(155,45,410),(65,185,290),(255,195,290)],
31:[(155,215,330),(112,232,328),(195,240,328),(155,215,380),(155,260,350),(110,225,345),(200,225,345),(155,212,312),(105,200,325),(118,205,315),(192,205,315),(130,206,312),(180,206,312),(105,240,318),(205,235,320)],32:[(155,132,430)]}
OC=[(118,225,300),(192,225,300),(130,220,300),(180,220,300),(105,235,300),(205,240,300),(118,240,310),(192,240,310)];TE=[(45,162,268),(60,165,267),(260,180,268),(250,180,268),(270,172,272)]
S[4][1].extend(OC);S[6][1].extend(TE[:2]);S[7][1].extend(TE[2:])
def pose(D,n,P,r=7):
    for x,y,z in P:
        s=[slice(max(c-r,0),c+r+1) for c in(z,y,x)];w=np.argwhere(os_[tuple(s)]&~Bd[tuple(s)])
        if not len(w):print('germe vide',n,(x,y,z));continue
        o=np.array([q.start for q in s]);D[tuple(w[np.linalg.norm(w+o-[z,y,x],axis=1).argmin()]+o)]=n
pose(M,4,OC);pose(M,6,TE[:2]);pose(M,7,TE[2:])
g0=slice(236,Z);K=np.zeros(V.shape,np.int32);K[M>0]=1
for n,P in HC.items():pose(K,n,P,12 if n==32 else 7)
K=K[g0];K[0][os_[g0][0]]=1
gr=watershed(-np.clip(G[g0],0,1600).astype(np.int16),K,mask=os_[g0],connectivity=2);GR=np.ones(V.shape,np.uint8);GR[g0]=gr
crane_=os_&(GR==1)
def propage(L,masque):   # propagation geodesique voxel par voxel : le germe le plus proche l'emporte
    pl=np.array([1,-1,X,-X,X*Y,-X*Y]);di=np.array([a*X*Y+b*X+c for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1) if 1<abs(a)+abs(b)+abs(c)<3]);F=L.ravel();m=masque.ravel()&(F==0);fr=np.flatnonzero(F);k=0
    while len(fr):
        v=np.concatenate([pl,di]) if k%2 else pl;n=(fr[:,None]+v).ravel();lab=np.repeat(F[fr],len(v));ok=(n>=0)&(n<F.size);n,lab=n[ok],lab[ok];ok=m[n];n,lab=n[ok],lab[ok];n,u=np.unique(n,return_index=True);F[n]=lab[u];m[n]=False
        nf=n;fr=np.union1d(nf,fr[:0]) if k%2 else np.concatenate([nf,fr]);k+=1
        if k%2 and not len(nf) :break
    return F.reshape(L.shape)
L=propage(M.astype(np.uint8),crane_&~Bd);L=propage(L,crane_&~B);L=propage(L,crane_)
for n in(30,31,32):L[os_&(GR==n)]=n
# --- regles topographiques : corrections de fuites a travers l'os mince
z,y,x=np.ogrid[:Z,:Y,:X]
def r(de,vers,c):L[np.isin(L,de)&c]=vers
r([8],1,(z<206)&~((x>=150)&(x<=174)&(y>=58)&(y<=125)));r([8],1,(z<200)&~((x>=155)&(x<=167)&(y>=58)&(y<=98)&(z>=183)))
r([17,18],1,z<207);r([17],9,y<59);r([18],10,y<59);r([15,16],8,(y>42)&(z>222)&(x>162)&(x<181));r([15,16],8,(y>47)&(z>=207)&(x>158)&(x<181))
sm=((z>=246)&(y<121))|((z>=238)&(y<104));r([5],9,sm&(x>=84)&(x<150));r([5],10,sm&(x>165)&(x<=233))
r([9,10],5,(y>138)&(z>246));r([13,14],5,(y>141))
r([19],5,(y>140)&((z<262)|(np.abs(x-161)>9)));r([9,10,13,14],19,(np.abs(x-160)<6)&(z<295)&(z>250)&(y>=55)&(y<138))
r([4],7,(z<270)&(z>225)&(y<262)&(x>222));r([4],6,(z<270)&(z>225)&(y<258)&(x<96));r([6,7],4,(z>273)&(np.abs(x-157)<45)&(y<255))
np.save('L.npy',L)
import json;json.dump({'prov':prov,'noms':{n:v[0] for n,v in S.items()}},open('prov.json','w'))
c=np.bincount(L.ravel(),minlength=33);print({S[n][0] if n in S else n:round(c[n]*.4883**3/1000,1) for n in range(33) if c[n]},'cm3 ; non attribue',int((os_&(L==0)).sum()*.116))
