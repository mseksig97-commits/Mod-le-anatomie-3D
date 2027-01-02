import sys;sys.path.insert(0,'/tmp')
import numpy as np
from scipy import ndimage as nd
from scipy.spatial.transform import Rotation as Ro
from scipy.optimize import minimize
from skimage.measure import marching_cubes
s=sys.argv[1];c={'dx':'g','sn':'d'}[s]
q=dict(np.load('/tmp/cryo/recal4.npz'));u=np.load('/tmp/sq/volume.npz')['uh'];O=-239.53;pas=.9375;S=np.load(f'/tmp/cryo/seg2_{c}.npy')
from skimage.morphology import disk
for n_ in(1,2,3):
    for i in range(40,712):
        if not(i<276 or i>330):continue
        m=S[i]==n_
        if not m.any():continue
        ys,xs=np.nonzero(m);y0,y1,x0,x1=max(ys.min()-9,0),ys.max()+10,max(xs.min()-9,0),xs.max()+10;w_=m[y0:y1,x0:x1];r_=7 if i<276 or i>505 else 3
        o_=nd.binary_opening(w_,disk(r_)) if r_==7 else nd.binary_opening(nd.binary_closing(w_,disk(3)),disk(r_));S[i,y0:y1,x0:x1][w_&~o_]=0;S[i,y0:y1,x0:x1][o_&(S[i,y0:y1,x0:x1]==0)]=n_
def bouche(L_,a,b):   # interpolation des distances signees entre deux coupes sures
    for n_ in(1,2,3):
        A_,B_=(nd.distance_transform_edt(L_[k]==n_)-nd.distance_transform_edt(L_[k]!=n_) for k in(a,b))
        for k in range(a+1,b):
            w=(k-a)/(b-a);m=(1-w)*A_+w*B_>0;L_[k][L_[k]==n_]=0;L_[k][m]=n_
bouche(S,494,506)
if s=='dx':
    src=open('/tmp/dxb.py').read();exec(src[:src.index("if __name__")].replace("recal3","recal4"))
    a=t['surf'](2,420,520);b=t['surf'](2,560,695);cE=a[0].mean(0);b0=rc(q['ulnaG_dx'],cE)
    ap=lambda d:np.r_[(Ro.from_rotvec(np.radians(d[3:]))*Ro.from_rotvec(b0[:3])).as_rotvec(),b0[3:6]+d[:3],cE]
    m=None
    if 1:q['ulnaH_dx']=ap(np.array([.08,-.09,-.5,.15,-2.09,1.01]))
    for st in():
        st=np.array(st,float);r=minimize(lambda d:-scoreR(ap(d),*a,235)-scoreR(ap(d),*b,235),st,method='Nelder-Mead',options=dict(xatol=.03,fatol=.1,maxiter=400,initial_simplex=np.r_[[st],st+np.eye(6)]))
        if m is None or r.fun<m.fun:m=r
    np.savez('/tmp/cryo/recal5_dx.npz',**q)
if s=='dx':   # glissement le long de l'os (mal contraint par la diaphyse) : interlignes ramenes a ceux des coupes
    for k_,o_,g_ in(('ulnaH_dx','ulna',-.9),('avantbrasF_dx','radius',1.9)):
        v_=np.load('/tmp/cryo/entier_avant.npz')[f'{o_}_dx/v'];top=v_[:,2].max();ax_=v_[abs(v_[:,2]-top+30)<2].mean(0)-v_[abs(v_[:,2]-top+90)<2].mean(0);ax_/=np.linalg.norm(ax_);q[k_]=q[k_].copy();q[k_][3:6]+=g_*ax_
K={'dx':{'humerus':('humerus','humerusG'),'ulna':'ulnaH','radius':'avantbrasF'},'sn':{'humerus':('humerus','humerusbas'),'ulna':'avantbrasF','radius':'avantbrasF'}}[s]
# passage scanner -> coupes (numero de coupe scanner n, z=-138-(n-1101)) et demi-largeur
JONC={'dx':{'humerus':1432,'ulna':1612,'radius':1610},'sn':{'humerus':1440,'ulna':1580,'radius':1576}}[s]
FIN={'dx':{'humerus':None,'ulna':1660,'radius':1650},'sn':{'humerus':None,'ulna':1625,'radius':1620}}[s]
z0=np.load('/tmp/sq/maillages.npz');P=.5;res={};sdfs={}
def sdf(m,e):return nd.distance_transform_edt(~m,sampling=e)-nd.distance_transform_edt(m,sampling=e)
for n,o in((1,'humerus'),(2,'ulna'),(3,'radius')):
    V=z0[f'{o}_{s}/v']
    ztop,zbot=(-138-(1335-1101),-138-(1548-1101)) if n==1 else (-138-(1495-1101),-138-(FIN[o]+2-1101))
    kk=K[o];kk=kk if isinstance(kk,tuple) else (None,kk)
    def cryo(k,a,b,G,n=n):
        p=q[f'{k}_{s}'];R=Ro.from_rotvec(p[:3]).as_matrix();h=np.asarray(S[a:b]==n);f=np.clip(sdf(nd.gaussian_filter(np.pad(h,((0,0),(0,0),(0,0))).astype(np.float32),1.)>.5,(1/3.,.33,.33)),-8,8).astype(np.float32)
        A=(G-p[6:9]-p[3:6])@R+p[6:9];ii=(-437-A[...,2])*3-a
        return nd.map_coordinates(f,[ii,-A[...,1]/.33+568,A[...,0]/.33+1024-(230 if c=='g' else 1500)],order=1,mode='nearest'),ii,b-a
    # boite : ct + cryo
    p=q[f'{kk[1]}_{s}'];R=Ro.from_rotvec(p[:3]).as_matrix();h=np.argwhere(np.asarray(S[300:700:2]==n));C=np.c_[(h[:,2]+(230 if c=='g' else 1500)-1024)*.33,-(h[:,1]-568)*.33,-437-(300+2*h[:,0])/3.];C=(C-p[6:9])@R.T+p[6:9]+p[3:6]
    W=np.r_[C[::50],V[(V[:,2]<ztop)&(V[:,2]>zbot)]];lo=W.min(0)-5;hi=W.max(0)+5;lo[2]=zbot;hi[2]=ztop
    if n==1:hi[2]=ztop
    ax=[np.arange(lo[i],hi[i],P,dtype=np.float32) for i in range(3)];G=np.stack(np.meshgrid(*ax,indexing='ij'),-1);zg=G[...,2];ng=1101-138-zg
    ct=nd.map_coordinates(np.asarray(u).astype(np.float32) if False else np.asarray(u[200:620]).astype(np.float32),[-138-zg-200,(G[...,1]-O)/pas,(G[...,0]-O)/pas],order=1,cval=-1000);ct=nd.gaussian_filter(ct,.6);rr=np.hypot(G[...,0],G[...,1])
    lowf,ii,L=cryo(kk[1],302,692,G)
    if kk[0]:
        up,iu,Lu=cryo(kk[0],44,266,G)
        # pont entre les deux blocs : interpolation des distances signees
        d1=np.maximum(iu-(Lu-6),0);d2=np.maximum(4-ii,0);w=np.where(d1+d2>0,d1/np.maximum(d1+d2,1e-6),(ii>2));
        w=np.where(iu<Lu-6,0,w);w=np.where(ii>4,1,w);cr=(1-w)*up+w*lowf;pont=(w>0)&(w<1)
    else:
        cr=lowf;pont=np.zeros(cr.shape,bool)
        cr=np.where(ii<0,np.maximum(cr,-ii/3.),cr)
    # scanner : surface a mi-hauteur du signal pour les diaphyses
    lab,_=nd.label(ct>700);se=(cr<-1)|(nd.distance_transform_edt(ct<=700)*0>1)
    near=np.zeros(ct.shape,bool);idx=np.round((V[::3]-lo)/P).astype(int);ok=((idx>=0)&(idx<np.array(ct.shape))).all(1);near[tuple(idx[ok].T)]=True;near=nd.binary_dilation(near,iterations=2)
    ma=(ct>700)&(rr<238);ma=nd.binary_closing(ma,iterations=2);ma=np.stack([nd.binary_fill_holes(ma[:,:,k]) for k in range(ma.shape[2])],2)
    # ne garder que cet os (proche du maillage d'origine)
    l,k=nd.label(ma);t_=np.bincount(l[near],minlength=k+1);t_[0]=0;ma=l==t_.argmax()
    e_=sdf(ma,(P,)*3).astype(np.float32);gm=np.sqrt(sum(g*g for g in np.gradient(ct,P)));fi=np.clip((700-ct)/np.maximum(gm,150),-1.2,1.2)
    cts=np.where(abs(e_)<=1.0,fi,e_-np.sign(e_)*.25);del e_,gm,fi
    sg=1 if n==1 else -1   # humerus : scanner au-dessus ; avant-bras : scanner au-dessous
    wj=np.clip(.5+(ng-JONC[o])/10.*(1 if n==1 else -1),0,1)     # 1 = coupes
    wj=np.maximum(wj,np.clip((rr-226)/8,0,1)*(np.clip((iu-4)/24,0,1) if n==1 else np.clip((L-7-ii)/9,0,1)))   # hors du champ du scanner : coupes seules
    # corticales minces visibles au scanner, perdues sur les couleurs
    autres=np.full(cr.shape,9,np.float32)
    for n2,o2 in((1,'humerus'),(2,'ulna'),(3,'radius')):
        if n2!=n:
            k2=K[o2];k2=k2[1] if isinstance(k2,tuple) else k2;v2,i2,_=cryo(k2,304,692,G,n2);autres=np.minimum(autres,np.where((i2<0),9,v2))
    fA=np.maximum.reduce([(620-ct)/400,cr-2.5,1.0-autres,(rr-230)/1.0]);l,k=nd.label((fA<0)&(cr>=0));t_=np.bincount(l.ravel());pt=t_<200;pt[0]=False;fA=np.where(pt[l],np.maximum(fA,.3),fA)
    avant=(cr<0).sum();cr2=np.where(wj>=1,np.minimum(cr,fA),cr);print(o,s,'corticale ajoutee mm3',int(((cr2<0).sum()-avant)*P**3));ajout=(cr2<0)&(cr>=0);cr=cr2
    f=wj*np.clip(cr,-8,8)+(1-wj)*np.clip(cts,-8,8)
    res[o]=dict(lo=lo,f=f.astype(np.float32),wj=wj.astype(np.float32),pont=pont,ajout=ajout)
    zz_=(ng>JONC[o]-6)&(ng<JONC[o]+6);aa=(abs(cr)<.25)&zz_&(rr<236);print(o,s,'accord a la jonction (mm) med |d| %.2f p90 %.2f biais %.2f'%(np.median(abs(cts[aa])),np.quantile(abs(cts[aa]),.9),np.median(cts[aa])),'pont mm',(pont.any((0,1)).sum()*P) ,flush=True)
    del G,ct,rr,cr,cr2,cts,fA,autres
np.savez(f'/tmp/cryo/recal5_{s}.npz',**q)
import pickle;pickle.dump(res,open(f'/tmp/cryo/fus_{s}.pkl','wb'),protocol=4)
