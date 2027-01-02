"""Rachis et côtes : insertions repérées par calcul sur chaque vertèbre et chaque côte."""
from lig import *
from lig import snap as _snap
snap=lambda n,p:_snap(n,p)[0]
VT=[f'vertebra_cervicalis_{i}' for i in range(1,8)]+[f'vertebra_thoracica_{i:02d}' for i in range(1,13)]+[f'vertebra_lumbalis_{i}' for i in range(1,7)]+['os_sacrum']
A=lambda n:n.replace('vertebra_cervicalis_','c').replace('vertebra_thoracica_','t').replace('vertebra_lumbalis_','l').replace('os_sacrum','s1')
PV=.5;_v={}
def vert(n):
    """repères : corps (avant, arrière, haut, bas), lames, processus"""
    if n in _v:return _v[n]
    v,t=os_(n);lo=v.min(0)-3;N=np.ceil((v.max(0)-lo+3)/PV).astype(int);B=voxel(v,t,lo,N,PV);B=nd.binary_closing(B,iterations=2);q=surf(n)[0]
    if n=='os_sacrum':
        h=q[q[:,2]>q[:,2].max()-25];xm=-8.4;y0=h[abs(h[:,0]-xm)<8][:,1].min();zt=q[(abs(q[:,0]-xm)<8)&(q[:,1]<y0+20)][:,2].max();zb=zt-22
    else:
        y0=q[:,1].min();f=q[(q[:,1]<y0+10)];m=B[:,:,:].copy();yi=int((y0+12-lo[1])/PV);S=B[:,yi];ix=np.where(S.sum(1)>S.sum(1).max()*.5)[0];xm=lo[0]+PV*ix.mean();w=B[int((xm-lo[0])/PV)-6:int((xm-lo[0])/PV)+7,int((y0+3-lo[1])/PV):int((y0+(9 if 'cerv' in n else 16)-lo[1])/PV)].any((0,1));iz=np.where(w)[0];zt,zb=lo[2]+PV*iz.max(),lo[2]+PV*iz.min()
    _v[n]=dict(n=n,B=B,lo=lo,xm=xm,zt=zt,zb=zb,y0=y0);return _v[n]
def rayon(V,x,z):
    i=((np.array([x,z])-V['lo'][[0,2]])/PV).astype(int);B=V['B']
    if (i<0).any() or i[0]>=B.shape[0] or i[1]>=B.shape[2]:return []
    c=np.r_[0,B[i[0],:,i[1]].astype(int),0];d=np.where(np.diff(c)==1)[0];f=np.where(np.diff(c)==-1)[0];return [(V['lo'][1]+PV*a,V['lo'][1]+PV*b) for a,b in zip(d,f)]
def face(V,x,z,av):
    """avant ou arrière du corps en (x,z)"""
    for dz in(0,1,-1,2,-2,3,-3,5,-5):
        s=[a for a in rayon(V,x,z+dz) if a[0]<V['y0']+14]
        if s:
            if av:return s[0][0]
            f=s[0][1]
            for a,b in s[1:]:
                if a-f<5:f=b
            if f<V['y0']+45:return f
    return np.nan
def rang(V,z,w,av,e):
    xs=V['xm']+np.linspace(-w/2,w/2,7);y=np.array([face(V,x,z,av) for x in xs]);k=np.isfinite(y)
    y=np.interp(xs,xs[k],y[k]);y=np.minimum(y,np.median(y)+1.5) if av else np.maximum(y,np.median(y)-1.5);return np.stack([xs,y+(-1 if av else 1)*(e/2+.3),np.full(7,z)],1)
def profil(av,e):
    """bande devant ou derrière les corps : enveloppe lissée des faces osseuses, qui saute les disques et comble les creux"""
    L=[vert(n) for n in VT[1:]];zc=np.array([(V['zt']+V['zb'])/2 for V in L]);xc=np.array([V['xm'] for V in L]);z=np.arange(L[0]['zb']+9,L[-1]['zt']-(24 if av else 16),-1.5);sg=1 if av else -1
    xm=nd.gaussian_filter1d(np.interp(-z,-zc,xc),6);pz=np.array([L[0]['zb'],L[6]['zb'],L[17]['zb'],L[-1]['zt'],z[-1]])
    w=np.interp(-z,-pz,[11,20,28,32,30] if av else [13,13,11,11,6])
    if not av:                                                       # étroit derrière les corps, large derrière les disques
        dz=np.min([np.minimum(abs(z-V['zt']),abs(z-V['zb'])) for V in L],0);w=w*np.where(z<L[4]['zb'],np.clip(1.05-.05*dz,.55,1),1);w=nd.gaussian_filter1d(w,1.5)
    X=xm[:,None]+np.linspace(-.5,.5,7)*w[:,None];Y=np.full(X.shape,np.nan)
    MED={V['n']:np.nanmedian([face(V,V['xm']+d,V['zb']+f*(V['zt']-V['zb']),av) for d in(-3,0,3) for f in(.2,.35,.5,.65,.8)]) for V in L}
    for i,a in enumerate(z):
        for V in L:
            if not V['lo'][2]<a<V['lo'][2]+V['B'].shape[2]*PV:continue
            s_=V['n']==VT[-1]
            if not s_ and not V['zb']-6<=a<=V['zt']+6:continue
            if s_ and not av and a>V['zt']-5:continue
            for j in range(7):
                r=rayon(V,X[i,j],a)
                if not r:continue
                if s_:
                    y0=36+.52*(-768-a);f=[q[1] for q in r if q[1]<y0+7]            # face postérieure de S1, relevée sur la coupe médiane
                    if not av and not f:continue
                    y=r[0][0] if av else max(f)
                    if (av and y>V['y0']+25) or (not av and abs(y-y0)>8):continue
                else:
                    y=face(V,X[i,j],a,av)
                    if not av and not abs(y-MED[V['n']])<4:continue
                    if av and y>MED[V['n']]+3:continue
                if np.isfinite(y):Y[i,j]=y if not np.isfinite(Y[i,j]) else (min if av else max)(Y[i,j],y)
    for j in range(7):
        k=np.isfinite(Y[:,j]);Y[:,j]=np.interp(-z,-z[k],Y[k,j]);Y[:,j]=np.interp(-z,-z,nd.median_filter(Y[:,j],3))
    F=nd.minimum_filter if av else nd.maximum_filter;Y=F(Y,(5,3));Y=nd.gaussian_filter(Y,(1.6,.7));return np.stack([X,Y-sg*(e/2+.2),np.repeat(z[:,None],7,1)],2)
def lame(V,x,haut):
    """bord supérieur ou face antérieure du bord inférieur de la lame en x ; le canal est en avant"""
    r=[]
    for z in np.arange(V['lo'][2],V['lo'][2]+V['B'].shape[2]*PV,PV):
        b=face(V,V['xm'],min(max(z,V['zb']+3),V['zt']-3),False)
        for a,c in rayon(V,x,z):
            if a>b+6:r.append((z,a,c));break
    r=np.array(r)
    if len(r)<4:return None
    y=r[:,1];zc=r[:,0];m=abs(y-np.percentile(y,25))<9;r=r[m]
    # composante continue la plus haute (ou la plus basse)
    if haut:p=r[r[:,0].argmax()];return np.array([x,(p[1]+min(p[2],p[1]+3))/2,p[0]])
    zb=r[:,0].min();p=r[abs(r[:,0]-(zb+3)).argmin()];return np.array([x,p[1],p[0]])
def epine(n):
    q=surf(n)[0];V=vert(n);m=abs(q[:,0]-V['xm'])<7;p=q[m];y=np.percentile(p[:,1],99.7);t=p[p[:,1]>y-1.5];return np.array([np.median(t[:,0]),y,np.median(t[:,2])])
def bord_epine(n,ys,x,bas):
    q=surf(n)[0];o=[]
    for y in ys:
        for r in(1.5,3,5):
            m=(abs(q[:,1]-y)<1)&(abs(q[:,0]-x)<r)
            if m.sum()>4:break
        if not m.any():o.append(np.nan);continue
        o.append(q[m][:,2].min() if bas else q[m][:,2].max())
    return np.array(o)
def racine(V):
    """bord postérieur du canal, au milieu"""
    r=[lame(V,V['xm']+d,False) for d in(-3,3)];r=[a for a in r if a is not None];return np.mean([a[1] for a in r]) if r else epine(V['n'])[1]-15
def rachis():
    D={};sac=VT[-1]
    for nom,av,e in(('ligamentum_longitudinale_anterius',True,2.),('ligamentum_longitudinale_posterius',False,1.4)):
        R=profil(av,e);D[nom]=dict(na=VT[1],nb=sac,A=snap(VT[1],R[0]),B=snap(sac,R[-1]),via=list(R[1:-1]),e=e,fixe=True,marge=.2,mmax=420,obst=VT)
    for a,b in zip(VT[1:],VT[2:]):
        U,W=vert(a),vert(b);d=np.linspace(1.2,7 if 'thor' in a else 8.5,5)
        for c,s in(('dx',-1),('sn',1)):
            P=[(lame(U,U['xm']+s*x,False),lame(W,W['xm']+s*x,True)) for x in d];P=[p for p in P if p[0] is not None and p[1] is not None]
            if len(P)<3:print('flavum',a,b,c,len(P));continue
            D[f'ligamentum_flavum_{A(a)}_{A(b)}_{c}']=dict(na=a,nb=b,A=snap(a,np.array([p[0] for p in P])),B=snap(b,np.array([p[1] for p in P])),e=3. if 'lumb' in a else 2.)
    ep=[epine(n) for n in VT[1:-1]]
    q=surf(sac)[0];se=[]
    for z in(-770,-785,-800,-815):
        m=(abs(q[:,2]-z)<4)&(abs(q[:,0]+8.4)<7);p=q[m];se.append(p[p[:,1].argmax()])
    for a,b,p in zip(VT[1:],VT[2:],ep):
        r=ep[VT.index(b)-1] if b!=sac else se[1];U,W=vert(a),vert(b);y0=max(racine(U),racine(W) if b!=sac else 0)+4;y1=min(p[1],r[1])-2;xa,xb=(U['xm']+p[0])/2,(W['xm']+r[0])/2
        if y1-y0<4:y0=y1-4
        ys=np.linspace(y0,y1,7);za,zb=bord_epine(a,ys,xa,True),bord_epine(b,ys,xb,False);k=np.isfinite(za)&np.isfinite(zb)&(za-zb>-1)
        if k.sum()<3:print('interspinale',a,b,np.round(za-zb),round(y0),round(y1));continue
        D[f'ligamentum_interspinale_{A(a)}_{A(b)}']=dict(na=a,nb=b,A=snap(a,np.stack([np.full(k.sum(),xa),ys[k],za[k]],1)),B=snap(b,np.stack([np.full(k.sum(),xb),ys[k],zb[k]],1)),e=3. if 'lumb' in a else 2.)
    H=ep[5:]+se[1:3];w=5.
    lig=lambda p,w,dy:np.array([[p[0]+d,p[1]+dy,p[2]] for d in np.linspace(-w/2,w/2,7)])
    D['ligamentum_supraspinale']=dict(na=VT[6],nb=sac,A=snap(VT[6],lig(H[0],w,0)),B=snap(sac,lig(H[-1],w,0)),via=[lig(p,w,1.6) for p in H[1:-1]],e=2.5,fixe=True,mmax=420,obst=VT)
    # ligament nuchal : cloison médiane, de la crête occipitale externe et des épines cervicales au bord libre postérieur
    occ=surf('os_occipitale')[0];av=[]
    for z in(-160,-170,-180,-187):
        m=(abs(occ[:,2]-z)<1.5)&(abs(occ[:,0]+9)<2);av.append([-8.,occ[m][:,1].max(),z])
    av+=[[-10,18.,-203]]+[list(p) for p in ep[:5]]+[list(ep[5]+[0,-3,3])];av=np.array(av);h=np.array([-7,75.5,-143.]);c7=ep[5]
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(av,axis=0),axis=1))];s/=s[-1];ar=h+(c7-h)*s[:,None];D['ligamentum_nuchae']=dict(na='os_occipitale',nb=VT[6],A=av,B=ar+[0,.2,0],e=1.6,fixe=True)
    for a,b in zip(VT[7:-2],VT[8:-1]):
        for c,s in(('dx',-1),('sn',1)):
            o=[]
            for n,bas in((a,1),(b,0)):
                q=surf(n)[0];V=vert(n);u=s*(q[:,0]-V['xm']);m=(u>u.max()-7)&(q[:,1]>V['y0']+12);p=q[m];p=p[p[:,2].argmin() if bas else p[:,2].argmax()];o.append(p)
            D[f'ligamentum_intertransversarium_{A(a)}_{A(b)}_{c}']=dict(a=[(a,'W',*o[0])],b=[(b,'W',*o[1])],e=1.5,w=8 if 'lumb' in a else 4)
    return D
def cotes():
    D={}
    for i in range(1,13):
        T,U=VT[6+i],VT[5+i];V=vert(T)
        for c,s in(('dx',-1),('sn',1)):
            R=f'costa_{i:02d}_{c}';q=surf(R)[0];K=surf(T)[2];b=V['B'];body=np.array([V['xm'],V['y0']+14,(V['zt']+(0 if 1<i<11 else V['zb']))/2 if i in(1,11,12) else V['zt']])
            h=q[np.linalg.norm(q-body,axis=1).argmin()];r=np.linalg.norm(q-h,axis=1);k=f'_{i:02d}_{c}'
            t=q[r<7];a=t[t[:,1].argmin()]
            B=[]
            tg=[(U,+8),(U,+4),(T,-4),(T,-8)] if 1<i<10 or i==1 else [(T,5),(T,0),(T,-5)]
            for n,dz in tg:
                B.append((n,'W',a[0]-s*9,a[1]-3,a[2]+dz))
            D['ligamentum_capitis_costae_radiatum'+k]=dict(a=[(R,'W',*a)],b=B,e=1.2,w=6)
            # processus transverse
            tv=surf(T)[0];u=s*(tv[:,0]-V['xm']);tp=tv[(u>u.max()-22)&(tv[:,1]>h[1]+3)&(u>14)];tip=tp[(s*tp[:,0]).argmax()]
            col=q[(r>9)&(s*(q[:,0]-h[0])>0)&(s*(tip[0]-q[:,0])>6)] if i<11 else q[(r>7)&(r<22)]
            if len(col)>50:
                d,j=KT(tp).query(col);m=np.where(d<np.percentile(d,8)+.5)[0];p=col[m].mean(0);p=q[KT(q).query(p)[1]];z=tp[(abs(np.linalg.norm(tp-p,axis=1)-4)+.3*abs(tp[:,2]-p[2])).argmin()]
                if i<11:D['ligamentum_costotransversarium'+k]=dict(a=[(R,'W',*p)],b=[(T,'W',*z)],e=1.5,w=7)
                if i<11:
                    l=q[(r>15)&(s*(q[:,0]-tip[0])>-1)];w=l[np.linalg.norm(l-(tip+[s*4,1,0]),axis=1).argmin()];tt=tp[np.linalg.norm(tp-(tip+[-s*1,3,0]),axis=1).argmin()]
                    D['ligamentum_costotransversarium_laterale'+k]=dict(a=[(T,'W',*tt)],b=[(R,'W',*w)],e=2,w=6)
                if i>1:
                    n2=col[np.linalg.norm(col-p,axis=1)<8];sup=n2[n2[:,2].argmax()];uv=surf(U)[0];V2=vert(U);u2=s*(uv[:,0]-V2['xm']);tu=uv[(u2>max(14,u2.max()-22))&(uv[:,1]>h[1]+3)];lo=tu[(tu[:,2]+.6*np.linalg.norm(tu[:,:2]-sup[:2],axis=1)).argmin()]
                    D['ligamentum_costotransversarium_superius'+k]=dict(a=[(R,'W',*sup)],b=[(U,'W',*lo)],e=1.5,w=8)
            if i==12:
                L=VT[19];lv=surf(L)[0];VL=vert(L);ul=s*(lv[:,0]-VL['xm']);x=lv[ul>ul.max()-3].mean(0);n2=q[(r>18)&(r<40)];n2=n2[n2[:,2]<np.median(n2[:,2])];D['ligamentum_lumbocostale_'+c]=dict(a=[(R,'W',*n2[np.linalg.norm(n2-x,axis=1).argmin()])],b=[(L,'W',*x)],e=1.2,w=10)
    ST=['manubrium_sterni','corpus_sterni','processus_xiphoideus']
    for i in range(1,8):
        for c in('dx','sn'):
            C=f'cartilago_costalis_{i:02d}_{c}';q=surf(C)[0]
            d=np.stack([surf(n)[2].query(q)[0] for n in ST]);m=d.min(0);e=q[m.argmin()]
            for f,sg in(('anterius',-1),('posterius',1)):
                n2=q[np.linalg.norm(q-e,axis=1)<8];o=np.sign(e[0]+8 if abs(e[0]+8)>1 else (1 if c=='sn' else -1));n2=n2[abs(n2[:,0]-e[0])>2] if (abs(n2[:,0]-e[0])>2).any() else n2;p=n2[(sg*n2[:,1]).argmax()];B=[]
                for dz in(8,0,-8):
                    x=np.array([p[0]-o*13,p[1]+sg*2,p[2]+dz]);n=ST[np.argmin([surf(k)[2].query(x)[0] for k in ST])]
                    sq=surf(n)[0];g=np.hypot(sq[:,0]-x[0],sq[:,2]-x[2])<2.5
                    if g.any():x=sq[g][(sg*sq[g][:,1]).argmax()]
                    B.append((n,'W',*x))
                D[f'ligamentum_sternocostale_radiatum_{f}_{i:02d}_{c}']=dict(a=[(C,'W',*p)],b=B,e=1.2,w=7)
            if i==7:
                x=surf(ST[2])[0];z=x[(abs(x[:,2]-(x[:,2].max()-12))<4)];z=z[z[:,1]<np.percentile(z[:,1],25)];z=z[np.linalg.norm(z-e,axis=1).argmin()];n2=q[(np.linalg.norm(q-e,axis=1)<22)&(np.linalg.norm(q-e,axis=1)>8)];n2=n2[n2[:,1]<np.percentile(n2[:,1],25)];p=n2[np.linalg.norm(n2-z,axis=1).argmin()];D['ligamentum_costoxiphoideum_'+c]=dict(a=[(C,'W',*p)],b=[(ST[2],'W',*z)],e=1.2,w=6)
    return D
if __name__=='__main__':
    import sys,pickle
    D={**rachis(),**cotes()};S=sys.argv[1:]
    if S:D={k:d for k,d in D.items() if any(s in k for s in S)}
    r=faire(D,bavard=False);print(len(D),len(r))
    if not S:pickle.dump(r,open('axe.pkl','wb'))
    for k,x in r.items():
        if S or x['dedans']>.2 or x['axe']<-.8:print(k,round(x['long'],1),round(x['larg'],1),round(100*x['dedans']),round(x['axe'],1))
    if S:montre(None,'ax6.png',VT[1:],[-50,-40,-810],[45,95,-210],'AR',.45,None,2,gr=20,res=r)
    if S:montre(None,'ax7.png',VT[1:],[-8,-40,-500],[45,95,-210],'R',.3,None,2,gr=20,res=r);montre(None,'ax8.png',VT[1:],[-4,-20,-810],[45,95,-500],'R',.3,None,2,gr=20,res=r)
