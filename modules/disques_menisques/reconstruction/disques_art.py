"""Disques articulaires : mâchoire, clavicules, poignet, symphyse pubienne. Construits par calcul entre les deux os.
Chaque disque est un champ de hauteurs dans un repère local (o, E) : surface à égale distance des deux os, épaisseur limitée par l'espace libre.
Usage : MAILLAGES=<os.npz> python disques_art.py <sortie.npz>"""
import json
from coupes import *
from facettes import facettes,u
from reperes import main_rep
NR,NA=22,120
def repere(n,h):
    """E[2]=n ; E[1] au plus près de h"""
    n=u(n);b=u(h-n*(h@n));return np.stack([np.cross(b,n),b,n])
def construire(A,B,o,E,rayon,ep,colle=None,deb=6,lisse=1.6,jeu=.15,poli=False):
    """rayon(angle) : contour ; ep(r,angle) : épaisseur voulue ; colle : distance maximale à l'os A"""
    a=np.arange(NA)/NA*2*np.pi;r=(np.arange(NR+1)/NR)**.8;rad=nd.gaussian_filter1d(np.array([rayon(x) for x in a]),2,mode='wrap')
    X,Y=(r[:,None]*rad)*np.cos(a),(r[:,None]*rad)*np.sin(a);base=o+X[...,None]*E[0]+Y[...,None]*E[1]
    h=np.arange(-deb,deb+.01,.2);G=base[:,:,None]+h[:,None]*E[2];lo,hi=G.reshape(-1,3).min(0)-2,G.reshape(-1,3).max(0)+2
    CA,CB=champ(A,lo,hi,.35),champ(B,lo,hi,.35);dA,dB=lit(CA,G)[0],lit(CB,G)[0];e0=np.array([[ep(q,x) for x in a] for q in r])
    # hauteur : à égale distance des deux os, ou collée à A si l'espace est large ; hors de l'os A
    D=dA-dB;H=np.zeros(D.shape[:2])
    for i in range(NR+1):
        for j in range(NA):
            s=np.where((D[i,j,:-1]<0)&(D[i,j,1:]>=0))[0]
            H[i,j]=h[s[np.abs(h[s]).argmin()]]+.1 if len(s) else np.nan
            if colle is not None:
                k=np.where(dA[i,j]<=e0[i,j]/2+colle)[0]
                if len(k) and not H[i,j]<h[k[-1]]:H[i,j]=h[k[-1]]
    H[0]=np.nanmedian(H[:3]);ok=np.isfinite(H)
    for i in range(1,NR+1):
        m=ok[i];H[i]=np.where(m,H[i],np.nan if m.any() else H[i-1])
        if m.any() and not m.all():x=np.where(m)[0];H[i]=np.interp(np.arange(NA),np.r_[x-NA,x,x+NA],np.tile(H[i][x],3))
    T=np.concatenate([H[::-1],H],0)                          # lissage : le rayon se prolonge au travers du centre
    T=np.concatenate([np.roll(H[1:][::-1],NA//2,1),H],0);T=nd.gaussian_filter1d(nd.gaussian_filter1d(nd.median_filter(T,(5,7),mode='nearest'),lisse*2.5,axis=1,mode='wrap'),lisse,axis=0,mode='nearest');H=T[NR:];H[0]=H[0].mean()
    if poli:                                                 # calotte régulière : polynôme de degré 4, pondéré vers l'intérieur
        s=np.abs(X).max();M=np.stack([(X/s)**i*(Y/s)**j for i in range(5) for j in range(5-i)],-1);W=np.broadcast_to(np.where(r<.82,1,.12)[:,None]*np.sqrt(r+.05)[:,None],H.shape);c=np.linalg.lstsq((M*W[...,None]).reshape(-1,M.shape[-1]),(H*W).ravel(),rcond=None)[0];H=M@c
    P=base+H[...,None]*E[2];a1=lit(CA,P)[0];b1=lit(CB,P)[0]
    # épaisseur : l'espace libre au milieu, au plus
    up=np.minimum(e0/2,np.maximum(b1-jeu,.12));dn=np.minimum(e0/2,np.maximum(a1-jeu,.12));f=lambda x:nd.gaussian_filter(np.concatenate([np.roll(x[1:][::-1],NA//2,1),x],0),(1,1.5),mode=('nearest','wrap'))[NR:]
    up,dn=f(up),f(dn);up[0]=up[0].mean();dn[0]=dn[0].mean();bord=np.sqrt(np.clip(1-r**7,0,1))[:,None];up,dn=up*bord,dn*bord
    gu=np.gradient(P,axis=0);gv=(np.roll(P,-1,1)-np.roll(P,1,1));N=np.cross(gu,gv);N[0]=E[2];N/=np.linalg.norm(N,axis=2)[...,None].clip(1e-9);N*=np.sign(N@E[2])[...,None]
    S=[(P+N*up[...,None]),(P-N*dn[...,None])];v=np.concatenate([S[0][0,:1],S[0][1:].reshape(-1,3),S[1][0,:1],S[1][1:-1].reshape(-1,3)]);n1=1+NR*NA
    iu=lambda i,j:1+(i-1)*NA+j%NA;il=lambda i,j:np.where(i==NR,iu(NR,j),n1+1+(i-1)*NA+j%NA);j=np.arange(NA);t=[np.stack([np.zeros(NA,int),iu(1,j),iu(1,j+1)],1),np.stack([np.full(NA,n1),il(1,j+1),il(1,j)],1)]
    for i in range(1,NR):
        t+=[np.stack([iu(i,j),iu(i+1,j),iu(i+1,j+1)],1),np.stack([iu(i,j),iu(i+1,j+1),iu(i,j+1)],1),np.stack([il(i,j),il(i+1,j+1),il(i+1,j)],1),np.stack([il(i,j),il(i,j+1),il(i+1,j+1)],1)]
    t=np.concatenate(t)
    q=v[t]
    if np.einsum('ij,ij->',q[:,0]-o,np.cross(q[:,1]-o,q[:,2]-o))<0:t=t[:,::-1]
    e=np.linalg.norm(S[0]-S[1],axis=2);i=int(np.argmin(abs(r-.85)));vol=np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]]))/6
    da,db=lit(CA,v)[0],lit(CB,v)[0];m=dict(ep_centre=round(float(e[0].mean()),2),ep_bord_85=round(float(np.median(e[i])),2),ep_min=round(float(e[:i].min()),2),ep_max=round(float(e.max()),2),axe1=round(float(np.ptp(X)),1),axe2=round(float(np.ptp(Y)),1),dans_os_max=round(float(max(0,-min(da.min(),db.min()))),2),dans_os_pct=round(float(100*((da<-.2)|(db<-.2)).mean()),1),volume=round(float(abs(vol)),0))
    return v,t,m
def contour(xy,q=96,marge=0.):
    """rayon en fonction de l'angle, d'après les points qui se font face"""
    a=np.arctan2(xy[:,1],xy[:,0]);r=np.hypot(*xy.T)
    def f(x):
        k=np.abs((a-x+np.pi)%(2*np.pi)-np.pi)<.3;return np.percentile(r[k],q)+marge if k.sum()>5 else np.nan
    g=np.arange(48)/48*2*np.pi;R=np.array([f(x) for x in g]);m=np.isfinite(R);R=np.interp(np.arange(48),np.r_[np.where(m)[0]-48,np.where(m)[0],np.where(m)[0]+48],np.tile(R[m],3));R=nd.gaussian_filter1d(nd.median_filter(R,5,mode='wrap'),2,mode='wrap');return lambda x:np.interp(x%(2*np.pi),np.r_[g,2*np.pi],np.r_[R,R[0]])
def ellipse(a,bp,bm):return lambda x:1/np.hypot(np.cos(x)/a,np.sin(x)/(bp if np.sin(x)>0 else bm))
def polygone(P):
    P=np.array(P,float)
    def f(x):
        d=np.array([np.cos(x),np.sin(x)]);R=[]
        for p,q in zip(P,np.roll(P,-1,0)):
            M=np.stack([d,p-q],1)
            if abs(np.linalg.det(M))>1e-9:
                s,k=np.linalg.solve(M,p)
                if s>0 and -1e-6<=k<=1+1e-6:R.append(s)
        return min(R)
    return f
def tout():
    R={}
    for s,sg in(('dx',-1),('sn',1)):
        # mâchoire : épaisseurs moyennes publiées (Savignat 2025) : bande postérieure 1,67, zone intermédiaire 0,94, bande antérieure 1,04
        C=os_('mandibula')[0];k=C[(C[:,0]*sg>28)&(C[:,1]>-42)];top=k[k[:,2].argmax()];c=k[(k[:,2]>top[2]-9)&(np.abs(k[:,1]-top[1])<9)];o=np.array([(c[:,0].min()+c[:,0].max())/2,(c[:,1].min()+c[:,1].max())/2-1,top[2]+1.5]);ml=np.ptp(c[:,0])/2;ap=np.ptp(c[:,1])/2
        d=c[c[:,2]>top[2]-7]-c[c[:,2]>top[2]-7].mean(0);w=np.linalg.eigh(np.cov(d[:,:2].T))[1][:,1];lat=np.array([*w,0]);ant=np.cross(z,lat);ant*=-np.sign(ant[1]);E=repere(np.array([0,-.35,1.]),ant)
        def ep(r,a):
            yy=r*np.sin(a);return float(np.interp(yy,[-1,-.65,-.05,.55,1],[1.3,1.67,.94,1.04,1.0]))
        R['discus_articulationis_temporomandibularis_'+s]=(*construire(['mandibula'],['os_temporale_'+s],o,E,ellipse(ml*.95,ap*.98,ap*.78),ep,colle=.35,deb=9,lisse=2.,poli=True),['mandibula','os_temporale_'+s])
        # sternoclaviculaire : plus épais au bord, surtout en haut
        a,q,d=facettes('manubrium_sterni','clavicula_'+s,9);M=(a+q)/2;n=u(np.median(q-a,0));o=M.mean(0);E=repere(n,z);xy=(M-o)@E[:2].T;o=o+E[0]*np.median(xy[:,0])+E[1]*(np.percentile(xy[:,1],5)+np.percentile(xy[:,1],95))/2;xy=(M-o)@E[:2].T
        R['discus_articulationis_sternoclavicularis_'+s]=(*construire(['manubrium_sterni','cartilago_costalis_01_'+s],['clavicula_'+s],o,E,contour(xy,95,.8),lambda r,a:1.4+1.4*r**2*(1+.35*np.sin(a))),['manubrium_sterni','clavicula_'+s])
        # acromioclaviculaire : disque partiel, dans la moitié supérieure
        v=os_('clavicula_'+s)[0];w=os_('scapula_'+s)[0];m=v[v[:,0]*sg>np.percentile(v[:,0]*sg,88)];dd,i=KT(w).query(m);kk=dd<np.percentile(dd,25);j=(m[kk].mean(0)+w[i[kk]].mean(0))/2
        a,q,d=facettes('scapula_'+s,'clavicula_'+s,dd.min()+4.5,.4,(j-[12,12,12],j+[12,12,12]));M=(a+q)/2;n=u(np.median(q-a,0));E=repere(n,z);xy=(M-M.mean(0))@E[:2].T;t0,t1=np.percentile(xy[:,1],[3,97]);l0,l1=np.percentile(xy[:,0],[5,95]);o=M.mean(0)+E[0]*(l0+l1)/2+E[1]*(t0+.62*(t1-t0));H=max(t1-t0,7.);l0,l1=min(l0,(l0+l1)/2-5.5),max(l1,(l0+l1)/2+5.5);print(s,'AC',len(a),'gap',np.median(d).round(1),'haut',round(float(H),1),'larg',round(float(l1-l0),1),'n',n.round(2))
        R['discus_articulationis_acromioclavicularis_'+s]=(*construire(['scapula_'+s],['clavicula_'+s],o,E,ellipse((l1-l0)/2*.9,H*.38,H*.2),lambda r,a:float(np.interp(r*np.sin(a),[-1,0,1],[.5,1.1,2.]))),['scapula_'+s,'clavicula_'+s])
        # radio-ulnaire distal : triangle, base au radius, sommet au pied du processus styloïde
        P,Mr=main_rep(s);T={'dx':[(14.8,-6.8),(12.2,-1.5),(10.4,4.6),(17,6.6),(23,4.2),(20.5,-2.5)],'sn':[(15.6,-8.4),(12.6,-2),(11,5),(16.5,6.2),(22,4),(20.5,-3.5)]}[s];T=np.array(T);cc=T[:3].mean(0)*.45+T[4]*.25+T[[3,5]].mean(0)*.3
        o=P+np.array([*cc,23.6])@Mr;E=np.stack([Mr[0],Mr[1],-Mr[2]])
        R['discus_articulationis_radioulnaris_distalis_'+s]=(*construire(['ulna_'+s,'radius_'+s],['os_lunatum_'+s,'os_triquetrum_'+s],o,E,polygone(T-cc),lambda r,a:1.0+1.0*r**2,colle=.25,deb=5),['radius_'+s,'ulna_'+s])
    a,q,d=facettes('os_coxae_dx','os_coxae_sn',12,.5,([-40,-100,-960],[40,20,-880]));M=(a+q)/2;n=u(np.median(q-a,0));E=repere(n,z);o=M.mean(0);xy=(M-o)@E[:2].T;
    R['discus_interpubicus']=(*construire(['os_coxae_dx'],['os_coxae_sn'],o,E,contour(xy,96,.5),lambda r,a:9.,jeu=.05),['os_coxae_dx','os_coxae_sn']);return R
if __name__=='__main__':
    R=tout();O={};J={}
    for n,(v,t,m,b) in R.items():O[n+'/v']=v.astype('f4');O[n+'/t']=t.astype('i4');O[n+'/comble']=np.zeros(len(v),bool);J[n]=dict(os=b,**m);print(n[7:],m)
    np.savez(sys.argv[1],**O);json.dump(J,open(sys.argv[1][:-4]+'.json','w'),indent=1)
    L=[]
    for s in('dx','sn'):
        for n,h,w,oss in(('discus_articulationis_temporomandibularis_',-y,z,['mandibula','os_temporale_X']),('discus_articulationis_temporomandibularis_',x,z,['mandibula','os_temporale_X']),('discus_articulationis_sternoclavicularis_',x,z,['manubrium_sterni','clavicula_X']),('discus_articulationis_sternoclavicularis_',x,-y,['manubrium_sterni','clavicula_X']),('discus_articulationis_acromioclavicularis_',x,z,['scapula_X','clavicula_X']),('discus_articulationis_acromioclavicularis_',x,-y,['scapula_X','clavicula_X']),('discus_articulationis_radioulnaris_distalis_',None,None,['radius_X','ulna_X','os_lunatum_X','os_triquetrum_X'])):
            v,t,_,_=R[n+s]
            if h is None:M=main_rep(s)[1];h,w=M[0],M[2]
            L.append(coupe([k.replace('X',s) for k in oss],v.mean(0),h,w,13,extra=[(v.astype(float),t)],titre=n[22:51]+s))
    v,t,_,_=R['discus_interpubicus'];L+=[coupe(['os_coxae_dx','os_coxae_sn'],v.mean(0),x,q,20,extra=[(v,t)],pas=.15) for q in(z,-y)]
    mont(L,7,'cd.png')
