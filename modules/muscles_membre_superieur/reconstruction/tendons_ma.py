"""Tendons de l'avant-bras et de la main. Trajet lu sur les cryosections droites jusqu'aux têtes des métacarpiens, puis conduit sur les os du modèle dans les doigts (doigts non recalés).
Gauche : trajet droit reporté os par os. Épaisseurs et largeurs choisies d'après l'aspect des coupes, sans mesure publiée."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from scipy.spatial import cKDTree
from scipy import ndimage as nd
from scipy.interpolate import PchipInterpolator
from skimage.measure import marching_cubes,label
from concurrent.futures import ProcessPoolExecutor
from ovl import transf
from mailler import inverse,lisse_t
from miroir import fit
import tendons as _T
from tendons import cp,norm
RELIEFS=json.load(open('/home/user/Mod-le-anatomie-3D/visionneuse/reliefs/reliefs.json'))
_z=np.load('/tmp/ep/lisse.npz');OM=['radius','ulna','humerus']+['os_'+x for x in('scaphoideum','lunatum','triquetrum','pisiforme','trapezium','trapezoideum','capitatum','hamatum','sesamoideum_pollicis_ulnare','sesamoideum_pollicis_radiale')]+[f'os_metacarpi_{i}' for i in range(1,6)]+[f'phalanx_{p}_manus_{i}' for i in range(1,6) for p in('proximalis','media','distalis') if not(i==1 and p=='media')]
Z={f'{b}_{c}{s}':_z[f'{b}_{c}{s}'] for b in OM for c in('dx','sn') for s in('/v','/t') if f'{b}_{c}{s}' in _z.files}
LG={};
for a in('a5',):
    q=np.load(f'/tmp/fb/{a}/maillages.npz');LG={k:q[k].astype(float) for k in q.files if k.endswith('/v') and 'palmare' in k and('phalange' in k)}
VE={}
for f in('ventres_av','ventres_ma'):
    q=np.load(f'/tmp/mus/{f}.npz');VE.update({k:q[k].astype(float) for k in q.files if k.endswith('/v')})
OS={}
def os_(n):
    if n not in OS:v=Z[n+'/v'].astype(float);OS[n]=(v,norm(v,Z[n+'/t']),cKDTree(v))
    return OS[n]
RB=['radius','ulna']+['os_'+x for x in('scaphoideum','triquetrum','trapezium','capitatum','hamatum')]+[f'os_metacarpi_{i}' for i in range(1,6)]
TT={}
def vers_modele(p):
    D=[];Q=[]
    for b in RB:
        n=b+'_dx'
        if n not in TT:TT[n]=cKDTree(transf(n,Z[n+'/v'].astype(float)))
        D.append(TT[n].query(p)[0]);Q.append(inverse(n,p))
    w=1/(np.stack(D,1)+2)**3;w/=w.sum(1,keepdims=True);return sum(w[:,i:i+1]*q for i,q in enumerate(Q))
MI={}
def gauche(p):
    D=[];Q=[]
    for b in RB:
        if b not in MI:
            r=Z[b+'_dx/v'].astype(float);l=Z[b+'_sn/v'].astype(float);rng=np.random.default_rng(0);r=r[rng.choice(len(r),min(len(r),3000),replace=False)]*[-1,1,1];T=cKDTree(l);A=np.eye(3);o=l.mean(0)-r.mean(0)
            for i in range(80):
                q=r@A.T+o;e,j=T.query(q);k=e<np.percentile(e,92);A,o=fit(r[k],l[j[k]])
            MI[b]=(A,o)
        A,o=MI[b];D.append(os_(b+'_dx')[2].query(p)[0]);Q.append((p*[-1,1,1])@A.T+o)
    w=1/(np.stack(D,1)+2)**3;w/=w.sum(1,keepdims=True);return sum(w[:,i:i+1]*q for i,q in enumerate(Q))
def W(c,L):p=vers_modele(cp(L));return p if c=='dx' else gauche(p)
def joint(a,b):
    A,B=os_(a)[0],os_(b)[0];d,i=os_(b)[2].query(A);k=np.argsort(d)[:max(20,len(d)//50)];return (A[k].mean(0)+B[i[k]].mean(0))/2
class Doigt:
    def __init__(s,c,d):
        s.c,s.d=c,d;M=f'os_metacarpi_{d}_{c}';P=[f'phalanx_{p}_manus_{d}_{c}' for p in(('proximalis','distalis') if d==1 else('proximalis','media','distalis'))];s.os=[M]+P
        car={1:'os_trapezium',2:'os_trapezoideum',3:'os_capitatum',4:'os_hamatum',5:'os_hamatum'}[d]+'_'+c
        s.J=[joint(car,M),joint(M,P[0])]+[joint(P[i],P[i+1]) for i in range(len(P)-1)];v=os_(P[-1])[0];a=v.mean(0)-s.J[-1];a/=np.linalg.norm(a);s.J.append(v[(v@a).argmax()])
        nm=['ligamentum_metacarpophalangeum_palmare_','ligamentum_interphalangeum_palmare_proximale_','ligamentum_interphalangeum_palmare_distale_'] if d>1 else ['ligamentum_metacarpophalangeum_palmare_','ligamentum_interphalangeum_palmare_'];s.pl=[LG[(n+(f'manus_{d}' if d>1 else 'pollicis'))+f'_{c}/v'] for n in nm]
        s.a=[(lambda u:u/np.linalg.norm(u))(s.J[i+1]-s.J[i]) for i in range(len(s.J)-1)];s.n=[]
        g=[(p.mean(0)-s.J[i+1]) for i,p in enumerate(s.pl)]
        for i,a in enumerate(s.a):
            q=g[0] if i==0 else (g[i-1]+g[min(i,len(g)-1)]);q=q-(q@a)*a;s.n.append(q/np.linalg.norm(q))
        vois=os_(f'os_metacarpi_{max(1,d-1) if d>1 else 2}_{c}')[0].mean(0)-os_(M)[0].mean(0)
        s.u=[]
        for a,n in zip(s.a,s.n):
            u=np.cross(a,n);u/=np.linalg.norm(u);s.u.append(u)
        sg=np.sign(s.u[0]@vois)*(1 if d>1 else -1);s.u=[u*sg*np.sign(u@s.u[0]) for u in s.u]    # u : côté radial
    def surf(s,i,f,cote=1,lat=0,h=2):
        """point au-dessus de l'os i à la fraction f ; cote 1 palmaire, -1 dorsal ; lat : décalage radial en mm"""
        c=s.J[i]*(1-f)+s.J[i+1]*f;v=os_(s.os[i])[0]-c;a,n,u=s.a[i],s.n[i]*cote,s.u[i];k=(np.abs(v@a)<2.5)&(np.abs(v@u-lat)<1.6);
        if not k.any():k=np.abs(v@a)<3
        return c+u*lat+n*((v[k]@n).max()+h)
    def cotes(s,i,f,r,h=1.2,pal=0):
        c=s.J[i]*(1-f)+s.J[i+1]*f;v=os_(s.os[i])[0]-c;a,n,u=s.a[i],s.n[i],s.u[i]*r;k=(np.abs(v@a)<2.5)&(np.abs(v@n-pal)<2)
        if not k.any():k=np.abs(v@a)<3
        return c+n*pal+u*((v[k]@u).max()+h)
    def plaque(s,j,lat=0,h=2):
        """devant l'articulation j (1 = métacarpophalangienne)"""
        n=s.n[j]+s.n[j-1];n/=np.linalg.norm(n);q=s.pl[j-1]-s.J[j];return s.J[j]+s.u[j]*lat+n*(np.percentile(q@n,97)+h)
    def dos(s,j,lat=0,h=1.6):
        n=-(s.n[j]+s.n[j-1]);n/=np.linalg.norm(n);v=np.concatenate([os_(s.os[j-1])[0],os_(s.os[j])[0]])-s.J[j];a=s.a[j]+s.a[j-1];a/=np.linalg.norm(a);k=(np.abs(v@a)<4)&(np.abs(v@s.u[j]-lat)<2);return s.J[j]+s.u[j]*lat+n*((v[k]@n).max()+h)
def disque(N,seed=1):
    r=np.random.default_rng(seed);a=r.random(N)*2*np.pi;q=np.sqrt(r.random(N));return np.stack([q*np.cos(a),q*np.sin(a)],1)
def cordon(c,K,w,e,oss,cible=None,N=70,lis=2.5,pas=.5,h=.35,libre=1):
    """fibres le long des points K, largeur w et épaisseur e (mm) par point ; cible : (os, point, rayon) d'insertion. libre : nombre de premiers points dans le ventre, non écartés"""
    K=np.array(K,float);w=np.broadcast_to(np.array(w,float),(len(K),));e=np.broadcast_to(np.array(e,float),(len(K),));l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))];k=np.r_[True,np.diff(l)>.2];K,w,e,l=K[k],w[k],e[k],l[k]
    x=np.linspace(0,l[-1],int(l[-1]/pas)+2);C=PchipInterpolator(l,K,axis=0)(x);C=nd.gaussian_filter1d(C,lis/pas,axis=0,mode='nearest');C[0],C[-1]=K[0],K[-1];ww=np.interp(x,l,w);ee=np.interp(x,l,e)
    T=[os_(b+'_'+c) for b in oss if f'{b}_{c}/v' in Z]
    def ecarte(p,m):
        for _ in range(3):
            for v,n,t in T:
                d,i=t.query(p,distance_upper_bound=12);q=np.isfinite(d);i=i[q];s=((p[q]-v[i])*n[i]).sum(1);g=np.maximum((m[q] if np.ndim(m) else m)-s,0);p[q]+=g[:,None]*n[i]
        return p
    fin=len(C)-(int(4/pas) if cible is not None else 0);deb=int(np.searchsorted(x,l[min(libre,len(l)-1)]))
    C[deb:fin]=ecarte(C[deb:fin].copy(),ee[deb:fin]/2+h);C=nd.gaussian_filter1d(C,1.6/pas,axis=0,mode='nearest');C[deb:fin]=ecarte(C[deb:fin].copy(),ee[deb:fin]/2+h)
    t=np.gradient(C,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)
    D=np.stack([q[2].query(C)[0] for q in T],1);I=D.argmin(1);n=np.zeros_like(C)
    for j,q in enumerate(T):
        m=I==j;n[m]=C[m]-q[0][q[2].query(C[m])[1]] if m.any() else 0
    n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9;n=nd.gaussian_filter1d(n,6/pas,axis=0,mode='nearest');n-=(n*t).sum(1,keepdims=True)*t;n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9;u=np.cross(t,n)
    o=disque(N);P=C[:,None]+u[:,None]*(o[None,:,:1]*ww[:,None,None]/2)+n[:,None]*(o[None,:,1:]*ee[:,None,None]/2)
    if cible is not None:
        b,pt,r=cible;v,nn,tr=os_(b if b.endswith(c) else b+'_'+c);z=v[tr.query(pt)[1]];i=np.array(tr.query_ball_point(z,r));i=i[(nn[i]@nn[tr.query(pt)[1]])>.2];Q=v[i];rg=np.random.default_rng(2);Q=Q[rg.choice(len(Q),N)]
        A=np.stack([(P[-1]-C[-1])@u[-1],(P[-1]-C[-1])@n[-1]],1);B=np.stack([(Q-z)@u[-1],(Q-z)@n[-1]],1);from scipy.optimize import linear_sum_assignment as L;ii,jj=L(((A[:,None]/(A.std()+1e-6)-B[None]/(B.std()+1e-6))**2).sum(-1));m=min(int(7/pas),len(P)-2);f=np.linspace(0,1,m)[:,None,None]**1.5;P[-m:,ii]=P[-m:,ii]*(1-f)+Q[jj][None]*f
    s=P.shape;q=P[deb:-2].reshape(-1,3);P[deb:-2]=ecarte(q.copy(),.25).reshape(s[0]-2-deb,s[1],3) if s[0]-2>deb else P[deb:-2]
    m=np.median(P,1,keepdims=True);o=P-m;l=np.linalg.norm(o,axis=2,keepdims=True);b=max(3,len(P)-int(6/pas)) if cible is not None else len(P);mx=(np.maximum(ww,ee)*.62)[:,None,None];P[:b]=(m+o*np.minimum(1,mx/(l+1e-9)))[:b]   # une fibre passée de l'autre côté d'un os revient au faisceau
    sa=np.linalg.norm(np.diff(P,axis=0),axis=2).max();k=int(np.clip(sa/.3,2,12));return np.concatenate([P[:-1]*(1-f)+P[1:]*f for f in np.arange(k)/k]+[P[-1:]]).reshape(-1,3)
def mesh(L,g=.35,r=.55):
    return mesh_(L,g,r)
def mesh_(L,g,r):
    P=np.concatenate(L);lo=P.min(0)-4;n=np.ceil((P.max(0)+4-lo)/g).astype(int);G=np.zeros(n,bool);G[tuple(np.round((P-lo)/g).astype(int).T)]=1
    m=nd.distance_transform_edt(~G)*g<r+.6;m=nd.distance_transform_edt(m)*g>.6;f=np.where(m,nd.distance_transform_edt(m)-.5,.5-nd.distance_transform_edt(~m))*g;f=nd.gaussian_filter(np.clip(f,-2,2),1.1);q=label(f>0);z=np.bincount(q.ravel());z[0]=0;f[(q>0)&(z[q]<.03*z.max())]=-.5;ncomp=(z>.03*z.max()).sum()
    v,t,_,_=marching_cubes(f,0);v=lisse_t(v*g+lo,t,8);q=v[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    return v.astype('f4'),(t[:,::-1] if V<0 else t).astype('i4'),abs(V)/1000,ncomp
# --- trajets lus sur les cryosections droites (coupe, x, y) ---
FP={5:[(1676,222,270),(1690,235,279),(1700,240,294),(1712,244,304),(1718,247,312),(1724,252,317),(1730,259,328),(1737,262,338),(1744,265,352),(1752,269,358),(1760,271,361),(1772,274,358),(1782,276,360),(1792,278,360),(1797,279,359)],
4:[(1676,226,280),(1690,240,288),(1700,246,301),(1712,249,309),(1718,254,317),(1724,258,323),(1730,264,335),(1737,266,345),(1744,269,357),(1752,274,364),(1760,275,367),(1772,276,367),(1782,279,372),(1792,283,378),(1797,285,379)],
3:[(1676,230,290),(1690,246,298),(1700,252,309),(1712,256,315),(1718,261,323),(1724,264,329),(1730,269,342),(1737,271,352),(1744,274,362),(1752,279,370),(1760,280,373),(1772,283,379),(1782,285,388),(1792,291,397),(1797,293,402)],
2:[(1676,234,299),(1690,251,306),(1700,258,317),(1712,263,324),(1718,267,331),(1724,270,336),(1730,274,349),(1737,277,358),(1744,280,367),(1752,284,374),(1760,289,379),(1772,295,393),(1782,299,408),(1792,307,425),(1797,309,431)]}
FS={5:[(1676,245,268),(1690,251,285),(1700,258,298),(1712,257,310),(1718,260,315),(1724,263,319),(1730,267,327),(1737,269,338),(1744,271,350)],4:[(1676,249,278),(1690,254,291),(1700,262,304),(1712,263,315),(1718,267,319),(1724,269,324),(1730,271,332),(1737,274,342),(1744,276,353)],
3:[(1676,253,290),(1690,258,298),(1700,266,311),(1712,269,322),(1718,272,326),(1724,274,332),(1730,276,339),(1737,278,348),(1744,281,358)],2:[(1676,260,304),(1690,262,306),(1700,269,318),(1712,270,328),(1718,274,334),(1724,276,340),(1730,279,346),(1737,282,355),(1744,285,363)]}
EDT={5:[(1690,209,318),(1700,213,323),(1712,223,343),(1718,229,349),(1724,236,353),(1730,239,357),(1737,240,364)],4:[(1690,211,323),(1700,216,328),(1712,226,347),(1718,231,352),(1724,239,358),(1730,241,363),(1737,242,372)],3:[(1690,214,328),(1700,220,333),(1712,229,351),(1718,234,355),(1724,243,363),(1730,244,369),(1737,246,381)],2:[(1690,217,333),(1700,224,340),(1712,233,355),(1718,237,359),(1724,246,368),(1730,248,375),(1737,251,390)]}
V={'FCU':[(1692,246,275),(1700,253,286),(1712,257,297),(1718,257,303),(1724,262,309),(1730,264,316),(1735,265,321)],
'FCR':[(1638,251,269),(1646,253,276),(1656,257,285),(1668,262,300),(1680,266,315),(1692,273,325),(1704,280,333),(1718,286,349),(1724,289,354),(1732,290,364)],
'FPL':[(1690,261,325),(1700,268,333),(1712,273,341),(1718,278,345),(1724,279,347),(1730,281,355),(1737,285,363),(1742,287,368),(1748,290,373),(1754,301,380),(1760,314,392),(1766,323,404)],
'BR':[(1606,232,262),(1614,237,273),(1626,240,287),(1640,240,300),(1650,243,310),(1656,245,315),(1664,248,322),(1671,250,330),(1678,255,337),(1690,262,346)],
'ECRL':[(1590,197,268),(1602,201,280),(1614,212,290),(1626,218,300),(1640,222,310),(1650,231,316),(1662,236,327),(1671,240,337),(1678,244,343),(1688,252,354),(1698,253,363),(1708,258,371),(1718,265,378),(1724,270,386)],
'ECRB':[(1622,207,291),(1634,209,300),(1642,212,310),(1650,221,316),(1662,229,325),(1671,233,336),(1678,238,342),(1688,245,353),(1698,245,361),(1708,250,369),(1718,256,373),(1724,258,381)],
'ECU':[(1680,201,290),(1692,205,301),(1704,213,311),(1712,216,318),(1718,217,324),(1724,220,328),(1730,226,331),(1737,233,336)],
'EDM':[(1682,203,304),(1692,208,312),(1700,211,316),(1712,221,338),(1718,225,343),(1724,231,344),(1730,233,346),(1737,236,352)],
'EPL':[(1686,223,311),(1698,231,336),(1704,232,346),(1712,240,360),(1718,243,367),(1724,251,378),(1730,268,392),(1736,293,405),(1742,307,413)],
'EI':[(1692,215,306),(1700,219,318),(1712,230,349),(1718,235,357),(1724,244,367),(1730,247,373),(1737,250,388)],
'APL':[(1668,216,318),(1680,228,337),(1692,246,358),(1698,262,363),(1704,273,366),(1712,282,366),(1722,284,376)],
'EPB':[(1668,214,308),(1680,226,331),(1692,241,352),(1698,257,363),(1704,269,368),(1712,278,370),(1722,279,380),(1736,309,406)]}
def bout(ve,d,L):
    """points à l'intérieur du ventre près de son extrémité dans la direction d"""
    s=ve@d;m=s.max();q=lambda a,b:ve[(s>m-b)&(s<m-a)].mean(0);return [q(L-2,L+2),q(L*.45-1,L*.45+2),ve[s>m-1].mean(0)]
CARP=['radius','ulna']+['os_'+x for x in('scaphoideum','lunatum','triquetrum','pisiforme','trapezium','trapezoideum','capitatum','hamatum')]
def faire(a):
    c,k=a;ty,*r=k.split(':');MC=[f'os_metacarpi_{i}' for i in range(1,6)]+['os_sesamoideum_pollicis_ulnare','os_sesamoideum_pollicis_radiale']
    if ty in('FDP','FDS','ED'):
        d=int(r[0]);D=Doigt(c,d);e=.85 if d==5 else 1;oss=CARP+MC+[o[:-3] for o in D.os];n=D.n[0]
        pal=np.array([W(c,[q])[0] for q in FP[d]]);
        if ty=='FDP':
            K=list(pal[:9])+[p-n*1.5 for p in pal[9:]]+[D.plaque(1,0,1.9),D.surf(1,.5,1,0,1.8),D.plaque(2,0,1.6),D.surf(2,.5,1,0,1.5),D.plaque(3,0,1.2),D.surf(3,.22,1,0,.6)];m=len(K)
            w=np.interp(np.arange(m),[0,2,9,15,m-1],[3,3.6,4.2,4.4,3.6])*e;t=np.interp(np.arange(m),[0,2,9,15,m-1],[2,2.4,2.8,2.4,1.3])*e;return mesh([cordon(c,K,w,t,oss,(D.os[3],D.surf(3,.25,1,0,0),2.6),libre=3)])
        if ty=='FDS':
            q=np.array([W(c,[p])[0] for p in FS[d]]);ba=list(q)+[p+n*1.5 for p in pal[9:]]+[D.plaque(1,0,4.6),D.surf(1,.25,1,0,4.5)];L=[]
            for s in(-1,1):
                K=ba+[D.surf(1,.55,1,s*2.6,2.9),D.surf(1,.8,1,s*3.0,1.4),D.plaque(2,s*2.9,.6),D.surf(2,.3,1,s*2.2,.6)];m=len(K);w=np.interp(np.arange(m),[0,2,m-6,m-5,m-4,m-1],[3,3.4,4.4,4.4,2.2,2])*e;t=np.interp(np.arange(m),[0,2,m-5,m-1],[2,2.1,1.9,1.1])*e;L.append(cordon(c,K,w,t,oss,(D.os[2],D.surf(2,.4,1,s*2.4,0),2.2),libre=3))
            return mesh(L)
        q=[W(c,[p])[0] for p in EDT[d]]+[D.surf(0,.3,-1,0,1.6),D.surf(0,.6,-1,0,1.5),D.dos(1,0,1.4)];nb=len(q)
        K=q+[D.surf(1,.3,-1,0,.9),D.surf(1,.7,-1,0,.9),D.dos(2,0,1.0),D.surf(2,.16,-1,0,.5)];w=np.r_[np.full(3,3.),np.full(nb-6,3.4),4.2,5,5.5,8.5,6,4.4,4]*e;t=np.r_[np.full(3,1.8),np.full(nb-4,1.7),1.5,1.0,.9,.9,.8]*e;t=t[:len(K)];w=w[:len(K)];t=np.r_[t,np.full(len(K)-len(t),.9)];L=[cordon(c,K,w,t,oss,(D.os[2],D.surf(2,.16,-1,0,0),2.4),N=110,libre=3)]
        for s in(-1,1):
            B=[D.surf(1,.3,-1,s*2.6,.9),D.surf(1,.7,-1,s*3,.8),D.dos(2,s*3.6,.6),D.surf(2,.35,-1,s*2.2,.7),D.surf(2,.7,-1,s*.8,.7),D.dos(3,0,.8),D.surf(3,.15,-1,0,.4)];L.append(cordon(c,B,[2.4,2.4,2,2,2,3.4,3],[.9]*7,oss,(D.os[3],D.surf(3,.17,-1,0,0),2.2),libre=0))
        return mesh(L)
    if ty in('EI','EDM'):
        D=Doigt(c,2 if ty=='EI' else 5);oss=CARP+MC+[o[:-3] for o in D.os];K=[W(c,[p])[0] for p in V[ty]]+([D.surf(0,.12,-1,0,1.6)] if ty=='EDM' else [])+[D.surf(0,.3,-1,-2,1.5),D.surf(0,.6,-1,-2.4,1.4),D.dos(1,-2.4,1.3),D.surf(1,.25,-1,-1.5,.9)];return mesh([cordon(c,K,2.6,1.5,oss,N=50,libre=3)])
    q=list(W(c,V[ty])) if ty in V else None
    if ty=='FCU':
        p,_,_=os_('os_pisiforme_'+c);z=p[p[:,2]>np.percentile(p[:,2],80)].mean(0);return mesh([cordon(c,q+[z],[5,5.5,5.5,5,4.6,4.4,4.4,5],[3,3,3,3,3,3,2.8,2.5],CARP,('os_pisiforme',z,4.5),libre=2)])
    if ty=='FCR':
        D=Doigt(c,2);z=D.surf(0,.1,1,-1,0);return mesh([cordon(c,q+[z],[3,3.6]+[4.2]*8+[4],[1.6,2]+[2.6]*8+[2],CARP+MC,(D.os[0],z,3.2),libre=2)])
    if ty=='FPL':
        D=Doigt(c,1);K=q+[D.plaque(1,0,1.9),D.surf(1,.5,1,0,1.8),D.plaque(2,0,1.4),D.surf(2,.25,1,0,.6)];return mesh([cordon(c,K,4,2.4,CARP+MC+[o[:-3] for o in D.os],(D.os[2],D.surf(2,.28,1,0,0),3),libre=2)])
    if ty=='BR':
        v=os_('radius_'+c)[0];z=np.array([x for x in RELIEFS['radius_'+c] if x['la']=='Processus styloideus radii'][0]['p']).reshape(-1,4)[:,:3].mean(0);z=v[np.linalg.norm(v-(z+[0,0,9]),axis=1).argmin()];return mesh([cordon(c,q+[z],[7,7,6.5,6,5.5,5,4.6,4.4,4.4,5,7],[1.6]*9+[1.6,1.4],['radius'],('radius',z,5),libre=2)])
    if ty in('ECRL','ECRB'):
        D=Doigt(c,2 if ty=='ECRL' else 3);z=D.surf(0,.08,-1,1.5 if ty=='ECRL' else 1,0);return mesh([cordon(c,q+[z],[5,5]+[4.4]*(len(q)-2)+[4.5],[1.6,1.8]+[2]*(len(q)-2)+[1.8],CARP+MC,(D.os[0],z,3.4),libre=2)])
    if ty=='ECU':
        D=Doigt(c,5);z=D.cotes(0,.09,-1,0,-1);return mesh([cordon(c,q+[z],4,2.4,CARP+MC,(D.os[0],z,3),libre=2)])
    if ty in('EPL','APL','EPB'):
        D=Doigt(c,1);oss=CARP+MC+[o[:-3] for o in D.os]
        if ty=='APL':
            z=D.cotes(0,.08,1,0,0);return mesh([cordon(c,q+[z],[3,3.4,4.2,4.4,4.4,4.4,4.4,5],[1.6,2,2.2,2.4,2.4,2.4,2.4,2],oss,(D.os[0],z,3.2),libre=2)])
        if ty=='EPB':K=q+[D.surf(0,.65,-1,1.8,1.2),D.dos(1,1.2,1.1),D.surf(1,.15,-1,.8,.5)];return mesh([cordon(c,K,2.6,1.5,oss,(D.os[1],D.surf(1,.16,-1,.8,0),2.2),N=50,libre=2)])
        K=q+[D.surf(0,.7,-1,-2,1.4),D.dos(1,-1.6,1.4),D.surf(1,.5,-1,0,1.1),D.dos(2,0,1),D.surf(2,.16,-1,0,.5)];return mesh([cordon(c,K,3,1.7,oss,(D.os[2],D.surf(2,.18,-1,0,0),2.6),N=60,libre=2)])
    if ty=='COM':
        m={'F':('pronator_teres','flexor_carpi_radialis','flexor_carpi_ulnaris','flexor_digitorum_superficialis'),'E':('extensor_carpi_radialis_brevis','extensor_digitorum','extensor_carpi_ulnaris')}[r[0]];z=np.array([x for x in RELIEFS['humerus_'+c] if x['la']==('Epicondylus medialis humeri' if r[0]=='F' else 'Epicondylus lateralis humeri')][0]['p']).reshape(-1,4)[:,:3].mean(0);v=os_('humerus_'+c)[0];z=v[np.linalg.norm(v-(z+[0,-3,-2]),axis=1).argmin()];L=[]
        for x in m:
            b=VE[f'{x}_{c}/v'];d=z-b[np.argsort(np.linalg.norm(b-z,axis=1))[:80]].mean(0);d=d/np.linalg.norm(d);d=d*.5+np.array([0,0,.5]);d/=np.linalg.norm(d);u=bout(b,d,16);L.append(cordon(c,u+[z],[5,7,7,6],[2,2.4,2.4,2],['humerus','ulna','radius'],('humerus',z,6),N=110,libre=2))
        return mesh(L)
    if ty=='PT':
        b=VE[f'pronator_teres_{c}/v'];R_=os_('radius_'+c);d=np.array([-1,0,-1.]) if c=='dx' else np.array([1,0,-1.]);d/=np.linalg.norm(d);u=bout(b,d,14);i=R_[2].query(u[-1]+[0,0,-3])[1];z=R_[0][i];return mesh([cordon(c,u+[z],[5,8,8,8],[1.5,2.2,2.2,1.6],['radius'],('radius',z,6.5),N=130,libre=2)])
    # petits muscles : ventre -> base de la phalange proximale ou capuchon des extenseurs
    d,rad,hood=int(r[1]),int(r[2]),int(r[3]);D=Doigt(c,d);b=VE[f'{r[0]}_{c}/v'];z=D.cotes(1,.14,rad,0,0);dd=D.cotes(1,.05,rad,1.5,0)-b.mean(0);dd/=np.linalg.norm(dd);u=bout(b,dd,8 if 'lumb' not in r[0] else 6);oss=[o[:-3] for o in D.os]+MC
    fin=hood==2;s=(2.0,1.1) if fin else (3.4,1.4) if hood else (4.2,1.6)
    if hood:
        K=u+[D.cotes(1,.0,rad,1.3,1.5 if fin else -.5),D.cotes(1,.25,rad,.8,0 if fin else -1),D.surf(1,.55,-1,rad*3.2,.9)];L=[cordon(c,K,s[0],s[1],oss,N=45,libre=2)]
        if not fin:L.append(cordon(c,u+[D.cotes(1,.0,rad,1.2,0),z],s[0],s[1],oss,(D.os[1],z,2),N=45,libre=2))
    else:L=[cordon(c,u+[D.cotes(1,.02,rad,1.2,1.5),z],s[0],s[1],oss,(D.os[1],z,2.6),N=60,libre=2)]
    return mesh(L)
J={'FCU':'flexor_carpi_ulnaris','FCR':'flexor_carpi_radialis','FPL':'flexor_pollicis_longus','BR':'brachioradialis','ECRL':'extensor_carpi_radialis_longus','ECRB':'extensor_carpi_radialis_brevis','ECU':'extensor_carpi_ulnaris','EDM':'extensor_digiti_minimi','EI':'extensor_indicis','EPL':'extensor_pollicis_longus','EPB':'extensor_pollicis_brevis','APL':'abductor_pollicis_longus','PT':'pronator_teres','COM:F':'flexorius_communis','COM:E':'extensorius_communis',**{f'FDP:{d}':f'flexor_digitorum_profundus_{d}' for d in(2,3,4,5)},**{f'FDS:{d}':f'flexor_digitorum_superficialis_{d}' for d in(2,3,4,5)},**{f'ED:{d}':f'extensor_digitorum_{d}' for d in(2,3,4,5)}}
for m,d,rd,h in(('abductor_pollicis_brevis',1,1,0),('flexor_pollicis_brevis',1,1,0),('adductor_pollicis',1,-1,0),('abductor_digiti_minimi_manus',5,-1,0),('flexor_digiti_minimi_brevis_manus',5,-1,0),('interosseus_dorsalis_manus_1',2,1,1),('interosseus_dorsalis_manus_2',3,1,1),('interosseus_dorsalis_manus_3',3,-1,1),('interosseus_dorsalis_manus_4',4,-1,1),('interosseus_palmaris_1',2,-1,1),('interosseus_palmaris_2',4,1,1),('interosseus_palmaris_3',5,1,1),('lumbricalis_manus_1',2,1,2),('lumbricalis_manus_2',3,1,2),('lumbricalis_manus_3',4,1,2),('lumbricalis_manus_4',5,1,2)):J[f'X:{m}:{d}:{rd}:{h}']=m
if __name__=='__main__':
    import os,traceback
    def f(a):
        try:return faire(a)
        except Exception:return traceback.format_exc()
    globals()['f']=f;A=[(c,k) for c in('dx','sn') for k in J if len(sys.argv)<2 or any(k.startswith(q) for q in sys.argv[1:])];O=dict(np.load('/tmp/mus/tendons_ma.npz')) if os.path.exists('/tmp/mus/tendons_ma.npz') else {}
    import multiprocessing as mp
    with mp.get_context('fork').Pool(4) as P:R=P.map(f,A,1)
    for (c,k),r in zip(A,R):
        if isinstance(r,str):print(c,k,r[-300:]);continue
        v,t,q,nc=r;O[f'tendo_{J[k]}_{c}/v']=v;O[f'tendo_{J[k]}_{c}/t']=t;print(k[:24],c,len(v),'%.2f'%q,'' if nc==1 else f'*** {nc} morceaux',end=' | ')
    np.savez('/tmp/mus/tendons_ma.npz',**O)
