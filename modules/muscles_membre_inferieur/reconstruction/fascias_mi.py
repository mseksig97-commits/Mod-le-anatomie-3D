"""Fascias, cloisons, tractus iliotibial, aponévrose plantaire et rétinaculums du membre inférieur : nappes calculées sur l'enveloppe des muscles relevés et des tendons. Étendues et épaisseurs choisies."""
import sys,os,json,numpy as np
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,'/tmp/mus')
import fascias as F0
from fascias import maille,epaissir,lisse_m,lisse_o,nd,D
import mailler_mi as MM
from mailler_tr import modele2
from tendons_pi import Orteil,os_,W,VE,RELIEFS,TR,SES,os_pt,med
import fascias_av as FA
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
M=dict(VE)
for f in('tendons_mi','tendons_pi'):
    q=np.load(f'/tmp/mus/{f}.npz');M.update({k:q[k].astype(float) for k in q.files if k.endswith('/v')})
FA.M=M
_L=np.load('/tmp/ep/lisse.npz')
def V(n):return _L[n+'/v'].astype(float)
def lab(r,c,a,b):
    A=np.load(f'/tmp/mus/n_{r}{c}.npz');x0,x1,y0,y1,z0,z1=map(int,A['zone']);N=list(A['noms']);return A['W'][a-z0:b-z0],A['O'][a-z0:b-z0],N,np.array([a,y0,x0],float)
def env2(u,r,pad):
    e=np.pad(u,((0,0),(pad,pad),(pad,pad)));q=np.stack([nd.distance_transform_edt(~k,sampling=.66)<r for k in e]);q=np.stack([nd.distance_transform_edt(k,sampling=.66)>r for k in q])|e
    q=np.stack([nd.binary_fill_holes(k) for k in q]);g=np.stack([nd.distance_transform_edt(~k,sampling=.66)-nd.distance_transform_edt(k,sampling=.66) for k in q]).astype('f4');return nd.gaussian_filter(g,(7,4,4),mode='nearest')-.7
def poser(os2):F0.modele=lambda p,c:modele2(p,c,os2)
def limite(m):  # seul le grand morceau de la jambe
    return m
def lata(c):
    a,b=1935,2196;w,O,N,o=lab('cu',c,a,b);u=lisse_m(w>0,1.6);i=[N.index(k)+1 for k in('VL','VI','VM')];cu=O&nd.binary_dilation(np.isin(w,i),iterations=6);l,_=nd.label(O);k=np.unique(l[cu]);u|=np.isin(l,k[k>0]);p=48
    g=env2(u,24,p);poser(['os_coxae','femur','tibia']);v,t=maille((g<1.5)&(g>.2),o-[0,p,p],c,g,.85);return v,t
def cruris(c):
    a,b=2275,2556;w,O,N,o=lab('ja',c,a,b);u=lisse_m(w>0,1.4)|O;p=40;g=env2(u,16,p);poser(['tibia','fibula','talus','calcaneus']);return maille((g<1.5)&(g>.2),o-[0,p,p],c,g,.85)
def cloison(c,r,a,b,A,B,oss,cote_=None,env=24,dmax=5.5):
    w,O,N,o=lab(r,c,a,b);i=lambda n:lisse_m(np.isin(w,[N.index(q)+1 for q in n]),1.6);x,y=i(A),i(B);d1,d2=D(x),D(y);g=env2(lisse_m(w>0,1.6)|O,env,30)[:,30:-30,30:-30]
    m=(np.abs(d1-d2)<.75)&(d1<dmax)&(g<0)&(D(O)>.2);poser(oss);return maille(m,o,c,nd.gaussian_filter(d1-d2,1.5),0,mini=250)
CU=['os_coxae','femur','tibia'];JA=['tibia','fibula','talus','calcaneus']
CL=dict(sfl=('cu',1960,2180,['VL','VI'],['BFL','BFS','GMA'],CU),sfm=('cu',1960,2125,['VM','VI'],['AL','AM','AB'],CU),sca=('ja',2300,2500,['TA','EDL','EHL'],['FL','FB'],JA),scp=('ja',2300,2520,['FL','FB'],['SOL','FHL','GL'],JA),scd=('ja',2330,2530,['SOL','GM','GL','PLA'],['FHL','FDL','TP','POP'],JA))
def nappe_normales(v,t):return FA.normales(v,t)
def tractus(c,F):
    """bande latérale du fascia lata, du tenseur et du grand fessier au tubercule du tibia ; largeur choisie"""
    g=-1. if c=='dx' else 1.;v,t=F;v=v.astype(float);n=nappe_normales(v,t);T=cKDTree(v)
    tf=M[f'tensor_fasciae_latae_{c}/v'];gm=M[f'gluteus_maximus_{c}/v'];z0=np.quantile(tf[:,2],.12);h=tf[np.abs(tf[:,2]-z0)<3];A=h[np.argsort(-g*h[:,0])[:40]].mean(0)
    f=os_('tibia_'+c)[0];ge=np.array([x for x in RELIEFS['tibia_'+c] if x['la']=='Tuberculum tractus iliotibialis'][0]['p']).reshape(-1,4)[:,:3].mean(0);ep=np.array([x for x in RELIEFS['femur_'+c] if x['la']=='Epicondylus lateralis ossis femoris'][0]['p']).reshape(-1,4)[:,:3].mean(0)
    zb=v[:,2].min();zt=v[:,2].max()-4;fem=os_('femur_'+c)[0];n_=70;Z=np.linspace(A[2],ge[2],n_);C=[];L=[]
    for z in Z:
        s=v[np.abs(v[:,2]-np.clip(z,zb+2,zt))<2];ce=np.array([(s[:,0].min()+s[:,0].max())/2,(s[:,1].min()+s[:,1].max())/2])
        C.append(ce);L.append(s)
    C=nd.gaussian_filter1d(np.array(C),4,axis=0);W_=np.interp(Z,[ge[2],ge[2]+25,ep[2]+20,(A[2]+ep[2])/2,A[2]],[13,20,30,44,46]);G=np.zeros((n_,26,3));y0=A[1]
    # angle du milieu de la bande : du tenseur vers le côté latéral pur puis vers le tubercule
    for i,z in enumerate(Z):
        f_=(A[2]-z)/(A[2]-ge[2]);r=np.interp(f_,[0,.15,.6,.85,1],[1,1,1,1,1]);ym=np.interp(f_,[0,.2,.7,.88,1],[A[1]+10,C[i][1]+2,C[i][1]+4,ep[1]-6,ge[1]]);s=np.linspace(-.5,.5,26)*W_[i]
        q=L[i];q=q[g*(q[:,0]-C[i][0])>0]
        for j,d in enumerate(s):
            k=np.argsort(np.abs(q[:,1]-(ym+d)))[:4];G[i,j]=[q[k,0].mean()+g*1.1,ym+d,z]
    bas=Z<zb+4  # sous le fascia relevé : sur l'épicondyle puis droit au tubercule
    if bas.any():
        i0=np.where(bas)[0][0]-1;P0=G[i0];K=os_('tibia_'+c);e=np.linspace(-.5,.5,26)
        E=ep+np.array([g*3.0,0,0])+np.stack([0*e,e*W_[np.abs(Z-ep[2]).argmin()],0*e],1);H=np.array([K[0][K[2].query(ge+[0,d*13,0])[1]] for d in e]);z1,z2,z3=P0[0,2],ep[2],ge[2]
        for i in range(i0+1,n_):
            z=Z[i]
            if z>z2:f_=(z1-z)/(z1-z2);G[i]=P0*(1-f_)+E*f_
            else:f_=(z2-z)/(z2-z3);G[i]=E*(1-f_)+H*f_
    G=nd.gaussian_filter(G,(2.5,1.5,0),mode='nearest')
    from fascias_tr import grille,ecarter
    from tendons import pousser
    v2,t2=grille(G)
    for _ in range(3):
        for b in('femur_','tibia_'):
            a,nn,TT=os_(b+c);d,i=TT.query(v2);s=((v2-a[i])*nn[i]).sum(1);k=(s<.7)&(d<10);v2[k]+=(.7-s[k])[:,None]*nn[i[k]]
        VL=M[f'vastus_lateralis_{c}/v'];v2=lisse_o(v2,t2,6)[0]
    return v2.astype('f4'),t2.astype('i4')
def glutea(c):
    A=np.load(f'/tmp/mus/n_cu{c}.npz');N=list(A['noms']);W_=A['W'];z0=int(A['zone'][4]);m=W_==N.index('GME')+1;s=F0.boite(m);m=lisse_m(m[s],2.);w=W_[s];o=np.array([A['zone'][4],A['zone'][2],A['zone'][0]],float)+[q.start for q in s];h=nd.gaussian_filter(np.pad(m,10).astype('f4'),3)[10:-10,10:-10,10:-10]>.4;f=D(h);autre=nd.binary_dilation(np.isin(w,[N.index(k)+1 for k in('GMA','TFL','GMI')]),iterations=3)|(D(A['O'][s])<1.5)
    # côté superficiel : rien du même muscle en dehors
    x=np.arange(h.shape[2]);X=h.any(1);sh=(f>.2)&(f<1.5);cy=np.array([np.argwhere(q).mean(0) if q.any() else [np.nan]*2 for q in A['O'][s]]);cx=nd.gaussian_filter1d(np.nan_to_num(cy[:,1],nan=np.nanmean(cy[:,1])),10);c0=nd.gaussian_filter1d(np.nan_to_num(cy[:,0],nan=np.nanmean(cy[:,0])),10);yy,xx=np.mgrid[:h.shape[1],:h.shape[2]]
    ctr=np.array([np.argwhere(q).mean(0) if q.any() else [np.nan]*2 for q in h]);ctr=np.where(np.isnan(ctr),np.nanmean(ctr,0),ctr);ctr=nd.gaussian_filter1d(ctr,10,axis=0);g=-1 if c=='dx' else 1
    for z in range(len(h)):sh[z]&=((xx-ctr[z,1])*g*.75-(yy-ctr[z,0])*.66>0)
    sh&=~autre;poser(['os_coxae','femur','os_sacrum']);return maille(sh,o,c,nd.gaussian_filter(f-D(~h),1),.85,mini=800,n=30)
def plantaris(c):
    D_={i:Orteil(c,i) for i in(1,2,3,4,5)};n=D_[2].n[0]+D_[3].n[0]+D_[4].n[0];n/=np.linalg.norm(n);z=[x for x in RELIEFS['calcaneus_'+c] if x['la']=='Processus medialis tuberis calcanei'][0];f=np.array(z['p']).reshape(-1,4)[:,:3].mean(0);f=os_pt('calcaneus',c,f+n*4);T={i:D_[i].J[1] for i in D_};b=(T[2]+T[3])/2;a=b-f;a-=(a@n)*n;L=np.linalg.norm(a);a/=L;u=np.cross(a,n);u*=np.sign((T[1]-T[5])@u)
    P=np.concatenate([M[f'tendo_flexor_digitorum_{k}_{c}/v'] for k in('longus','brevis')]+[M[f'{k}_{c}/v'] for k in('flexor_digitorum_brevis','lumbricales_pedis','quadratus_plantae')]+[os_(f'os_metatarsi_{i}_{c}')[0] for i in D_]+[os_('calcaneus_'+c)[0]]);s=(P-f)@a;l=(P-f)@u;P=P[(s>-14)&(s<L+20)];r1,r5=(T[1]-f)@u-4,(T[5]-f)@u+2;TN=cKDTree(P)
    TH=cKDTree(np.concatenate([M[f'{k}_{c}/v'] for k in('abductor_hallucis','abductor_digiti_minimi_pedis')]))
    def garde(v):
        q=v-f;s=(q@a)/L;l=q@u;k=np.clip((s-.15)/.85,0,1)**1.2;hi=9+(r1-9)*k;lo=-9+(r5+9)*k;x=np.array([(T[i]-f)@u for i in(5,4,3,2,1)]);fente=(s>.84)&(np.abs(l[:,None]-(x[1:]+x[:-1])/2).min(1)<(s-.84)*16)
        return (s>.0)&(s<1.02)&(l<hi)&(l>lo)&((garde.N@n)>.3)&~fente
    return FA.enveloppe(P,P.min(0),P.max(0),10,1.8,1.0,garde,n=35)
AXE={}
def cadre(c):
    t=os_('tibia_'+c)[0];d=t[t[:,2]<t[:,2].min()+22];h=t[(t[:,2]>t[:,2].min()+80)&(t[:,2]<t[:,2].min()+95)];a=d.mean(0)-h.mean(0);a/=np.linalg.norm(a);f=os_('fibula_'+c)[0];l=f[f[:,2]<f[:,2].min()+22].mean(0)-d.mean(0);l-=(l@a)*a;l/=np.linalg.norm(l);n=np.cross(a,l);n*=-np.sign(n[1]);return a,l,n,d.mean(0)
def nuage(c,noms,z0,z1):
    P=np.concatenate([os_(f'{b}_{c}')[0] if f'{b}_{c}/v' in _L.files else M[f'{b}_{c}/v'] for b in noms]);return P[(P[:,2]>z0)&(P[:,2]<z1)]
OSC=['tibia','fibula','talus','calcaneus','os_naviculare','os_cuboideum','os_cuneiforme_mediale','os_cuneiforme_intermedium','os_cuneiforme_laterale']
def pt(b,c,la):return np.array([x for x in RELIEFS[f'{b}_{c}'] if x['la']==la][0]['p']).reshape(-1,4)[:,:3].mean(0)
def bande(c,K,h,noms,r=7,niv=1.1,n=25):
    """bande de largeur h le long d'une ligne de points K, sur l'enveloppe des pièces nommées"""
    K=np.array(K,float);d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))];x=np.linspace(0,d[-1],60);C=np.stack([np.interp(x,d,K[:,i]) for i in range(3)],1);lo,hi=C.min(0)-26,C.max(0)+26;P=np.concatenate([os_(f'{b}_{c}')[0] if f'{b}_{c}/v' in _L.files else M[f'{b}_{c}/v'] for b in noms]);P=P[((P>lo)&(P<hi)).all(1)];T=cKDTree(C);o=P.mean(0)
    from scipy.interpolate import PchipInterpolator
    def garde(v):
        v=np.asarray(v);nn=garde.N;e,i=T.query(v);tg=np.gradient(C,axis=0)[i];tg/=np.linalg.norm(tg,axis=1,keepdims=True);w=v-C[i];w=w-(w*nn).sum(1,keepdims=True)*nn;s=(w*tg).sum(1);l=np.linalg.norm(w-s[:,None]*tg,axis=1);hors=((C[i]-CI[i])*nn).sum(1)>0
        return (l<h/2)&(e<22)&~(((i==0)|(i==59))&(np.abs(s)>1.5))&hors
    CI=C*0+o;return FA.enveloppe(P,lo,hi,r,1.5,niv,garde,n=n)
def surf_env(P,o,d):
    """point de l'enveloppe le plus avancé depuis o dans la direction d"""
    w=P-o;d=d/np.linalg.norm(d);s=w@d;l=np.linalg.norm(w-s[:,None]*d,axis=1);k=l<4;return o+d*(s[k].max()+1 if k.any() else 20)
TA_=['tendo_tibialis_anterior','tendo_extensor_hallucis_longus','tendo_extensor_digitorum_longus_et_fibularis_tertius'];TL=['tendo_fibularis_longus','tendo_fibularis_brevis'];TMd=['tendo_tibialis_posterior','tendo_flexor_digitorum_longus','tendo_flexor_hallucis_longus']
def retinac(c,k):
    a,l,n,o=cadre(c);noms=OSC+TA_+TL+TMd+['extensor_digitorum_longus_et_fibularis_tertius','fibularis_brevis'];P=np.concatenate([os_(f'{b}_{c}')[0] if f'{b}_{c}/v' in _L.files else M[f'{b}_{c}/v'] for b in noms]);ml,mm=pt('fibula',c,'Malleolus lateralis'),pt('tibia',c,'Malleolus medialis')
    arc=lambda o,A:[surf_env(P,o,np.cos(t)*l+np.sin(t)*n) for t in np.radians(A)]
    if k=='ext_sup':q=o-a*22;return bande(c,arc(q,np.arange(0,181,12)),24,noms)
    if k=='flex':
        ca=os_pt('calcaneus',c,pt('calcaneus',c,'Sustentaculum tali')+med(c)*4-n*24+a*12);q=(mm+ca)/2;K=[mm];
        for f in(.25,.5,.75):p=mm*(1-f)+ca*f;K.append(surf_env(P,p-med(c)*12,med(c)))
        return bande(c,K+[ca],26,noms,r=9)
    if k=='fib_sup':
        t=os_('calcaneus_'+c)[0];ca=os_pt('calcaneus',c,ml-n*26+a*18);K=[ml-n*2]
        for f in(.3,.55,.8):p=ml*(1-f)+ca*f;K.append(surf_env(P,p-l*8,l-n*.3))
        return bande(c,K+[ca],12,noms,r=6)
    if k=='fib_inf':
        tr=pt('calcaneus',c,'Trochlea fibularis');u=np.array([0,0,1.])
        v=os_('calcaneus_'+c)[0];h=v[(np.abs((v-tr)@n)<4)];hi=os_pt('calcaneus',c,tr+u*11+l*6);lo=os_pt('calcaneus',c,tr-u*13+l*6);K=[hi]+[surf_env(P,hi*(1-f)+lo*f-l*8,l) for f in(.25,.5,.75)]+[lo];return bande(c,K,9,noms,r=6)
    if k=='ext_inf':
        ca=os_pt('calcaneus',c,pt('calcaneus',c,'Processus anterior calcanei')+l*20);t=os_('talus_'+c)[0];mi=pt('talus',c,'Collum ossis tali');K0=[ca];
        g=surf_env(P,mi+a*4,n+l*.1-a*0);K0+=[surf_env(P,ca*.5+mi*.5,l*.6+n),g];hm=mm+n*6;na=pt('os_naviculare',c,'Tuberositas ossis navicularis')+a*8
        L=[bande(c,K0,14,noms,r=8)]
        L.append(bande(c,[g,surf_env(P,mi*.4+hm*.6-n*6,n-l*.7),hm],10,noms,r=8));L.append(bande(c,[g,surf_env(P,mi*.4+na*.6,n-l*.7),na],10,noms,r=8));return L
def un(a):
    c,k=a;R=[]
    try:
        if k=='lata':
            F=lata(c);F=FA.couvrir(c,*F);R=[(f'fascia_lata_{c}',*F),(f'tractus_iliotibialis_{c}',*tractus(c,F))]
        elif k=='cruris':R=[(f'fascia_cruris_{c}',*FA.couvrir(c,*cruris(c)))]
        elif k in CL:R=[({'sfl':'septum_intermusculare_femoris_laterale','sfm':'septum_intermusculare_femoris_mediale','sca':'septum_intermusculare_cruris_anterius','scp':'septum_intermusculare_cruris_posterius','scd':'fascia_cruris_lamina_profunda'}[k]+'_'+c,*cloison(c,*CL[k]))]
        elif k=='glutea':R=[(f'aponeurosis_glutea_{c}',*glutea(c))]
        elif k=='plantaris':R=[(f'aponeurosis_plantaris_{c}',*plantaris(c))]
        else:
            x=retinac(c,k);nm={'ext_sup':'retinaculum_extensorum_superius_pedis','ext_inf':'retinaculum_extensorum_inferius_pedis','flex':'retinaculum_flexorum_pedis','fib_sup':'retinaculum_fibularium_superius','fib_inf':'retinaculum_fibularium_inferius'}[k]
            if isinstance(x,list):
                v=np.concatenate([p for p,_ in x]);n=np.cumsum([0]+[len(p) for p,_ in x]);t=np.concatenate([q+m for (_,q),m in zip(x,n)]);x=(v,t)
            R=[(f'{nm}_{c}',*x)]
    except Exception:
        import traceback;print('ECHEC',k,c,traceback.format_exc()[-700:],flush=True)
    return R
EPA=dict(fascia_lata=.8,tractus=1.9,fascia_cruris_lamina=.6,fascia_cruris=.7,septum=.8,aponeurosis_glutea=.8,aponeurosis_plantaris=2.2,retinaculum=1.2)
if __name__=='__main__':
    K=['lata','cruris']+list(CL)+['glutea','plantaris','ext_sup','ext_inf','flex','fib_sup','fib_inf'];K=[k for k in K if len(sys.argv)<2 or k in sys.argv[1:]]
    with ProcessPoolExecutor(4) as Q:R=[x for r in Q.map(un,[(c,k) for k in K for c in('dx','sn')]) for x in r]
    p='/tmp/mus/nappes_mi.npz';O=dict(np.load(p)) if len(sys.argv)>1 and os.path.exists(p) else {};E={}
    for n,v,t in R:O[n+'/v'],O[n+'/t']=np.asarray(v,'f4'),np.asarray(t,'i4');print(n,len(v),v.min(0).round(),v.max(0).round())
    for n in [k[:-2] for k in O if k.endswith('/v')]:E[n+'/v'],E[n+'/t']=epaissir(O[n+'/v'],O[n+'/t'],[EPA[k] for k in EPA if n.startswith(k)][0])
    np.savez(p,**O);np.savez('/tmp/mus/fascias_mi.npz',**E)
