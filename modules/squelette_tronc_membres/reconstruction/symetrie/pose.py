"""Étape 3 : cinq lombaires et position anatomique du membre supérieur droit. os2.npz -> os3.npz, joints.npz
Chaque articulation est une rotation (centre, axe, angle) appliquée des doigts vers l'épaule."""
import numpy as np,re,json
from scipy.spatial import cKDTree as K
from scipy.optimize import least_squares
RAD=np.radians;u_=lambda a:np.asarray(a,float)/np.linalg.norm(a)
def rot(a,th):
    a=u_(a);k=np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]]);return np.eye(3)+np.sin(th)*k+(1-np.cos(th))*k@k
CARPE=['os_scaphoideum','os_lunatum','os_triquetrum','os_pisiforme','os_trapezium','os_trapezoideum','os_capitatum','os_hamatum']
def ajuste(mob,fixe,ft,ref,c,lim=(4.,3.),n=500):
    """petit déplacement rigide (rotation en degrés, translation en mm) qui rend aux points mob, autour de c, leur interligne de départ ref face à la surface fixe"""
    import sys;sys.path[:0]=['/tmp/mu']
    import open3d as o3d
    from champ import scene
    sc=scene([(fixe,ft)]);i=np.random.default_rng(0).choice(len(mob),min(n,len(mob)),replace=False);p=mob[i];r=ref[i]
    def T(x):w=np.radians(x[:3]);t=np.linalg.norm(w)+1e-12;return rot(w/t,t) if t>1e-9 else np.eye(3)
    def f(x):
        q=(p-c)@T(x).T+c+x[3:];s=sc.compute_signed_distance(o3d.core.Tensor(q.astype('f4'))).numpy();e=s-r;return np.r_[np.where(s<.6,3*(s-.6)+np.minimum(e,0),e)/np.sqrt(len(p))*3,x[:3]/lim[0]*.5,x[3:]/lim[1]*.5]
    x=min((least_squares(f,x0,diff_step=1e-2,x_scale=1.,loss='soft_l1') for x0 in(np.full(6,.05),np.array([.05,.05,.05,0,0,1.]),np.array([.05,.05,.05,0,0,-1.]))),key=lambda q:q.cost).x;return T(x),x
def sdist(p,v,t):
    import sys;sys.path[:0]=['/tmp/mu']
    import open3d as o3d
    from champ import scene
    k=(id(v),id(t))
    if k not in _C:_C[k]=(scene([(v,t)]),v,t)
    return _C[k][0].compute_signed_distance(o3d.core.Tensor(np.asarray(p,'f4'))).numpy()
_C={}
def main():
    d=dict(np.load('os2.npz'));B={k[:-2]:d[k].astype(float) for k in d if k.endswith('_dx/v') or k.endswith('/v') and not k.endswith('_sn/v')}
    g=lambda n:B[n+'_dx']
    # --- cinq lombaires : la troisième est retirée, tout ce qui est plus bas remonte
    corps=lambda n:(lambda v:v[(v[:,1]<np.percentile(v[:,1],45))&(np.abs(v[:,0])<18)].mean(0))(B[n]);S=corps('vertebra_lumbalis_3')-corps('vertebra_lumbalis_4');S[0]=0;print('remontée',S.round(1))
    BAS=re.compile('vertebra_lumbalis_[456]|os_sacrum|os_coccygis|os_coxae|femur|patella|tibia|fibula|talus|calcaneus|os_navi|os_cunei|os_cuboi|metatarsi|pedis|hallucis')
    bas=[n for n in B if BAS.search(n)]
    for n in bas:B[n]=B[n]+S
    # --- doigts
    J=[];mains=[n for n in B if n.endswith('_dx') and re.search('manus|metacarpi|sesamoideum_(pol|ind)|^os_('+'|'.join(c[3:] for c in CARPE)+')',n)]
    def tourne(nom,c,a,th,dist):
        R=rot(a,th);J.append(dict(nom=nom,c=np.asarray(c,float),R=R,a=u_(a),th=th,dist=dist))
        for n in dist:B[n]=(B[n]-c)@R.T+c
        print(nom,round(float(np.degrees(th)),1),'°',flush=True)
    def axe(v,vers):                                             # axe long, orienté vers le bout distal ; extrémités
        c=v.mean(0);a=np.linalg.svd((v-c)[::5],full_matrices=False)[2][0];a=a if a@vers>0 else -a;s=(v-c)@a;L=np.ptp(s);p=v[s<s.min()+.18*L].mean(0);q=v[s>s.max()-.18*L].mean(0);return u_(q-p),p,q
    for r in range(1,6):
        ch=[f'os_metacarpi_{r}_dx',f'phalanx_proximalis_manus_{r}_dx']+([f'phalanx_media_manus_{r}_dx'] if r>1 else [])+[f'phalanx_distalis_manus_{r}_dx'];ch0=ch
        vers=B[ch[-1]].mean(0)-B[ch[0]].mean(0)
        for i in range(len(ch)-2,-1,-1):                          # distal d'abord
            # cumul : l'orientation du segment distal est ramenée sur celle du segment proximal, à 6 degrés près
            a1,_,q=axe(B[ch[i]],B[ch[i+1]].mean(0)-B[ch[i]].mean(0));a2,p2,_=axe(B[ch[i+1]],B[ch[i+1]].mean(0)-B[ch[i]].mean(0));ang=np.arccos(np.clip(a1@a2,-1,1));res=RAD(6 if r>1 else 10)
            if ang>res:
                dist=ch[i+1:]+([n for n in mains if 'sesamoideum' in n and i==0 and ((r==1)==('pollicis' in n)) and (r==1 or r==2)] if 0 else []);tourne(f'doigt {r} art. {i+1}',q,np.cross(a2,a1),ang-res,dist)
    # --- poignet : 3e métacarpien dans l'axe du radius
    rv=g('radius');a_r,rp,rq=axe(rv,B['os_capitatum_dx'].mean(0)-rv.mean(0));a_m,_,_=axe(B['os_metacarpi_3_dx'],B['phalanx_proximalis_manus_3_dx'].mean(0)-B['os_metacarpi_3_dx'].mean(0));c=B['os_capitatum_dx'][np.argsort((B['os_capitatum_dx']-rq)@a_r)[:len(B['os_capitatum_dx'])//4]].mean(0)
    tourne('poignet',c,np.cross(a_m,a_r),np.arccos(a_m@a_r),mains)
    # --- axe du coude : surface de révolution commune à la trochlée et au capitulum
    h,ul,ra=g('humerus'),g('ulna'),g('radius');fu=h[K(ul).query(h)[0]<3.5];fr=h[K(ra).query(h)[0]<4.];fu=fu[fu[:,2]<h[:,2].min()+32];print('points articulaires',len(fu),len(fr))
    HT=d['humerus_dx/t'];su=sdist(ul,h,HT);iu=np.flatnonzero(su<4.);sr=sdist(ra,h,HT);ir=np.flatnonzero(sr<5.);sn=sdist(ra,ul,d['ulna_dx/t']);print('interligne de départ : ulna',su.min().round(1),'radius',sr.min().round(1),'radio-ulnaire',sn.min().round(1))
    P=[fu[::max(1,len(fu)//500)],fr[::max(1,len(fr)//500)]];c0=(fu.mean(0)+fr.mean(0))/2;a0=u_(fr.mean(0)-fu.mean(0));e1=u_(np.cross(a0,[0,0,1]));e2=np.cross(a0,e1)
    def cout(x,det=False):
        a=u_(a0+x[0]*e1+x[1]*e2);c=c0+x[2]*e1+x[3]*e2;R=[]
        for p in P:
            s=(p-c)@a;r=np.linalg.norm(p-c-s[:,None]*a,axis=1);A=np.vander((s-s.mean())/10,5);R.append(r-A@np.linalg.lstsq(A,r,rcond=None)[0])
        return (a,c) if det else np.r_[np.concatenate(R),.02*x[2:],.5*x[:2]]
    best=min((least_squares(cout,[0,0,i,j],loss='soft_l1',f_scale=.4) for i in(-8,0,8) for j in(4,12,18)),key=lambda q:q.cost);aE,cE=cout(best.x,True);print('axe du coude',aE.round(2),cE.round(1),'résidu',round(float(np.sqrt(np.mean(best.fun**2))),2))
    # --- pronation-supination : centre de la tête du radius -> centre de la tête de l'ulna
    tr=ra[(ra-rp)@a_r<8];cR=tr.mean(0);a_u,up,uq=axe(ul,rq-rp);tu=ul[(ul-uq)@a_u>-2];cU=tu.mean(0);aP=u_(cU-cR)
    lat=aE if aE[0]<0 else -aE
    a_h,hp,hq=axe(h,ul.mean(0)-h.mean(0));perp=lambda v,a:u_(v-(v@a)*a)
    # vecteur radial : de la tête de l'ulna vers le bout distal du radius
    vr=perp(rq-cU,aP);vt=perp(lat,aP);th=np.arctan2(np.cross(vr,vt)@aP,vr@vt);tourne('supination',cR,aP,th,['radius_dx']+mains)
    # --- coude : extension complète
    f1,f2=perp(a_h,aE),perp(a_u,aE);th=np.arctan2(np.cross(f2,f1)@aE,f2@f1);print('flexion de départ',round(float(np.degrees(th)),1));av=['ulna_dx','radius_dx']+mains
    tourne('coude',cE,aE,th*(1-FLEX/abs(np.degrees(th))),av)
    def bouge(nom,c,R,t,dist):                                   # rotation + petite translation
        J.append(dict(nom=nom,c=np.asarray(c,float),R=R,t=t,dist=dist))
        for n in dist:B[n]=(B[n]-c)@R.T+c+t
    R,x=ajuste(B['ulna_dx'][iu],h,HT,su[iu],cE);bouge('réglage ulna',cE,R,x[3:],av);print('réglage ulna',x.round(1),'-> interligne',sdist(B['ulna_dx'],h,HT).min().round(1))
    cu=B['ulna_dx'][K(ul).query(cU[None],k=50)[1][0]].mean(0);pr=B['radius_dx'][ir]
    def fr_(x):
        w=np.radians(x[:3]);t=np.linalg.norm(w)+1e-12;q=(pr[::3]-cu)@rot(w/t,t).T+cu;s=sdist(q,h,HT);z=(B['radius_dx'][sn<4][::5]-cu)@rot(w/t,t).T+cu;s2=sdist(z,B['ulna_dx'],d['ulna_dx/t']);return np.r_[np.where(s<.8,3*(s-.8),0)/8,(s-sr[ir][::3])/8,np.where(s2<.6,3*(s2-.6),0)/8,x*.05]
    k1=u_(np.cross(aP_:=u_(B['radius_dx'][ir].mean(0)-cu),[0,1.,0]));k2=np.cross(aP_,k1);zi=np.flatnonzero(sdist(ra,ul,d['ulna_dx/t'])<8)[::4]
    UL=B['ulna_dx']
    def pos(x,v):w=np.radians(x[0]*k1+x[1]*k2);t=np.linalg.norm(w)+1e-12;return (v-cu)@rot(w/t,t).T+cu+x[2]*aP_
    def fr_(x):
        s=sdist(pos(x,pr[::2]),h,HT);z=sdist(pos(x,B['radius_dx'][zi]),UL,d['ulna_dx/t']);return np.r_[(np.sort(s)[:len(s)//3]-np.sort(sr[ir][::2])[:len(s)//3])/10,2*np.minimum(s-1,0)/4,np.minimum(z-.4,0)/3,np.array(x)*[.08,.08,.08]]
    x=min((least_squares(fr_,x0,diff_step=1e-2) for x0 in([.1,.1,.1],[2,.1,.1],[-2,.1,.1],[.1,2,.1],[.1,-2,.1])),key=lambda q:q.cost).x;w=np.radians(x[0]*k1+x[1]*k2);bouge('réglage radius',cu,rot(w,np.linalg.norm(w)),x[2]*aP_,['radius_dx']+mains);print('réglage radius',x.round(1),'-> interligne',sdist(B['radius_dx'],h,HT).min().round(1),'radio-ulnaire',sdist(B['radius_dx'],B['ulna_dx'],d['ulna_dx/t']).min().round(1))
    # --- cheville : plante du pied à plat
    ta,ti=g('talus'),g('tibia');sT=sdist(ta,ti,d['tibia_dx/t']);it=np.flatnonzero(sT<4.);tp=ta[it];tp=tp[::max(1,len(tp)//800)];a0=np.array([-1.,0,0]);c0=tp.mean(0)-[0,0,18];e1,e2=np.array([0,1.,0]),np.array([0,0,1.])
    def ct(x,det=False):
        a=u_(a0+x[0]*e1+x[1]*e2);c=c0+x[2]*e1+x[3]*e2
        if det:return a,c
        s=(tp-c)@a;r=np.linalg.norm(tp-c-s[:,None]*a,axis=1);A=np.vander((s-s.mean())/10,4);return np.r_[r-A@np.linalg.lstsq(A,r,rcond=None)[0],.3*x[:2],.02*x[2:]]
    q=least_squares(ct,[0,0,0,0],loss='soft_l1',f_scale=.4);aC,cC=ct(q.x,True);pied=[n for n in B if n.endswith('_dx') and re.search('talus|calcaneus|os_navi|os_cunei|os_cuboi|metatarsi|pedis|hallucis',n)]
    def pente(th):
        R=rot(aC,th);z=lambda n,k:((B[n+'_dx']-cC)@R.T+cC)[np.argsort(((B[n+'_dx']-cC)@R.T+cC)[:,2])[:k]].mean(0);p,m=z('calcaneus',60),(z('os_metatarsi_1',60)+z('os_metatarsi_5',60))/2;return m[2]-p[2]
    from scipy.optimize import brentq
    th=brentq(pente,-1.,1.);tourne('cheville',cC,aC,th,pied);fb=g('fibula');bt=lambda v:(lambda q:q[::max(1,len(q)//700)])(v[K(ta).query(v)[0]<11]);T1_,T2_=bt(ti),bt(fb);s0=np.sort(sdist(T1_,ta,d['talus_dx/t']))
    V=B['talus_dx']
    def fc(x):
        w=np.radians(x[:3]);t=np.linalg.norm(w)+1e-12;R=rot(w,t);inv=lambda p:(p-cC-x[3:])@R+cC;s1=sdist(inv(T1_),V,d['talus_dx/t']);s2=sdist(inv(T2_),V,d['talus_dx/t'])
        return np.r_[3*np.minimum(s1-.7,0)/8,3*np.minimum(s2-.5,0)/8,(np.sort(s1)-s0)[:200]/14,x[:3]*.12,x[3:]*.15]
    x=min((least_squares(fc,np.array(x0,float)+.05,diff_step=1e-2) for x0 in([0]*6,[0,0,5,0,0,-1],[0,0,-5,0,0,-1],[5,0,0,0,0,-2])),key=lambda q:q.cost).x;w=np.radians(x[:3]);bouge('réglage cheville',cC,rot(w,np.linalg.norm(w)),x[3:],pied);print('axe cheville',aC.round(2),cC.round(),'réglage',x.round(1),'interligne',sT.min().round(1),'->',sdist(B['talus_dx'],ti,d['tibia_dx/t']).min().round(1))
    # --- hanche : jambes légèrement écartées, pour que les pieds ne se touchent pas
    fe=g('femur');cx=g('os_coxae');q=fe[K(cx).query(fe)[0]<5];A=np.c_[2*q,np.ones(len(q))];cH=np.linalg.lstsq(A,(q**2).sum(1),rcond=None)[0][:3];jambe=pied+['femur_dx','tibia_dx','fibula_dx','patella_dx'];tourne('hanche',cH,[0,1.,0],RAD(2.5),jambe);print('pied, bord médial x',max(B[n][:,0].max() for n in jambe).round(1),'centre hanche',cH.round())
    # --- épaule : bras le long du corps, axe du coude proche du plan frontal
    t=h[h[:,2]>h[:,2].max()-45];gl=g('scapula');fs=h[K(gl).query(h)[0]<6];A=np.c_[2*fs,np.ones(len(fs))];s=np.linalg.lstsq(A,(fs**2).sum(1),rcond=None)[0][:3];print('centre tête humérale',s.round(1),'rayon',np.linalg.norm(fs-s,axis=1).mean().round(1))
    cible=np.array([-np.sin(RAD(ABD)),0,-np.cos(RAD(ABD))]);R1=rot(np.cross(a_h,cible),np.arccos(a_h@cible));l=perp(R1@lat,cible);l2=perp(np.array([-np.cos(RAD(RI)),-np.sin(RAD(RI)),0]),cible);ph=np.arctan2(np.cross(l,l2)@cible,l@l2);R=rot(cible,ph)@R1
    w=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]]);tourne('épaule',s,w,np.arccos((np.trace(R)-1)/2),['humerus_dx']+av);print('rotation externe du bras',round(float(np.degrees(ph)),1))
    out={};M=np.array([-1,1,1])
    ren={'vertebra_lumbalis_4':'vertebra_lumbalis_3','vertebra_lumbalis_5':'vertebra_lumbalis_4','vertebra_lumbalis_6':'vertebra_lumbalis_5'}
    for n,v in B.items():
        if n=='vertebra_lumbalis_3':continue
        m=ren.get(n,n)
        for s_ in([''] if not n.endswith('_dx') else ['dx','sn']):
            q=m[:-2]+s_ if s_ else m;out[q+'/v']=(v*(M if s_=='sn' else 1)).astype('f4');out[q+'/t']=d[n+'/t'][:,::-1] if s_=='sn' else d[n+'/t'];out[q+'/comble']=d[n+'/comble']
    np.savez('os3.npz',**out);np.savez('joints.npz',J=np.array(J,dtype=object),S=S,bas=np.array(bas));print(len(out)//3,'os')
    # contacts : pénétration la plus forte entre os voisins du bras
    import sys;sys.path[:0]=['/tmp/mu']
    import open3d as o3d
    from champ import scene
    def dans(a,b):
        v=out[a+'/v'];v=v[::3];sc=scene([(out[b+'/v'],out[b+'/t'])]);lo,hi=out[b+'/v'].min(0),out[b+'/v'].max(0);q=v[((v>lo)&(v<hi)).all(1)]
        if not len(q):return 0
        x=sc.compute_signed_distance(o3d.core.Tensor(q.astype('f4'))).numpy();return round(float(-x.min()),1) if (x<0).any() else 0
    for a,b in(('femur','os_coxae'),('talus','tibia'),('talus','fibula'),('calcaneus','fibula'),('ulna','humerus'),('radius','humerus'),('radius','ulna'),('humerus','scapula'),('os_scaphoideum','radius'),('os_lunatum','radius'),('os_triquetrum','ulna'),('phalanx_proximalis_manus_2','os_metacarpi_2'),('phalanx_proximalis_manus_3','os_metacarpi_3'),('phalanx_proximalis_manus_5','os_metacarpi_5')):print(a,b,dans(a+'_dx',b+'_dx'),end=' ; ')
    for a,b in(('vertebra_lumbalis_3','vertebra_lumbalis_2'),('os_coxae_dx','costa_12_dx'),('os_coxae_dx','costa_11_dx')):print(a,b,dans(a,b),round(float(K(out[a+'/v']).query(out[b+'/v'])[0].min()),1),end=' ; ')
FLEX=3.;ABD=11.;RI=10.
if __name__=='__main__':main()
