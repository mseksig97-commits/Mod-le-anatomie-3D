"""Tendons de la hanche, de la cuisse et du genou : faisceaux tendus entre l'extrémité du ventre relevé et la zone d'insertion nommée de l'os."""
import sys,numpy as np
sys.path.insert(0,'/tmp/mus')
import tendons as TT
from tendons import *
from tendons_tr import joindre
TT.R=json.load(open('/home/user/Mod-le-anatomie-3D/visionneuse/reliefs/reliefs.json'))
V=dict(np.load('/tmp/mus/ventres_mi.npz'));_L=np.load('/tmp/ep/lisse.npz')
for k in _L.files:
    if k.split('_')[0] in('femur','tibia','fibula','patella') or k.startswith(('os_coxae','os_sacrum','vertebra_l','vertebra_thoracica_12')):Z[k]=_L[k]
def ve(n,c):return V[f'{n}_{c}/v'].astype(float)
def pres(b,z,r=2.5):
    v,_,T=os_(b);return np.unique(np.concatenate([v[T.query_ball_point(p,r)] for p in z]),axis=0)
def cote(b,la,d,q,r=2.5):
    """part q de la zone nommée la plus avancée dans la direction d, complétée par les sommets voisins"""
    z=zone(b,la);s=z@np.array(d,float);return pres(b,z[s>=np.quantile(s,1-q)],r)
def fin(m,d,f=.1):
    s=m@np.array(d,float);return m[s>np.quantile(s,1-f)]
def faire(a):
    c,k=a;g=-1. if c=='dx' else 1.;F,I,Ti,Fi,Pa=[f'{b}_{c}' for b in('femur','os_coxae','tibia','fibula','patella')];m=ve(k,c) if f'{k}_{c}/v' in V else None
    lat=np.array([g,0,0]);ant=np.array([0,-1.,0]);sup=np.array([0,0,1.])
    if k=='iliopsoas':
        z=pres(F,zone(F,'Trochanter minor'),3);p,i=ve('psoas_major',c),ve('iliacus',c);bp=fin(p,-sup,.02).mean(0);bi=fin(i,-sup,.05).mean(0)
        return joindre([tendon(p,z,[I,F],bout=bp,rv=12,L=16,N=170,h=1.6),tendon(i,z,[I,F],bout=bi,rv=16,L=12,N=200,h=1.4)])
    if k=='gluteus_medius':return tendon(m,cote(F,'Trochanter major',lat*.8+sup*.6,.4),[F],rv=30,L=16,N=420,h=1.2)
    if k=='gluteus_minimus':return tendon(m,cote(F,'Trochanter major',ant+lat*.3+sup*.2,.25),[F,I],rv=20,L=14,N=240,h=1.2)
    if k=='piriformis':return tendon(m,cote(F,'Trochanter major',sup-lat*.5,.12),[F,I],bout=fin(m,lat,.04).mean(0),rv=12,L=12,N=160,h=1.4)
    if k=='obturatorius_internus':
        z=pres(F,zone(F,'Fossa trochanterica'),3);z=z[z@sup>np.quantile(z@sup,.5)];s=zone(I,'Incisura ischiadica minor').mean(0);post=ve('gemelli',c);w=post[np.argsort(post@lat)];via=np.array([s+[0,3,0],w[:len(w)//4].mean(0),w[len(w)//2:].mean(0)])
        b=m[np.argsort(np.linalg.norm(m-s,axis=1))[:60]].mean(0);return tendon(m,z,[I,F],via=via,bout=b,rv=13,L=10,N=170,h=1.8,ov=2.6)
    if k=='gemelli':return tendon(m,cote(F,'Fossa trochanterica',sup,.5),[F,I],bout=fin(m,lat,.05).mean(0),rv=9,L=6,N=90,h=1.0)
    if k=='obturatorius_externus':return tendon(m,cote(F,'Fossa trochanterica',-sup,.5),[F,I],bout=fin(m,lat+np.array([0,.5,0]),.05).mean(0),rv=12,L=10,N=150,h=1.6)
    if k=='tensor_fasciae_latae':return tendon(m,cote(I,'Spina iliaca anterior superior',lat,.6),[I],bout=fin(m,sup,.04).mean(0),rv=12,L=8,N=130)
    if k=='sartorius_proximalis':
        m=ve('sartorius',c);return tendon(m,cote(I,'Spina iliaca anterior superior',-sup-lat*.3,.6),[I],bout=fin(m,sup,.02).mean(0),rv=11,L=8,N=110)
    if k=='rectus_femoris_proximalis':
        m=ve('rectus_femoris',c);return tendon(m,pres(I,zone(I,'Spina iliaca anterior inferior'),2.5),[I,F],bout=fin(m,sup,.015).mean(0),rv=11,L=12,N=130,h=1.6)
    if k=='gluteus_maximus':
        z=pres(F,zone(F,'Tuberositas glutea'),2.5);return tendon(m,z,[F],rv=40,L=14,N=520,h=1.2)
    if k in('pectineus','adductor_brevis','adductor_longus','gracilis','adductor_magnus'):
        la,d,q={'pectineus':('Pecten ossis pubis',lat,1),'adductor_longus':('Tuberculum pubicum',-sup-lat*.6,.7),'adductor_brevis':('Ramus inferior ossis pubis',sup,.5),'gracilis':('Ramus inferior ossis pubis',sup-lat,.6),'adductor_magnus':('Tuber ischiadicum',-sup,.4)}[k]
        return tendon(m,cote(I,la,d,q),[I],bout=fin(m,sup,.03).mean(0),rv=16,L=10,N=200,h=1.0)
    if k=='adductor_magnus_distalis':
        m=ve('adductor_magnus',c);return tendon(m,pres(F,zone(F,'Tuberculum adductorium'),3),[F],bout=fin(m,-sup,.012).mean(0),rv=11,L=14,N=130,h=1.4)
    if k=='ischiocrurales':
        z=pres(I,zone(I,'Tuber ischiadicum'),2.5);post=np.array([0,1.,0]);y=z@(post*.6+lat*.4);z=z[y>np.quantile(y,.5)];s=z@lat;L=[]
        for n,q in(('semimembranosus',s>np.quantile(s,.55)),('semitendinosus',s<np.quantile(s,.6)),('biceps_femoris_caput_longum',s<np.quantile(s,.6))):
            b=ve(n,c);L.append(tendon(b,z[q],[I,F],bout=fin(b,sup,.015).mean(0),rv=13,L=12,N=170,h=1.2))
        return joindre(L)
    if k=='quadriceps_femoris':
        z=pres(Pa,zone(Pa,'Basis patellae'),2.5);L=[]
        for n,N,r,p in(('rectus_femoris',220,14,0),('vastus_intermedius',220,20,2)):
            b=ve(n,c);L.append(tendon(b,z,[F,Pa],bout=fin(b,-sup,.02).mean(0),rv=r,L=16,N=N,h=2.0,prof=10))
        for n,s in(('vastus_medialis',-1),('vastus_lateralis',1)):
            b=ve(n,c);y=z@lat*s;q=z[y>np.quantile(y,.55)];d=q.mean(0);e=b[np.argsort(np.linalg.norm(b-d,axis=1))[:80]].mean(0);L.append(tendon(b,q,[F,Pa],bout=e,rv=22,L=14,N=230,h=1.6))
        return joindre(L)
    if k=='biceps_femoris':
        z=pres(Fi,zone(Fi,'Caput fibulae'),2);y=z@(lat+sup*.4);z=z[y>np.quantile(y,.55)];b,s=ve(k+'_caput_longum',c),ve(k+'_caput_breve',c);e=fin(b,-sup,.012).mean(0);h=s[np.abs(s[:,2]-(e[2]-25))<3]
        L=[tendon(s,z,[F,Fi,Ti],bout=fin(s,-sup,.02).mean(0),rv=11,L=14,N=130,h=1.2)];v=None
        if len(h):p=h[h@(lat+[0,.8,0])>np.quantile(h@(lat+[0,.8,0]),.9)].mean(0);v=np.array([p+(lat+[0,.8,0])*1.0])
        L.append(tendon(b,z,[F,Fi,Ti],via=v,bout=e,rv=12,L=18,N=170,h=1.2,ov=3.2));return joindre(L)
    if k=='semimembranosus':
        z=cote(Ti,'Condylus medialis tibiae',np.array([0,1.,0])-lat*.3,.2);return tendon(m,z,[F,Ti],bout=fin(m,-sup,.01).mean(0),rv=11,L=16,N=170,h=1.4)
    if k=='gastrocnemius':
        L=[]
        for h,cl,s in(('mediale','medialis',-1),('laterale','lateralis',1)):
            m=ve('gastrocnemius_caput_'+h,c);u=zone(F,f'Linea supracondylaris {cl}');z=pres(F,u[u[:,2]<np.quantile(u[:,2],.15)],5);b=fin(m,sup,.012).mean(0);L.append(tendon(m,z,[F],bout=b,rv=12,L=12,N=170,h=1.2))
        return joindre(L)
    if k=='plantaris_proximalis':
        m=ve('plantaris',c);u=zone(F,'Linea supracondylaris lateralis');return tendon(m,pres(F,u[u[:,2]<np.quantile(u[:,2],.1)],3),[F],bout=fin(m,sup,.03).mean(0),rv=8,L=7,N=70,h=1.0)
    if k=='popliteus':
        b=fin(m,sup+lat*.8,.02).mean(0);t=pres(F,zone(F,'Sulcus popliteus'),2.5);mi_=ve('popliteus',c);return tendon(m,t,[F,Ti,Fi],bout=b,rv=9,L=9,N=100,h=1.4)
NM=['iliopsoas','gluteus_medius','gluteus_minimus','piriformis','obturatorius_internus','gemelli','obturatorius_externus','tensor_fasciae_latae','sartorius_proximalis','rectus_femoris_proximalis','gluteus_maximus','pectineus','adductor_brevis','adductor_longus','gracilis','adductor_magnus','adductor_magnus_distalis','ischiocrurales','quadriceps_femoris','biceps_femoris','semimembranosus','gastrocnemius','plantaris_proximalis','popliteus']
def f(a):
    import traceback
    try:return faire(a)
    except Exception:return traceback.format_exc()
if __name__=='__main__':
    J=[(c,k) for k in NM for c in('dx','sn') if len(sys.argv)<2 or k in sys.argv[1:]]
    with ProcessPoolExecutor(4) as P:r=list(P.map(f,J))
    p='/tmp/mus/tendons_mi.npz';O=dict(np.load(p)) if len(sys.argv)>1 else {}
    for (c,k),x in zip(J,r):
        if x is None or isinstance(x,str):print('ECHEC',k,c,x);continue
        v,t,s=x;O[f'tendo_{k}_{c}/v']=v;O[f'tendo_{k}_{c}/t']=t;print(k,c,len(v),'%.1f cm3'%s,(v.max(0)-v.min(0)).round())
    np.savez(p,**O)
