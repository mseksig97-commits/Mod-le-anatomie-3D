"""Longs tendons du genou, de la jambe et du pied. Trajets lus sur les cryosections droites jusqu'au milieu du pied, puis conduits sur les os du modèle dans les orteils.
Gauche : trajet droit reporté os par os. Largeurs et épaisseurs choisies d'après l'aspect des coupes, sans mesure publiée."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
import tendons_ma as M
from tendons_ma import *
L0=np.load('/tmp/ep/lisse.npz')
BP=['femur','tibia','fibula','talus','calcaneus','os_naviculare','os_cuboideum','os_cuneiforme_mediale','os_cuneiforme_intermedium','os_cuneiforme_laterale','os_sesamoideum_hallucis_mediale','os_sesamoideum_hallucis_laterale']+[f'os_metatarsi_{i}' for i in range(1,6)]+['phalanx_media_distalis_pedis_5']+[f'phalanx_{p}_pedis_{i}' for p in('proximalis','media','distalis') for i in range(1,6)]
M.Z.clear()
for b in BP:
    for c in('dx','sn'):
        for s in('/v','/t'):
            if f'{b}_{c}{s}' in L0.files:M.Z[f'{b}_{c}{s}']=L0[f'{b}_{c}{s}']
M.RB[:]=['femur','tibia','fibula','talus','calcaneus','os_naviculare','os_cuboideum','os_cuneiforme_mediale','os_cuneiforme_laterale']+[f'os_metatarsi_{i}' for i in range(1,6)]
q=np.load('/tmp/mus/ventres_mi.npz');VE={k:q[k].astype(float) for k in q.files if k.endswith('/v')}
q=np.load('/tmp/fb/a5/maillages.npz');LG={k:q[k].astype(float) for k in q.files if k.endswith('/v') and 'phalangeum_plantare' in k}
TAR=['tibia','fibula','talus','calcaneus','os_naviculare','os_cuboideum','os_cuneiforme_mediale','os_cuneiforme_intermedium','os_cuneiforme_laterale'];MT=[f'os_metatarsi_{i}' for i in range(1,6)];SES=['os_sesamoideum_hallucis_mediale','os_sesamoideum_hallucis_laterale']
class Orteil(Doigt):
    """mêmes repères que Doigt : n plantaire, u vers le côté tibial"""
    def __init__(s,c,d):
        s.c,s.d=c,d;m=f'os_metatarsi_{d}_{c}';P=[f'phalanx_{p}_pedis_{d}_{c}' for p in(('proximalis','distalis') if d==1 else('proximalis','media_distalis') if f'phalanx_media_distalis_pedis_{d}_{c}/v' in M.Z else('proximalis','media','distalis'))];s.os=[m]+P
        car={1:'os_cuneiforme_mediale',2:'os_cuneiforme_intermedium',3:'os_cuneiforme_laterale',4:'os_cuboideum',5:'os_cuboideum'}[d]+'_'+c
        s.J=[joint(car,m),joint(m,P[0])]+[joint(P[i],P[i+1]) for i in range(len(P)-1)];v=os_(P[-1])[0];a=v.mean(0)-s.J[-1];a/=np.linalg.norm(a);s.J.append(v[(v@a).argmax()])
        nm=['ligamentum_metatarsophalangeum_plantare_hallucis','ligamentum_interphalangeum_plantare_hallucis'] if d==1 else [f'ligamentum_metatarsophalangeum_plantare_pedis_{d}']+(['ligamentum_interphalangeum_plantare_pedis_5'] if len(P)==2 else [f'ligamentum_interphalangeum_plantare_{x}_pedis_{d}' for x in('proximale','distale')])
        s.pl=[LG[f'{n}_{c}/v'] for n in nm];s.a=[(lambda u:u/np.linalg.norm(u))(s.J[i+1]-s.J[i]) for i in range(len(s.J)-1)];s.n=[];g=[(p.mean(0)-s.J[i+1]) for i,p in enumerate(s.pl)]
        for i,a in enumerate(s.a):
            q=g[0] if i==0 else (g[i-1]+g[min(i,len(g)-1)]);q=q-(q@a)*a;s.n.append(q/np.linalg.norm(q))
        med=os_('os_metatarsi_1_'+c)[0].mean(0)-os_('os_metatarsi_5_'+c)[0].mean(0);s.u=[]
        for a,n in zip(s.a,s.n):u=np.cross(a,n);u/=np.linalg.norm(u);s.u.append(u*np.sign(u@med))
TR={
'ST':[(2176,440,149),(2189,443.7,151),(2200,447,153.4),(2211,450,157),(2222,454.7,160),(2233,458.7,164),(2244,461.5,171.5),(2256,464,183)],
'GR':[(2163,465.6,178),(2176,466,177),(2189,466.5,176),(2200,465,175.5),(2211,466.5,178),(2222,467,179),(2233,467,182),(2244,468.7,185.6),(2256,467.5,192)],
'SAR':[(2248,470,198),(2256,470.5,203)],
'TC':[(2490,466,125),(2510,468.5,125),(2530,465.5,122),(2545,467,121),(2560,474,119),(2568,475.5,118),(2576,479,115),(2584,482,110)],
'TP':[(2545,467,174),(2560,476.5,177),(2568,478.5,182),(2576,480,178),(2584,481,196),(2592,481,202.6),(2600,480.7,204.7),(2608,479,207)],
'FDL':[(2545,466,169),(2560,474.5,171),(2568,478,174),(2576,479,167),(2584,480.4,186.8),(2592,483,190),(2600,484.5,190),(2608,482,192),(2616,478.4,195),(2624,472.6,199),(2632,467,203),(2640,464,211),(2648,463,220),(2656,461,221)],
'FHL':[(2560,461,152),(2568,464.5,155),(2576,466,156.6),(2584,471,159.5),(2592,478.6,161),(2600,481,168),(2608,478,177),(2616,473,180),(2624,469,189),(2632,466.5,199),(2640,465,212),(2648,466,222),(2656,468,234),(2664,469.8,241),(2672,472,250.5)],
'FL':[(2545,415,133),(2560,420,135),(2568,424,134.5),(2576,425,135),(2584,425.8,133.6),(2592,431,139),(2600,430.5,141),(2608,429,146),(2616,428,147),(2624,432,154),(2632,431,161.6),(2640,432,171),(2646,437,179),(2652,437,194),(2655,438,208),(2657,444,222)],
'FB':[(2584,438,138),(2592,437,142),(2600,430.5,146.5),(2608,428.5,150),(2616,427,154),(2624,423,163),(2632,418,169.6),(2640,416,178),(2647,413.5,185)],
'TA':[(2530,418,206),(2545,421,210),(2560,429.5,215.6),(2568,432.4,221),(2576,435,225),(2584,439.6,229),(2592,445,233),(2600,449.6,237),(2608,454.5,241),(2616,458,246),(2624,462.6,249.6),(2630,465,254)],
'EHL':[(2568,421,207),(2576,421,209),(2584,422,213),(2592,424,219),(2600,432.5,234),(2608,437,243.5),(2616,438.5,251),(2624,440.5,259),(2630,442,265.8),(2636,447,277),(2642,446,279.4),(2648,449,284),(2654,452.6,293)],
'EDL':[(2568,412,191),(2576,412,195),(2584,412.5,202),(2592,413,207),(2600,418,216),(2606,422,224)]}
def ventre(k,c,d=(0,0,-1.),L=26):
    return bout(VE[f'{k}_{c}/v'],np.array(d,float),L)
def voie(k,c,m,L=26,mn=3):
    """trois points dans le bas du ventre, puis le trajet lu au-delà de son extrémité"""
    u=ventre(m,c,L=L);p=W(c,TR[k]);z=u[-1][2]-mn;p=p[p[:,2]<z];return list(u)+list(p),len(u)
def om(D):return [o[:-3] for o in D.os]
def os_pt(b,c,p):v=os_(b+'_'+c);return v[0][v[2].query(p)[1]]
def med(c):return np.array([1. if c=='dx' else -1.,0,0])
def tib(c,dz,ant):
    """face médiale du tibia, dz mm sous le milieu de la tubérosité, à la part ant de sa largeur vers l'avant"""
    t=np.array([x for x in RELIEFS['tibia_'+c] if x['la']=='Tuberositas tibiae'][0]['p']).reshape(-1,4)[:,:3].mean(0);v=os_('tibia_'+c)[0];v=v[np.abs(v[:,2]-t[2]+dz)<1.5];s=v@med(c);w=v[s>np.quantile(s,.5)];y=-w[:,1];return w[np.argmin(np.abs(y-(y.min()+(y.max()-y.min())*ant)))]
def faire(a):
    c,k=a;foot=TAR+MT;ty,*r=k.split(':');G=.4
    if k in('ST','GR','SAR'):
        m=dict(ST='semitendinosus',GR='gracilis',SAR='sartorius')[k];K,_=voie(k,c,m);z=tib(c,*dict(SAR=(4,.62),GR=(9,.5),ST=(17,.45))[k]);K=K+[z+med(c)*2+[0,0,8]]+[z];n=len(K);w=np.r_[np.linspace(6,4.4,n-3),6,9,12];return mesh([cordon(c,K,w,np.r_[np.full(n-2,3.2 if k!='SAR' else 2.2),1.6,1.2],['femur','tibia'],('tibia',z,8),N=110,libre=3)],G)
    if k=='TC':
        p=list(W(c,TR['TC']));t=[x for x in RELIEFS['calcaneus_'+c] if x['la']=='Tuber calcanei'][0];q=np.array(t['p']).reshape(-1,4)[:,:3];v=os_('calcaneus_'+c)[0];y=v[v[:,2]>np.quantile(v[:,2],.45)];z=y[np.argsort(-y[:,1])[:60]].mean(0);z=os_pt('calcaneus',c,z);L=[]
        s=VE[f'soleus_{c}/v'];p=[W(c,[(2440,462,120)])[0],W(c,[(2465,464,122)])[0]]+p
        for i in range(4):
            w=s[(np.abs(s[:,2]-p[i][2])<2)&(np.abs(s[:,0]-p[i][0])<3)]
            if len(w):p[i]=np.array([p[i][0],max(p[i][1],w[:,1].max()+1.2),p[i][2]])
        L.append(cordon(c,p+[z+[0,2.5,9],z],[19,27,26,23,19,15,13,13,13.5,15,17,19],[1.4,1.6,2,2.6,3.8,5,5.5,5.5,5.2,5,4.6,3],['tibia','calcaneus'],('calcaneus',z,10),N=420,libre=0))
        for m in('mediale','laterale'):
            b=VE[f'gastrocnemius_caput_{m}_{c}/v'];s=VE[f'soleus_{c}/v'];u=bout(b,np.array([0,0,-1.]),30);x=p[0];K=u+[u[-1]*(1-f)+x*f for f in(.35,.7)]+[x,p[1]]
            for i in range(3,5):  # reste derrière le soléaire
                w=s[(np.abs(s[:,2]-K[i][2])<2)&(np.abs(s[:,0]-K[i][0])<3)]
                if len(w):K[i]=np.array([K[i][0],max(K[i][1],w[:,1].max()+1.2),K[i][2]])
            L.append(cordon(c,K,[14,20,22,22,22,21,20],[1.4,2,2,1.8,1.8,1.8,1.8],[],None,N=260,libre=3) if False else cordon(c,K,[14,20,22,22,22,21,20],[1.4,2,2,1.8,1.8,1.8,1.8],['tibia'],None,N=260,libre=3))
        s=VE[f'soleus_{c}/v'];u=bout(s,np.array([0,0,-1.]),24);j=[i for i in range(len(p)) if p[i][2]<u[-1][2]-6];L.append(cordon(c,u+[p[j[0]],p[j[1]]],[8,9,8,8,8],[3,3.4,3.2,3,3],['tibia'],None,N=120,libre=3));return mesh(L,G)
    if k=='PLA':
        u=ventre('plantaris',c,L=16);p=W(c,TR['TC']);g=VE[f'gastrocnemius_caput_mediale_{c}/v'];s=VE[f'soleus_{c}/v'];K=list(u);z0,z1=u[-1][2],p[1][2]
        for f in(.12,.25,.4,.55,.7,.85):   # entre gastrocnémien médial et soléaire, vers le bord médial
            z=z0*(1-f)+z1*f;x=u[-1][0]*(1-f)+(p[1]@med(c)*med(c)[0]+med(c)[0]*11)*f;w=s[(np.abs(s[:,2]-z)<2)&(np.abs(s[:,0]-x)<3)];K.append(np.array([x,w[:,1].max()+.8 if len(w) else K[-1][1],z]))
        K+=[p[i]+med(c)*l+[0,-1.5,0] for i,l in((2,8.5),(4,7),(6,7))];z=os_pt('calcaneus',c,p[-1]+med(c)*9+[0,-5,-9]);return mesh([cordon(c,K+[z],[3.5,3.5,3]+[2.6]*(len(K)-3)+[3],1.4,['tibia','calcaneus'],('calcaneus',z,2.6),N=50,libre=3)],G,.45)
    if k=='TP':
        K,_=voie(k,c,'tibialis_posterior');n=[x for x in RELIEFS['os_naviculare_'+c] if x['la']=='Tuberositas ossis navicularis'][0];z=os_pt('os_naviculare',c,np.array(n['p']).reshape(-1,4)[:,:3].mean(0));m=len(K);L=[cordon(c,K+[z],np.r_[5,6,6,np.full(m-3,6.),7.5],np.r_[2.4,3,3,np.full(m-3,3.),2],TAR,('os_naviculare',z,5),N=110,libre=3)]
        D=Orteil(c,1);q=D.J[0]-D.a[0]*8+D.n[0]*25;q=os_pt('os_cuneiforme_mediale',c,q);L.append(cordon(c,[K[-2],K[-1]+(z-K[-1])*.6,z+(q-z)*.5+D.n[0]*2,q],[4,4,4.5,5],[2,2,1.8,1.4],TAR,('os_cuneiforme_mediale',q,3.4),N=60,libre=0));return mesh(L,G)
    if k=='FHL':
        K,_=voie(k,c,'flexor_hallucis_longus');D=Orteil(c,1);sa,sb=[os_(f'{x}_{c}')[0].mean(0) for x in SES];mi=(sa+sb)/2;K+=[D.surf(0,.62,1,0,5),mi+D.n[0]*3.2,D.surf(1,.35,1,0,2.4),D.surf(1,.65,1,0,2),D.plaque(2,0,1.6),D.surf(2,.3,1,0,.6)];n=len(K);w=np.r_[5,6,6,np.full(n-5,5.2),5.5,6];return mesh([cordon(c,K,w,np.r_[2.4,3,3,np.full(n-5,3.2),2.6,1.6],foot+SES+om(D),(D.os[2],D.surf(2,.32,1,0,0),4),N=110,libre=3)],G)
    if k=='FDL':
        K,_=voie(k,c,'flexor_digitorum_longus');n=len(K);L=[cordon(c,K,np.r_[4,5,5,np.full(n-5,5.),7,9],np.r_[2.2,2.8,2.8,np.full(n-5,2.8),2.4,2],foot,None,N=110,libre=3)]
        for d in(2,3,4,5):
            D=Orteil(c,d);s=D.u[0]*((3.5-d)*1.8);H=[K[-2]+s*.6,K[-1]+s,D.surf(0,.55,1,0,8),D.surf(0,.8,1,0,4.5),D.plaque(1,0,1.8),D.surf(1,.5,1,0,1.6),D.plaque(2,0,1.4)]
            if len(D.os)==3:H+=[D.surf(2,.5,1,0,.6)];cb=(D.os[2],D.surf(2,.55,1,0,0),2)
            else:H+=[D.plaque(3,0,1.0),D.surf(3,.2,1,0,.5)];cb=(D.os[3],D.surf(3,.25,1,0,0),2)
            L.append(cordon(c,H,np.r_[2.6,2.8,np.full(len(H)-3,3.),2.6],np.r_[1.6,np.full(len(H)-2,1.8),1.1],foot+om(D),cb,N=50,libre=1))
        return mesh(L,G,.45)
    if k=='FDB':
        b=VE[f'flexor_digitorum_brevis_{c}/v'];L=[]
        for d in(2,3,4,5):
            D=Orteil(c,d);u=bout(b,(D.J[1]-b.mean(0))/np.linalg.norm(D.J[1]-b.mean(0)),10);s=D.u[0]*(3.5-d)*2.0;u=[u[0]+s*.4,u[1]+s*.8,u[2]+s];ba=u+[D.surf(0,.8,1,0,8),D.plaque(1,0,4.0),D.surf(1,.35,1,0,3.4)]
            for x in(-1,1):
                H=ba+[D.surf(1,.6,1,x*1.7,2.2),D.surf(1,.85,1,x*2.0,1.0),D.plaque(2,x*2,.5),D.surf(2,.16 if len(D.os)==3 else .4,1,x*1.4,.4)];L.append(cordon(c,H,np.r_[2.4,2.6,2.8,2.8,3,2.8,1.6,1.5,1.4,1.4],np.r_[1.4,1.5,1.5,1.4,1.3,1.2,1,.9,.8,.8],foot+om(D),(D.os[2],D.surf(2,.2 if len(D.os)==3 else .5,1,x*1.4,0),1.6),N=40,libre=3))
        return mesh(L,G,.45)
    if k=='FL':
        K,_=voie(k,c,'fibularis_longus');D=Orteil(c,1);z=D.cotes(0,.06,-1,0,3);z=os_pt('os_metatarsi_1',c,z);n=len(K);return mesh([cordon(c,K+[z],np.r_[4.4,5,5,np.full(n-3,4.8),6],np.r_[2.2,3,3,np.full(n-3,2.8),1.8],foot,('os_metatarsi_1',z,4),N=110,libre=3)],G)
    if k=='FB':
        K,_=voie(k,c,'fibularis_brevis');t=[x for x in RELIEFS['os_metatarsi_5_'+c] if x['la']=='Tuberositas ossis quinti metatarsi'][0];z=os_pt('os_metatarsi_5',c,np.array(t['p']).reshape(-1,4)[:,:3].mean(0));n=len(K);return mesh([cordon(c,K+[z],np.r_[4.4,5,5,np.full(n-3,4.4),6],np.r_[2,2.4,2.4,np.full(n-3,2.2),1.6],foot,('os_metatarsi_5',z,3.8),N=100,libre=3)],G)
    if k=='TA':
        K,_=voie(k,c,'tibialis_anterior');D=Orteil(c,1);z=os_pt('os_cuneiforme_mediale',c,D.J[0]-D.a[0]*7+D.u[0]*25+D.n[0]*6);q=os_pt('os_metatarsi_1',c,D.cotes(0,.05,1,0,3));n=len(K);o=np.r_[5,6.5,6.5,np.full(n-3,6.5)];e=np.r_[2.2,3,3,np.full(n-3,3.)];return mesh([cordon(c,K+[z],np.r_[o,8],np.r_[e,2],foot,('os_cuneiforme_mediale',z,5),N=120,libre=3),cordon(c,K[-3:]+[(K[-1]+q)/2,q],[5,5,5,5,5],[2.2,2.2,2,2,1.6],foot,('os_metatarsi_1',q,3.4),N=60,libre=0)],G)
    if k=='EHL':
        K,_=voie(k,c,'extensor_hallucis_longus');D=Orteil(c,1);K+=[D.surf(0,.6,-1,0,1.4),D.surf(0,.85,-1,0,1.4),D.dos(1,0,1.4),D.surf(1,.5,-1,0,1.1),D.dos(2,0,1),D.surf(2,.16,-1,0,.5)];n=len(K);return mesh([cordon(c,K,np.r_[3.6,4,4,np.full(n-6,3.8),5,5,5],np.r_[1.8,2,2,np.full(n-6,1.8),1.4,1.2,1],foot+om(D),(D.os[2],D.surf(2,.18,-1,0,0),3),N=80,libre=3)],G)
    if k=='EDL':
        K,_=voie(k,c,'extensor_digitorum_longus_et_fibularis_tertius');n=len(K);L=[cordon(c,K,np.r_[5,6,6,np.full(n-3,6.5)],np.r_[2,2.2,2.2,np.full(n-3,2.)],foot,None,N=100,libre=3)]
        for d in(2,3,4,5):
            D=Orteil(c,d);s=D.u[0]*(3.5-d)*1.6;H=[K[-3]+s*.4,K[-2]+s*.8,K[-1]+s,D.surf(0,.12,-1,0,2.2),D.surf(0,.5,-1,0,1.8),D.surf(0,.85,-1,0,1.4),D.dos(1,0,1.2),D.surf(1,.5,-1,0,.8),D.dos(2,0,.8)]
            if len(D.os)==3:H+=[D.surf(2,.5,-1,0,.4)];cb=(D.os[2],D.surf(2,.55,-1,0,0),2)
            else:H+=[D.surf(2,.5,-1,0,.7),D.dos(3,0,.7),D.surf(3,.16,-1,0,.4)];cb=(D.os[3],D.surf(3,.2,-1,0,0),2)
            m=len(H);L.append(cordon(c,H,np.r_[2.4,2.6,2.8,2.8,2.8,3,5,3.4,4,np.full(m-9,2.8)],np.r_[1.4,1.5,1.5,1.4,1.3,1.2,.9,.9,.8,np.full(m-9,.8)],foot+om(D),cb,N=55,libre=0))
        D=Orteil(c,5);q=os_pt('os_metatarsi_5',c,D.surf(0,.14,-1,0,0));L.append(cordon(c,[K[-3],K[-2]-D.u[0]*3,K[-1]-D.u[0]*4.5,(K[-1]-D.u[0]*7+q)/2-D.n[0]*3,q],[2.6,2.8,3,3.4,4.5],[1.4,1.4,1.4,1.3,1],foot,('os_metatarsi_5',q,3.2),N=55,libre=0));return mesh(L,G,.45)
    if k=='EDB':
        b=VE[f'extensor_digitorum_brevis_et_hallucis_brevis_{c}/v'];L=[]
        for d in(1,2,3,4):
            D=Orteil(c,d);v=D.J[1]-b.mean(0);u=bout(b,v/np.linalg.norm(v),8);s=D.u[0]*(2.5-d)*1.4;l=-2.4 if d>1 else -1.5;H=[u[0]+s*.4,u[1]+s*.8,u[2]+s,D.surf(0,.4,-1,l,1.4),D.surf(0,.85,-1,l,1.2),D.dos(1,l*.8,1.0)]
            H+=[D.surf(1,.14,-1,0,.5)] if d==1 else [D.surf(1,.5,-1,l*.4,.8)];L.append(cordon(c,H,[2.4,2.6,2.6,2.4,2.4,2.4,2.8],[1.2,1.3,1.3,1.2,1.1,1,.8],foot+om(D),(D.os[1],D.surf(1,.15,-1,0,0),2.6) if d==1 else None,N=42,libre=3))
        return mesh(L,G,.45)
    # petits muscles : ventre -> base de la phalange proximale
    C=dict(ABH=('abductor_hallucis',1,1),FHB=('flexor_hallucis_brevis',1,0),ADH=('adductor_hallucis',1,-1),ADM=('abductor_digiti_minimi_pedis',5,-1),FDMP=('flexor_digiti_minimi_brevis_pedis',5,-1))
    if ty in C:
        n,d,x=C[ty];D=Orteil(c,d);b=VE[f'{n}_{c}/v'];oss=om(D)+MT+SES;L=[]
        for y in((1,-1) if x==0 else (x,)):
            pal=4 if ty in('FHB','ADH') else 2;z=D.cotes(1,.1,y,0,pal);v=z-b.mean(0);u=bout(b,v/np.linalg.norm(v),9);K=list(u);K+=[D.cotes(0,.88,y,1.6,pal+(3 if d==1 else 1)),D.cotes(1,.02,y,1.3,pal)];L.append(cordon(c,K+[z],[3,4,4.2,4,4,4.6],[1.6,2,2,1.8,1.7,1.4],oss,(D.os[1],z,2.8),N=65,libre=2))
        return mesh(L,.35,.45)
    if ty=='LUM':
        b=VE[f'lumbricales_pedis_{c}/v'];L=[]
        for d in(2,3,4,5):
            D=Orteil(c,d);z=D.cotes(1,.2,1,0,1);v=z-b.mean(0);u=bout(b,v/np.linalg.norm(v),5);s=D.u[0]*(3.5-d)*1.2;K=[p+s*g for p,g in zip(u,(.5,.8,1))]+[D.cotes(0,.92,1,1.8,5),D.cotes(1,.04,1,1.3,2)];L.append(cordon(c,K+[z],2,1.1,om(D)+MT,(D.os[1],z,1.8),N=36,libre=2))
        return mesh(L,.35,.45)
    if ty=='IO':
        b=VE[f'interossei_pedis_{c}/v'];L=[]
        for d,x in((2,1),(2,-1),(3,-1),(4,-1),(3,1),(4,1),(5,1)):
            D=Orteil(c,d);e=D.J[1]-D.a[0]*0;p=D.cotes(0,.72,x,1.6,1);w=b[cKDTree(b).query(D.cotes(0,.5,x,3,1),k=60)[1]].mean(0);w2=b[cKDTree(b).query(D.cotes(0,.62,x,2.5,1),k=60)[1]].mean(0);z=D.cotes(1,.13,x,0,0);L.append(cordon(c,[w,w2,p,D.cotes(0,.93,x,1.6,1),D.cotes(1,.03,x,1.2,.5),z],[2.4,3,3,2.6,2.6,3],[1.2,1.5,1.4,1.3,1.2,1],om(D)+MT,(D.os[1],z,2),N=42,libre=1))
        return mesh(L,.35,.45)
JP=dict(ST='semitendinosus_distalis',GR='gracilis_distalis',SAR='sartorius_distalis',TC='tendo_calcaneus',PLA='plantaris',TP='tibialis_posterior',FHL='flexor_hallucis_longus',FDL='flexor_digitorum_longus',FDB='flexor_digitorum_brevis',FL='fibularis_longus',FB='fibularis_brevis',TA='tibialis_anterior',EHL='extensor_hallucis_longus',EDL='extensor_digitorum_longus_et_fibularis_tertius',EDB='extensor_digitorum_brevis_et_hallucis_brevis',ABH='abductor_hallucis',FHB='flexor_hallucis_brevis',ADH='adductor_hallucis',ADM='abductor_digiti_minimi_pedis',FDMP='flexor_digiti_minimi_brevis_pedis',LUM='lumbricales_pedis',IO='interossei_pedis')
def f(a):
    import traceback
    try:return faire(a)
    except Exception:return traceback.format_exc()
if __name__=='__main__':
    J=[(c,k) for k in JP for c in('dx','sn') if len(sys.argv)<2 or k in sys.argv[1:]]
    with ProcessPoolExecutor(4) as P:r=list(P.map(f,J))
    p='/tmp/mus/tendons_pi.npz';O=dict(np.load(p)) if len(sys.argv)>1 else {}
    for (c,k),x in zip(J,r):
        if x is None or isinstance(x,str):print('ECHEC',k,c,x);continue
        v,t,s,nc=x;n='tendo_calcaneus' if k=='TC' else 'tendo_'+JP[k];O[f'{n}_{c}/v']=v;O[f'{n}_{c}/t']=t;print(k,c,len(v),'%.1f cm3'%s,nc,(v.max(0)-v.min(0)).round())
    np.savez(p,**O)
