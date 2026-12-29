from lig import *
from d_pied import L
from reperes import main_rep,pied_rep
Sc,Lu,Tr,Pi,Tm,Td,Ca,Ha=['os_'+x+'_dx' for x in('scaphoideum','lunatum','triquetrum','pisiforme','trapezium','trapezoideum','capitatum','hamatum')];M=[None]+[f'os_metacarpi_{i}_dx' for i in range(1,6)];R,U='radius_dx','ulna_dx'
D={
'ligamentum_radioulnare_palmare':L((R,'A',12,27),(U,'A',19,27),5,1.5),
'ligamentum_radioulnare_dorsale':L((R,'P',9,28),(U,'P',17,28),5,1.5),
'ligamentum_radiocarpale_palmare_pars_capitata':L((R,'A',-15,19),(Ca,'A',1,2),6,1.5),
'ligamentum_radiocarpale_palmare_pars_lunotriquetra':L([(R,'A',-8,22),(R,'A',2,24)],[(Lu,'A',5,14),(Tr,'A',15,11)],8,1.5),
'ligamentum_radiocarpale_dorsale':L((R,'P',-1,25),(Tr,'P',14,14),10,1.5,wb=6),
'ligamentum_ulnocarpale_palmare':L((U,'A',24,25),(Lu,'A',10,16),5,1.5),
'ligamentum_collaterale_carpi_radiale':L((R,'R',-8,17),(Sc,'R',-10,7),5,2),
'ligamentum_collaterale_carpi_ulnare':L((U,'L',7,23),(Tr,'L',3,13),4,2),
'ligamentum_scapholunatum_dorsale':L((Sc,'P',-5,16),(Lu,'P',3,16),5,1.5),
'ligamentum_lunotriquetrum_dorsale':L((Lu,'P',9,17),(Tr,'P',14,13),4,1.2),
'ligamentum_trapeziotrapezoideum_dorsale':L((Tm,'P',-20,-1),(Td,'P',-14,-2),4,1.2),
'ligamentum_trapezoideocapitatum_dorsale':L((Td,'P',-10,-2),(Ca,'P',-4,-3),4,1.2),
'ligamentum_capitohamatum_dorsale':L((Ca,'P',-1,1),(Ha,'P',8,0),5,1.2),
'ligamentum_scapholunatum_palmare':L((Sc,'A',-5,16),(Lu,'A',2,14),4,1.2),
'ligamentum_lunotriquetrum_palmare':L((Lu,'A',10,17),(Tr,'A',14,14),4,1.2),
'ligamentum_trapeziotrapezoideum_palmare':L((Tm,'A',-11,-7),(Td,'A',-6,-7),3,1.2),
'ligamentum_trapezoideocapitatum_palmare':L((Td,'A',-5,-5),(Ca,'A',0,-5),4,1.2),
'ligamentum_capitohamatum_palmare':L((Ca,'A',4,1),(Ha,'A',9,0),5,1.2),
'ligamentum_carpi_radiatum_pars_scaphoidea':L((Ca,'A',1,-1),(Sc,'A',-8,8),4,1.2),
'ligamentum_carpi_radiatum_pars_triquetra':L((Ca,'A',3,-1),(Tr,'A',14,9),4,1.2),
'ligamentum_pisohamatum':L((Pi,'A',18,1),(Ha,'A',13,-9),4,2),
'ligamentum_pisometacarpeum':L((Pi,'A',20,-1),(M[5],'A',18,-15),4,2),
'retinaculum_musculorum_flexorum_manus':L([(Pi,'A',18,7),(Ha,'A',11,-11)],[(Sc,'A',-12,5),(Tm,'A',-13,-4)],18,1.5),
'ligamentum_carpometacarpale_dorsale_tm_m2':L((Tm,'P',-21,-6),(M[2],'P',-21,-14),4,1.2),
'ligamentum_carpometacarpale_dorsale_td_m2':L((Td,'P',-13,-3),(M[2],'P',-15,-12),5,1.2),
'ligamentum_carpometacarpale_dorsale_ca_m3':L((Ca,'P',-3,-4),(M[3],'P',-6,-13),6,1.2),
'ligamentum_carpometacarpale_dorsale_ca_m4':L((Ca,'P',2,-7),(M[4],'P',6,-15),4,1.2),
'ligamentum_carpometacarpale_dorsale_ha_m4':L((Ha,'P',9,-5),(M[4],'P',10,-14),5,1.2),
'ligamentum_carpometacarpale_dorsale_ha_m5':L((Ha,'P',12,-3),(M[5],'P',19,-13),5,1.2),
'ligamentum_carpometacarpale_palmare_tm_m2':L((Tm,'A',-13,-7),(M[2],'A',-14,-16),4,1.2),
'ligamentum_carpometacarpale_palmare_ca_m3':L((Ca,'A',0,-8),(M[3],'A',-3,-15),5,1.2),
'ligamentum_carpometacarpale_palmare_ha_m4':L((Ha,'A',8,-7),(M[4],'A',8,-16),4,1.2),
'ligamentum_carpometacarpale_palmare_ha_m5':L((Ha,'A',14,-12),(M[5],'A',18,-16),5,1.2),
'ligamentum_carpometacarpale_pollicis_palmare':L((Tm,'A',-18,-5),(M[1],'A',-26,-13),7,1.5),
'ligamentum_carpometacarpale_pollicis_dorsoradiale':L((Tm,'R',-14,-4),(M[1],'R',-16,-13),8,1.5),
'ligamentum_metacarpale_dorsale_2':L((M[2],'P',-14,-15),(M[3],'P',-8,-15),4,1.2),
'ligamentum_metacarpale_dorsale_3':L((M[3],'P',-1,-16),(M[4],'P',6,-18),4,1.2),
'ligamentum_metacarpale_dorsale_4':L((M[4],'P',12,-17),(M[5],'P',19,-17),4,1.2),
'ligamentum_metacarpale_palmare_2':L((M[2],'A',-11,-17),(M[3],'A',-6,-15),4,1.2),
'ligamentum_metacarpale_palmare_3':L((M[3],'A',0,-14),(M[4],'A',5,-15),4,1.2),
'ligamentum_metacarpale_palmare_4':L((M[4],'A',10,-17),(M[5],'A',16,-17),4,1.2),
}
def uni(x):return x/np.linalg.norm(x)
def axe(n,ref):
    v=os_(n)[0];k=np.linalg.eigh(np.cov((v-v.mean(0)).T))[1][:,-1];return k*np.sign(k@ref) if abs(k@ref)>.4 else uni(ref)
def doigts(reg,c):
    """ligaments collatéraux, palmaires ou plantaires, et transverses profonds"""
    main=reg=='manus';O,Rm=main_rep(c) if main else pied_rep(c);pal=-Rm[1] if main else -Rm[2];o={};tete={}
    mt=lambda i:f'os_meta{"carpi" if main else "tarsi"}_{i}_{c}';ph=lambda k,i:f'phalanx_{k}_{reg}_{i}_{c}'
    for i in range(1,6):
        ch=[mt(i),ph('proximalis',i)]
        if i>1:
            if ph('media',i) in NOMS and ph('distalis',i) in NOMS:ch+=[ph('media',i),ph('distalis',i)]
            elif f'phalanx_media_distalis_{reg}_{i}_{c}' in NOMS:ch+=[f'phalanx_media_distalis_{reg}_{i}_{c}']
            else:print('chaine courte',reg,i,c)
        else:ch+=[ph('distalis',i)]
        q=os_(ch[1])[0];q2=os_(ch[2])[0];k=axe(ch[1],q.mean(0)-q2.mean(0));h=(q@k);H=q[h<h.min()+5];H=H-H.mean(0);H=H-(H@k)[:,None]*k;s=np.linalg.eigh(np.cov(H.T))[1][:,-1]
        p=pal
        if main and i==1:p=uni(os_(mt(3))[0].mean(0)-os_(mt(1))[0].mean(0)+pal*15)
        s=s-p*0;p=p-k*(p@k);s2=uni(np.cross(k,p));s=s*np.sign(s@s2)
        if s@s2<.75:s=s2
        medial=Rm[0] if i!=1 or not main else s
        for j,(P,Q) in enumerate(zip(ch,ch[1:])):
            a=axe(P,os_(P)[0].mean(0)-os_(Q)[0].mean(0));b=axe(Q,os_(P)[0].mean(0)-os_(Q)[0].mean(0));vp,vq=surf(P)[0],surf(Q)[0];hp,hq=(vp@a).min(),(vq@b).max();tp=vp[vp@a<hp+8];w=np.ptp(tp@s);tp=vp[vp@a<hp+w*.8]
            art={0:'metacarpophalangeum' if main else 'metatarsophalangeum',1:'interphalangeum_proximale',2:'interphalangeum_distale'}[j]
            if len(ch)==3 and j==1:art='interphalangeum'
            f=lambda V,ax,h,dirn,ep=1.3:V[(lambda e:e[np.argmax(V[e]@dirn)])(np.where(abs(V@ax-h)<ep)[0])]
            su=f'{reg}_{i}' if not(i==1) else ('pollicis' if main else 'hallucis')
            for sg,nm in((1,'ulnare' if main else 'mediale'),(-1,'radiale' if main else 'laterale')):
                S=s*sg*np.sign(s@Rm[0] if abs(s@Rm[0])>.2 or i>1 else 1);x=f(vp,a,hp+w*.42,S-.25*p);y=f(vq,b,hq-w*.16,S+.25*p);ld=np.linalg.norm(x-y)
                o[f'ligamentum_collaterale_{art}_{su}_{nm}']=dict(a=[(P,'W',*x)],b=[(Q,'W',*y)],w=max(2.,w*.3),wb=max(2.2,w*.36),e=np.clip(w*.13,1.,2.2))
            cp=(tp@s).max()/2+(tp@s).min()/2;tq=vq[vq@b>hq-w*.5];cq=(tq@s).max()/2+(tq@s).min()/2;kh=not main and i==1;cq=cp+np.clip(cq-cp,-.08*w,.08*w) if kh else cq;x=f(vp[abs(vp@s-cp)<.15*w],a,hp+w*.6,p);y=f(vq[abs(vq@s-cq)<.15*w],b,hq-w*.12,p);o[f'ligamentum_{"palmare" if main else "plantare"}_{art}_{su}']=dict(a=[(P,'W',*x)],b=[(Q,'W',*y)],w=w*(.4 if kh else .5),wb=w*(.45 if kh else .6),e=np.clip(w*.13,1.,2.),obst=[n for n in NOMS if 'sesam' not in n])
            if j==0:tete[i]=(P,a,hp,w,s*np.sign(s@Rm[0]) if i>1 or not main else s,p,vp,f)
    for i in range(2 if main else 1,5):
        P,a,h,w,s,p,V,f=tete[i];Q,a2,h2,w2,s2,p2,V2,_=tete[i+1];d=uni(os_(Q)[0].mean(0)-os_(P)[0].mean(0));x=f(V,a,h+w*.4,d+.8*p,1.5);y=f(V2,a2,h2+w2*.4,-d+.8*p2,1.5)
        o[f'ligamentum_meta{"carpale" if main else "tarsale"}_transversum_profundum_{i}']=dict(a=[(P,'W',*x)],b=[(Q,'W',*y)],w=w*.45,e=1.5)
    return o
if __name__=='__main__':
    import sys;R0=main_rep();r=faire(D,rep=R0);r2=faire(doigts('manus','dx'))
    O=[R,U]+[Sc,Lu,Tr,Pi,Tm,Td,Ca,Ha]+M[1:];PH=[n for n in NOMS if 'manus' in n and n.endswith('dx')]
    montre(None,'main.png',O,[-38,-28,-32],[32,28,42],'APRL',.12,R0,2,res=r)
    montre(None,'doigts.png',M[1:]+PH,[-75,-65,-175],[45,30,-40],'AP',.18,R0,2,res=r2)
    r3=faire(doigts('pedis','dx'));R1=pied_rep();montre(None,'orteils.png',[n for n in NOMS if('pedis' in n or 'metatarsi' in n) and n.endswith('dx')],[-75,-150,-60],[25,-60,20],'SIL',.15,R1,2,res=r3)
