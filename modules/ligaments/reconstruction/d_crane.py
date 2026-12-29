from lig import *
from d_pied import L
O,T,S,MB,HY,C1,C2='os_occipitale','os_temporale_dx','os_sphenoideum','mandibula','os_hyoideum','vertebra_cervicalis_1','vertebra_cervicalis_2'
M={
'ligamentum_apicis_dentis':L((C2,'N',-10,-15,-185.5),(O,'N',-10,-15,-181),4,1.5),
'ligamentum_transversum_atlantis':L((C1,'N',-18,-11,-196),(C1,'N',-1,-11,-196),8,2.5,via=[(-10,-4,-196)]),
'fasciculi_longitudinales_ligamenti_cruciformis_atlantis':L((O,'N',-10,-13,-177),(C2,'N',-10,-8,-214),6,1.2,marge=3.2),
'membrana_tectoria':L([(O,'N',-15,-19,-171),(O,'N',-10,-19,-171),(O,'N',-5,-19,-171)],[(C2,'N',-14,-9,-221),(C2,'N',-10,-9,-221),(C2,'N',-6,-9,-221)],10,1.2,via=[[(-15,-7,-184),(-10,-6,-184),(-5,-7,-184)],[(-15,0,-196),(-10,1,-196),(-5,0,-196)],[(-14,-5,-210),(-10,-5,-210),(-6,-5,-210)]],fixe=True),
'membrana_atlantooccipitalis_anterior':L([(O,'I',-22,-17),(O,'I',-10,-21),(O,'I',2,-17)],[(C1,'S',-22,-20),(C1,'S',-9,-27),(C1,'S',4,-20)],24,1.2),
'membrana_atlantooccipitalis_posterior':L([(O,'I',-22,12),(O,'I',-10,20),(O,'I',3,12)],[(C1,'S',-27,7),(C1,'S',-10,13),(C1,'S',10,7)],30,1.),
'membrana_atlantoaxialis_anterior':L([(C1,'I',-18,-21),(C1,'I',-9,-26),(C1,'I',0,-21)],[(C2,'A',-17,-217),(C2,'A',-10,-219),(C2,'A',-3,-217)],18,1.2),
'membrana_atlantoaxialis_posterior':L([(C1,'P',-25,-206),(C1,'P',-10,-208),(C1,'P',5,-206)],[(C2,'P',-22,-212),(C2,'P',-10,-211),(C2,'P',3,-212)],28,1.),
}
D={
'ligamentum_alare':L((C2,'N',-14,-12,-188),(O,'N',-21,-8,-187),6,4),
'ligamentum_atlantooccipitale_laterale':L((O,'I',-36,-3),(C1,'S',-39,-10),5,1.5),
'ligamentum_laterale_articulationis_temporomandibularis':L((T,'R',-39,-165),(MB,'R',-27,-183),10,2,wb=6),
'ligamentum_sphenomandibulare':L((S,'N',-40,-28,-174),(MB,'N',-43,-45,-201),3,1.2,wb=8),
}
if __name__=='__main__':
    r={**faire(M),**faire(D)};c1=os_(C1)[0];m=(c1.min(0)+c1.max(0))/2;K=[O,T,S,'os_temporale_sn',C1,C2,MB,HY]
    lo,hi=m-[45,45,45],m+[45,45,40]
    montre(None,'cou.png',K[:6],lo-[0,0,10],hi,'PA',.2,None,2,res=r);montre(None,'cou2.png',[O,C1,C2],[m[0]-.5,lo[1],lo[2]],hi,'R',.15,None,2,res=r);montre(None,'cou3.png',[O,T,S,C1,C2],[-50,m[1]-10,-235],[30,30,-160],'P',.15,None,1,res=r)
    montre(None,'macho.png',[T,S,MB,HY,'os_zygomaticum_dx'],[-85,-90,-260],[-15,20,-145],'RLP',.2,None,3,res=r)
