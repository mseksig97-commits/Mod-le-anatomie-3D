from lig import *
from d_pied import L
S,H,K,KS,MA,R1,CC='scapula_dx','humerus_dx','clavicula_dx','clavicula_sn','manubrium_sterni','costa_01_dx','cartilago_costalis_01_dx'
D={
'ligamentum_acromioclaviculare':L((K,'S',-134,8),(S,'S',-151,11),14,2.5),
'ligamentum_coracoacromiale':L([(S,'S',-140,-9),(S,'S',-129,0)],(S,'A',-152,-288),10,2,wb=8),
'ligamentum_coracohumerale':L((S,'N',-134,2,-309),(H,'A',-179,-308),10,3),
'ligamentum_trapezoideum':L((S,'S',-127,-1),(K,'I',-126,8),12,3),
'ligamentum_conoideum':L((S,'S',-117,13),(K,'I',-109,13),6,4,wb=10),
'ligamentum_transversum_scapulae_superius':L((S,'A',-111,-315),(S,'N',-107,32,-318),4,1.5),
'ligamentum_transversum_scapulae_inferius':L((S,'P',-128,-303),(S,'P',-143,-316),6,1.2),
'ligamentum_glenohumerale_superius':L((S,'R',22,-309),(H,'A',-165,-312),5,2),
'ligamentum_glenohumerale_medium':L((S,'R',15,-320),(H,'A',-160,-327),9,2),
'ligamentum_glenohumerale_inferius':L((S,'R',20,-337),(H,'A',-156,-337),14,2.5),
'ligamentum_transversum_humeri':L((H,'A',-162,-318),(H,'A',-178,-318),10,1.2),
'ligamentum_sternoclaviculare_anterius':L((K,'A',-31,-336),(MA,'A',-26,-357),13,2.5),
'ligamentum_sternoclaviculare_posterius':L((K,'P',-29,-336),(MA,'P',-24,-355),13,2.5),
'ligamentum_costoclaviculare':L((R1,'S',-46,-41),(K,'I',-46,-31),11,4),
}
M={'ligamentum_interclaviculare':L((K,'S',-24,-33),(KS,'S',14,-33),6,2.5)}
if __name__=='__main__':
    for n in('clavicula_sn','manubrium_sterni'):print(n,os_(n)[0].min(0).round(),os_(n)[0].max(0).round())
    r={**faire(D),**faire(M)};montre(None,'epaule.png',[S,H,K,KS,MA,R1,CC],[-190,-60,-385],[30,75,-270],'APSR',.25,None,2,res=r)
