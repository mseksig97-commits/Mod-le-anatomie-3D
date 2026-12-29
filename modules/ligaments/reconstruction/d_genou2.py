"""Ligaments du genou liés aux ménisques et à la patella (usage : relever.sh ou nouveaux.py)."""
from lig import *
F,T,B,R,MM,ML='femur_dx','tibia_dx','fibula_dx','patella_dx','meniscus_medialis_dx','meniscus_lateralis_dx'
OBS=NOMS+[f'meniscus_{k}_{c}' for k in('medialis','lateralis') for c in('dx','sn')]
D={
# refait : le plan superficiel passe en dehors du plan profond et du ménisque
'ligamentum_collaterale_tibiale':dict(a=[(F,'L',17,-1251)],b=[(T,'L',6,-1343)],e=2.5,w=14,marge=1.9,obst=OBS),
'ligamentum_meniscofemorale_anterius':dict(a=[(ML,'N',-85,31,-1279)],b=[(F,'N',-68,14,-1267)],via=[(-77,23,-1273)],e=1.9,w=4),
'ligamentum_meniscofemorale_posterius':dict(a=[(ML,'N',-84,34,-1279)],b=[(F,'N',-66,31,-1255)],via=[(-75,42,-1269)],e=1.8,w=4),
# trajet repéré sur les cryosections 2244-2245 : bande tendue entre les deux cornes antérieures, en avant des épines tibiales
'ligamentum_transversum_genus':dict(a=[(MM,'N',-82,-7.6,-1283.9)],b=[(ML,'N',-95.9,9,-1285.9)],via=[(-88,.4,-1284.3)],e=1.1,w=3),
'ligamentum_collaterale_tibiale_pars_profunda':dict(a=[(F,'L',14,-1259)],b=[(MM,'L',10,-1282),(MM,'L',18,-1282)],e=1.2,w=10,obst=OBS),
'ligamentum_meniscotibiale_mediale':dict(a=[(MM,'L',y,-1286) for y in(-6,2,10,18,26)],b=[(T,'L',y,-1296) for y in(-3,4,11,18,25)],e=1.),
'ligamentum_meniscotibiale_laterale':dict(a=[(ML,'P',x,-1283) for x in(-90,-96,-102)],b=[(T,'P',x,-1297) for x in(-86,-91,-96)],e=1.),
'ligamentum_patellofemorale_mediale':dict(a=[(F,'L',15,-1241)],b=[(R,'L',-32,-1242),(R,'L',-32,-1254)],e=1.2,w=9),
'ligamentum_meniscopatellare_mediale':dict(a=[(R,'N',-84,-33,-1273)],b=[(MM,'N',-61,-13,-1283)],e=1.2,w=7),
'ligamentum_patellotibiale_mediale':dict(a=[(R,'N',-85,-35,-1274)],b=[(T,'A',-74,-1294)],e=1.2,w=8),
}
