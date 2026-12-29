from lig import *
F,T,B,R='femur_dx','tibia_dx','fibula_dx','patella_dx'
D={
'ligamentum_cruciatum_anterius':dict(a=[(T,'S',-80,9)],b=[(F,'N',-90,30,-1262)],e=6,w=10,wa=13,wb=13),
'ligamentum_cruciatum_posterius':dict(a=[(T,'P',-81,-1289)],b=[(F,'N',-67,20,-1262)],e=7,w=12),
'ligamentum_collaterale_fibulare':dict(a=[(F,'R',23,-1256)],b=[(B,'R',53,-1309)],e=3.5,w=5),
'ligamentum_collaterale_tibiale':dict(a=[(F,'L',17,-1251)],b=[(T,'L',6,-1343)],e=2.5,w=14),
'ligamentum_patellae':dict(a=[(R,'A',-107,-1276),(R,'A',-99,-1282),(R,'A',-91,-1277)],b=[(T,'A',-107,-1325),(T,'A',-88,-1325)],e=4.5),
'ligamentum_popliteum_obliquum':dict(a=[(T,'P',-51,-1296)],b=[(F,'P',-104,-1247)],e=2,w=12),
'ligamentum_popliteum_arcuatum':dict(a=[(B,'P',-104,-1300)],b=[(F,'P',-92,-1258)],e=2,w=9),
'retinaculum_patellae_mediale':dict(a=[(R,'L',-32,-1250),(R,'L',-32,-1272)],b=[(T,'A',-62,-1300),(T,'A',-74,-1318)],e=1.5),
'retinaculum_patellae_laterale':dict(a=[(R,'R',-32,-1250),(R,'R',-32,-1272)],b=[(T,'R',-3,-1297),(T,'R',-8,-1312)],e=1.5),
'ligamentum_capitis_fibulae_anterius':dict(a=[(B,'R',44,-1308)],b=[(T,'R',30,-1300)],e=2.5,w=12),
'ligamentum_capitis_fibulae_posterius':dict(a=[(B,'P',-100,-1308)],b=[(T,'P',-88,-1300)],e=2.5,w=11),
}
if __name__=='__main__':montre(D,'genou.png',[F,T,B,R],[-128,-50,-1350],[-32,72,-1230])
