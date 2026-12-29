import sys;sys.argv=['x','rien'];src=open('/tmp/men/rendu.py').read().split("V=lambda")[0];exec(src)
Z['av']=np.load('/tmp/ep/lisse-avant-hanches.npz');Z['ca']=np.load('/tmp/m8/maillages.npz');C['ca']=(.80,.42,.16);Z['la']=Z['ca'];C['la']=(.10,.45,.60)
o=lambda *k:[('os',n) for n in k];c=lambda *k:[('ca',n) for n in k];l=lambda *k:[('la',n) for n in k]
def cad(q,n,m):
    v=Z[q][n+'/v'];return [v.min(0)-m,v.max(0)+m]
scene('c1',o('scapula_dx','humerus_dx','clavicula_dx')+c('capsula_glenohumeralis_dx'),-15,5,cad('ca','capsula_glenohumeralis_dx',18),700,700)
scene('c2',o('scapula_dx')+l('labrum_glenoideum_dx'),-65,5,cad('ca','labrum_glenoideum_dx',14),700,700)
scene('c3',o('humerus_dx','ulna_dx','radius_dx')+c('capsula_cubiti_dx'),0,0,cad('ca','capsula_cubiti_dx',14),700,700)
scene('c4',o('os_coxae_dx','femur_dx')+c('capsula_coxae_dx'),-10,5,cad('ca','capsula_coxae_dx',18),700,700)
scene('c5',o('os_coxae_dx')+l('labrum_acetabuli_dx'),-65,-12,cad('ca','labrum_acetabuli_dx',14),700,700)
scene('c6',o('femur_dx')+c('zona_orbicularis_dx'),180,5,cad('ca','capsula_coxae_dx',18),700,700)
K=[n+'_dx' for n in('femur','tibia','fibula','patella')]
scene('c7',o(*K)+c('capsula_genus_dx'),165,5,cad('ca','capsula_genus_dx',14),700,700)
scene('c8',o('tibia_dx','fibula_dx','talus_dx','calcaneus_dx','os_naviculare_dx')+c('capsula_talocruralis_dx'),-10,8,cad('ca','capsula_talocruralis_dx',18),700,700)
A=cad('ca','labrum_acetabuli_sn',12)
for q in('av','os'):
    scene('h1'+q,[(q,'os_coxae_sn')],65,-12,A,700,700);scene('h2'+q,[(q,'femur_sn')],-60,15,A,700,700)
