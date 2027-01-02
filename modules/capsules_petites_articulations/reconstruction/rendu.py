import sys;sys.argv=['x','rien'];src=open('/tmp/men/rendu.py').read().split("V=lambda")[0];exec(src)
Z['ca']=np.load('/tmp/m9/maillages.npz');C['ca']=(.80,.42,.16)
K=sorted({k[:-2] for k in Z['ca'].files if k.endswith('/v')});T=sorted({k[:-2] for k in Z['os'].files if k.endswith('/v')})
def vue(n,os,ca,cadre,az,el,m):
    o=[x for x in T if any(y in x for y in os)];c=[x for x in K if any(y in x for y in ca)];f=[x for x in c if any(y in x for y in cadre)];v=np.concatenate([Z['ca'][x+'/v'] for x in f]);scene(n,[('os',x) for x in o]+[('ca',x) for x in c],az,el,[v.min(0)-m,v.max(0)+m],700,700)
cv=['vertebra_cerv','atlas','axis'];tv=['vertebra_thor'];lv=['vertebra_lumb','os_sacrum']
vue('n1',cv,['zygapophysialis_c','lateralis_'],['zygapophysialis_c'],180,5,12)
vue('n2',tv+['costa_'],['capitis','costotr'],['capitis_costae_05_dx','capitis_costae_07_dx'],-40,5,18)
vue('n3',lv,['zygapophysialis_l'],['zygapophysialis_l'],180,5,12)
vue('n4',['temporale_dx','mandibula','zygomaticum_dx','sphenoidale'],['temporomandibularis_dx'],['temporomandibularis_dx'],-75,0,14)
vue('n5',['clavicula_dx','manubrium','costa_01','cartilago_costalis_01'],['sternoclavicularis'],['sternoclavicularis'],0,10,20)
vue('n6',['clavicula_dx','scapula_dx','humerus_dx'],['acromioclavicularis_dx'],['acromioclavicularis_dx'],-10,30,22)
vue('n7',['manus','metacarp','phalan','radius_dx','ulna_dx','os_scaph','os_lun','os_triq','os_pis','os_trap','os_cap','os_ham','sesam'],['manus','metacarpo','carpometa','radiocarpea','pisiformis'],['metacarpophalangea_2_dx','interphalangea_proximalis_manus_3_dx','carpometacarpea_pollicis_dx'],-20,10,24)
vue('n8',['pedis','metatars','hallucis','talus','calcaneus','os_nav','os_cunei','os_cub'],['pedis','metatarso','subtalaris'],['metatarsophalangea_1_dx','metatarsophalangea_4_dx','interphalangea_distalis_pedis_2_dx'],-20,65,14)
