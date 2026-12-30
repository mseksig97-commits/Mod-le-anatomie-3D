"""Muscles du cou et de la tête : maillage de chaque étiquette puis passage dans le repère du modèle. Trapèze, élévateur et rhomboïdes refaits avec les vertèbres du cou recalées ; transversaires épineux prolongés jusqu'à C2."""
import sys;sys.path.insert(0,'/tmp/mus')
from mailler_tr import *
import mailler_tr as MT
CR=['os_occipitale','os_sphenoideum','os_frontale'];CP=lambda c:[f'{b}_{c}' for b in('os_temporale','os_parietale','os_zygomaticum','maxilla')]
import mailler_tr;_a=MT._a;VO.update({k[:-2]:_a[k] for k in _a.files if k.endswith('/v') and (k[:-2] in CR+['mandibula','os_hyoideum'] or k.startswith(('os_temporale','os_parietale','os_zygom','maxilla')))})
NC=dict(SSC='musculus_semispinalis_capitis',SPL='musculus_splenius_capitis_et_cervicis',LC='musculus_longissimus_capitis_et_cervicis',RMA='musculus_rectus_capitis_posterior_major',RMI='musculus_rectus_capitis_posterior_minor',OS='musculus_obliquus_capitis_superior',OI='musculus_obliquus_capitis_inferior',TSP='musculi_transversospinales',LEV='musculus_levator_scapulae',TRA='musculus_trapezius',RH='musculus_rhomboideus_major_et_minor',
MAS='musculus_masseter',PTL='musculus_pterygoideus_lateralis',PTM='musculus_pterygoideus_medialis',TEM='musculus_temporalis',BUC='musculus_buccinator',LIN='musculi_linguae',GH='musculi_geniohyoidei',HG='musculus_hyoglossus',MH='musculus_mylohyoideus',DA='venter_anterior_musculi_digastrici',DP='venter_posterior_musculi_digastrici',LCA='musculus_longus_capitis',LCO='musculus_longus_colli',SA='musculus_scalenus_anterior',SM='musculus_scalenus_medius_et_posterior',SCM='musculus_sternocleidomastoideus',THY='musculus_thyrohyoideus',IH='musculi_sternohyoideus_et_sternothyroideus',OMO='venter_inferior_musculi_omohyoidei',PHA='musculi_constrictores_pharyngis',
FRO='venter_frontalis_musculi_occipitofrontalis',ORO='musculus_orbicularis_oculi',OOR='musculus_orbicularis_oris',LLS='musculus_levator_labii_superioris',ZMA='musculus_zygomaticus_major',DAO='musculus_depressor_anguli_oris',MEN='musculus_mentalis',PLA='platysma',RS='musculus_rectus_superior',RM='musculus_rectus_medialis',RL='musculus_rectus_lateralis',RI='musculus_rectus_inferior')
MED=('LIN','GH','PHA','OOR');T2=T(1,3)
def osm(k,c):
    s=CP(c) if k not in MED else CP('dx')+CP('sn')
    if k in('SSC','SPL','LC'):return ['os_occipitale']+s[:1]+C_(1,7)+T(1,4)
    if k in('RMA','RMI','OS','OI'):return ['os_occipitale']+C_(1,3)
    if k=='TSP':return ['os_occipitale']+R(1,12)+C_(2,7)+T(1,12)+L_(1,5)+['os_sacrum','os_coxae']
    if k=='LEV':return ['scapula']+C_(1,7)+T2
    if k=='TRA':return ['scapula','clavicula','os_occipitale']+C_(1,7)+T(1,12)
    if k=='RH':return ['scapula']+C_(6,7)+T(1,6)
    if k in('MAS','PTL','PTM','TEM','BUC'):return ['os_sphenoideum','os_frontale','mandibula']+s
    if k in('LIN',):return ['mandibula','os_hyoideum','os_sphenoideum']+s
    if k in('GH','HG','MH','DA'):return ['mandibula','os_hyoideum']
    if k=='DP':return ['os_temporale_'+c,'os_occipitale','os_hyoideum','mandibula']+C_(1,3)
    if k in('LCA','LCO'):return ['os_occipitale']+C_(1,7)+T2
    if k in('SA','SM'):return C_(2,7)+T2[:1]+R(1,2)
    if k=='SCM':return ['os_temporale_'+c,'os_occipitale','clavicula','manubrium_sterni']+C_(1,7)
    if k in('THY','IH','PHA'):return ['os_hyoideum','manubrium_sterni']+C_(2,7)+(['clavicula'] if k!='PHA' else ['os_occipitale'])
    if k=='OMO':return ['clavicula','scapula']+C_(5,7)
    if k in('OOR','DAO','MEN'):return ['mandibula']+[x for x in s if 'maxilla' in x]
    if k=='PLA':return ['mandibula','clavicula','os_hyoideum','manubrium_sterni']
    return CR[1:]+s
SIG={k:(1.,.8,.8) for k in('RMA','RMI','OS','OI','BUC','HG','MH','LCO','LCA','THY','DA','DP','OMO','SA','PHA')};SIG.update({k:(1.1,.55,.55) for k in('FRO','ORO','OOR','LLS','ZMA','DAO','MEN','PLA')});SIG.update({k:(.7,.6,.6) for k in('RS','RM','RL','RI')});SIG['GH']=(1.7,1.7,1.7);SIG['TRA']=(1.8,1.6,1.6);SIG['TEM']=(1.4,1.1,1.1)
W0=dict(np.load('/tmp/mus/n_cou.npz'))
def masque(k,c):
    N=list(W0['noms']);z=list(map(int,W0['zone']));m=W0['W']==N.index(k+('' if k in MED else '_d' if c=='dx' else '_s'))+1
    if k in('TSP','TRA','LEV','RH'):
        B=np.load(f'/tmp/mus/n_pa{c}.npz' if k=='TSP' else f'/tmp/mus/l_tr{c}.npz');M=list(B['noms']);y=list(map(int,B['zone']));q=B['W']==M.index(k)+1;h={'TSP':1292,'TRA':1235,'LEV':1253}.get(k)
        if h:q[:max(0,h-y[4])]=0;m[h-z[4]:]=0
        U=[f(a,b) for f,a,b in zip((min,max)*3,z,y)];O=np.zeros((U[5]-U[4],U[3]-U[2],U[1]-U[0]),bool)
        H=[]
        if k=='TRA':
            from trap import haut
            h_,w=haut(c);a_,b_=w[4],w[5];m[a_-z[4]:]=0;q[:max(0,b_-y[4])]=0;H=[(h_,w)];U=[f(a,b) for f,a,b in zip((min,max)*3,U,w)];O=np.zeros((U[5]-U[4],U[3]-U[2],U[1]-U[0]),bool)
        for g,e in[(m,z),(q,y)]+H:O[e[4]-U[4]:e[5]-U[4],e[2]-U[2]:e[3]-U[2],e[0]-U[0]:e[1]-U[0]]|=g
        if k=='TRA':
            np.savez_compressed(f'/tmp/mus/trap_{c}.npz',W=O.astype('u1'),zone=U,noms=['TRA'])
        if k=='TSP':   # raccord des deux relevés : contours interpolés entre les coupes 1282 et 1302
            D_=lambda a:nd.distance_transform_edt(a)-nd.distance_transform_edt(~a);i,j=1282-U[4],1302-U[4];A_,B_=D_(O[i]),D_(O[j])
            for q_ in range(i+1,j):O[q_]=(A_*(j-q_)+B_*(q_-i))/(j-i)>0
        if k in('LEV','RH'):print(k,c,'coupes neuf',np.where(m.any((1,2)))[0][[0,-1]]+z[4],'ancien',np.where(q.any((1,2)))[0][[0,-1]]+y[4],flush=True)
        return O,U
    if k in('ORO','OOR'):   # contour arrondi et fente : ellipses posées à l'œil
        cx,cz,a,b,fa,fb=dict(ORO_dx=(476,1127,39,20,17,4.),ORO_sn=(579,1127,39,20,17,4.),OOR=(526,1187,58,21,34,1.6))[k if k=='OOR' else k+'_'+c]
        K_,_y,X_=np.ogrid[z[4]:z[5],0:1,z[0]:z[1]];p_=2.4;m=m&(np.abs((X_-cx)/a)**p_+np.abs((K_-cz)/b)**p_<1)&~(np.abs((X_-cx)/fa)**2+np.abs((K_-cz)/fb)**2<1)
    return m,z
def un_c(a):
    k,c=a;m,(x0,x1,y0,y1,z0,z1)=masque(k,c);MT.OSM[k]=osm(k,c)
    s=tuple(slice(max(0,q.start-8),min(d,q.stop+8)) for q,d in zip(nd.find_objects(m.astype('i1'))[0],m.shape));m=np.pad(m[s],4);o=np.array([s[0].start-4+z0,s[1].start-4+y0,s[2].start-4+x0])
    f,iso=champ(m,SIG.get(k,(1.4,1.3,1.3)),o[0],.4 if k in('FRO','ORO','OOR','LLS','ZMA','DAO','MEN','PLA','RS','RM','RL','RI') else 2.4 if k=='TRA' else 1.2);L,_=nd.label(f>iso);n=np.bincount(L.ravel());n[0]=0;gar=n>=(max(200,.25*n.max()) if k in('ORO','OOR') else n.max());f[(L>0)&~gar[L]]=iso-1;perdu=1-n[gar].sum()/n.sum()
    v,t,_,_=marching_cubes(f,iso);p=vers(v,o,c,k)
    p=lisse_t(p,t);q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    if V<0:t=t[:,::-1]
    return NC[k]+('' if k in MED else f'_{c}'),p.astype('f4'),t.astype('i4'),abs(V)/1000,perdu
if __name__=='__main__':
    seul=sys.argv[1:];J=[(k,c) for k in NC for c in(('dx',) if k in MED else ('dx','sn')) if not seul or k in seul]
    with ProcessPoolExecutor(6) as P:R_=list(P.map(un_c,J))
    O=dict(np.load('/tmp/mus/ventres_c.npz')) if seul else {}
    O.update({n+s:x for n,p,t,V,_ in R_ for s,x in(('/v',p),('/t',t))});np.savez('/tmp/mus/ventres_c.npz',**O)
    for n,p,t,V,e in R_:print(n,len(p),'%.1f cm3'%V,'perdu %.1f %%'%(100*e),p.min(0).round(),p.max(0).round())
