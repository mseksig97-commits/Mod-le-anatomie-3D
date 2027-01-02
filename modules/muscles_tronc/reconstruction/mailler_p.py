"""Muscles du reste du tronc : maillage de chaque étiquette puis passage dans le repère du modèle. Grand dorsal refait à partir du nouveau relevé."""
import sys;sys.path.insert(0,'/tmp/mus')
from mailler_tr import *
import mailler_tr as MT
AL=T(5,12)+L_(1,5)+['os_sacrum'];RL=[f'costa_{i:02d}_{c}' for i in range(5,13) for c in('dx','sn')]
NP=dict(RA='musculus_rectus_abdominis',EO='musculus_obliquus_externus_abdominis',IO='musculus_obliquus_internus_abdominis',TA='musculus_transversus_abdominis',QL='musculus_quadratus_lumborum',SPI='musculus_serratus_posterior_inferior',ICO='musculus_iliocostalis',LOG='musculus_longissimus_thoracis',TSP='musculi_transversospinales',SPT='musculus_spinalis_thoracis',LD='musculus_latissimus_dorsi',PMA='musculus_pectoralis_major',LA='musculus_levator_ani',CO='musculus_coccygeus',DIA='diaphragma',CT='centrum_tendineum_diaphragmatis')
P_=R(5,12)+T(9,12)+L_(1,5)+['os_sacrum','os_coxae']
MT.OSM.update({k:P_ for k in('IO','TA','QL')});MT.OSM.update(EO=R(4,12)+T(9,12)+L_(1,5)+['os_sacrum','os_coxae'],RA=R(5,10)+['corpus_sterni','os_coxae']+L_(1,5)+T(9,12),SPI=R(8,12)+T(10,12)+L_(1,3),LA=['os_sacrum','os_coxae'],CO=['os_sacrum','os_coxae'],DIA=RL+AL[2:]+['corpus_sterni'],CT=RL+AL[2:]+['corpus_sterni'])
MT.OSM.update({k:R(1,12)+T(1,12)+L_(1,5)+['os_sacrum','os_coxae'] for k in('ICO','LOG','TSP','SPT')})

SIG=dict(RA=(1.6,1.4,1.4),EO=(1.4,1.1,1.1),IO=(1.4,1.1,1.1),TA=(1.3,1.0,1.0),SPI=(1.4,1.,1.),LA=(1.,1.,1.),CO=(1.,1.,1.),DIA=(1.2,.8,.8),CT=(1.2,.8,.8),QL=(1.6,1.5,1.5),LD=(1.8,1.7,1.7))
def masque(c,k):
    f={'LA':f'pp{c}','CO':f'pp{c}','DIA':'dia','CT':'dia','EO':f'co{c}','PMA':f'co{c}','LD':f'co{c}'}.get(k,f'pa{c}');A=np.load(f'/tmp/mus/n_{f}.npz');N=list(A['noms']);z=list(map(int,A['zone']));m=A['W']==N.index(k)+1
    if k in('LOG','ICO','TSP','SPT'):m[:max(0,1292-z[4])]=0
    if k=='LD':m=nd.distance_transform_edt(~(nd.distance_transform_edt(m,sampling=E_)>1.7),sampling=E_)<1.9
    return m,z
def interieur():
    """rayon de la face interne du gril costal, selon l'angle et la hauteur"""
    from fascias_p import rempl
    q=np.load('/tmp/ep/lisse.npz');v=np.concatenate([q[k] for k in q.files if k.endswith('/v') and k.startswith(('costa_','cartilago_costalis'))]).astype(float);a=np.degrees(np.arctan2(v[:,0],v[:,1]-5));r=np.hypot(v[:,0],v[:,1]-5);i=np.floor((a+180)/2.5).astype(int)%144;j=np.floor((v[:,2]+680)/4).astype(int);k=(j>=0)&(j<60);R_=np.full((144,60),np.inf);np.minimum.at(R_,(i[k],j[k]),r[k]);R_[~np.isfinite(R_)]=np.nan;R_[(np.abs(np.arange(144)*2.5-180)<30)]=np.nan
    R_=np.concatenate([R_[-20:],R_,R_[:20]]);F=rempl(R_,1.)[20:-20];return F,
def dedans(p,F):
    """glisse la paroi vers l'intérieur, sans l'amincir, là où sa face externe entre dans une côte"""
    a=np.degrees(np.arctan2(p[:,0],p[:,1]-5));r=np.hypot(p[:,0],p[:,1]-5);A=(a+180)/2.5-.5;B=np.clip((p[:,2]+680)/4-.5,0,59);m=nd.map_coordinates(F,[A%144,B],order=1,mode='nearest')-1.2
    ex=r-m;ok=(np.abs(a)>32)&(np.abs(a)<165)&(ex>-6)&(ex<9);S_=np.zeros((144,60));np.maximum.at(S_,(np.round(A).astype(int)%144,np.round(B).astype(int)),np.where(ok,np.clip(ex,0,7),0));S_=nd.maximum_filter(S_,3,mode=('wrap','nearest'));S_=nd.gaussian_filter(S_,1.2,mode=('wrap','nearest'))
    d=nd.map_coordinates(S_,[A%144,B],order=1,mode='nearest')*np.clip((r-.55*m)/(.35*m),0,1);print('diaphragme ramené en dedans : moyenne %.1f mm, au plus %.1f'%(d.mean(),d.max()));f=1-d/r;p=p.copy();p[:,0]*=f;p[:,1]=5+(p[:,1]-5)*f;return p
def un_p(a):
    c,k=a;m,(x0,x1,y0,y1,z0,z1)=masque(c,k);R_=[]
    if k=='RA':m[1836-z0:]=0
    s=tuple(slice(max(0,q.start-8),min(d,q.stop+8)) for q,d in zip(nd.find_objects(m.astype('i1'))[0],m.shape));m=np.pad(m[s],4);o=np.array([s[0].start-4+z0,s[1].start-4+y0,s[2].start-4+x0]);J=[(NP[k],m)]
    if k=='RA':   # intersections tendineuses : ce qui manque entre deux segments charnus, dans le prolongement du muscle
        ra=15;M=np.pad(m,((16,16),(8,8),(8,8)));o=o-[16,8,8];d=nd.distance_transform_edt(~M,sampling=(1,2.2,1.2))<ra;g=nd.distance_transform_edt(d,sampling=(1,2.2,1.2))>ra;ga=nd.distance_transform_edt(~M,sampling=E_)
        L,n=nd.label(nd.binary_opening(g&(ga>.5),np.ones((1,2,2))));t=np.bincount(L.ravel());t[0]=0
        zM=np.where(M.any((1,2)))[0];ok=[i for i in range(1,n+1) if t[i]>200 and np.ptp(np.where(L==i)[2])>18];h=np.isin(L,ok);h=nd.binary_dilation(h,iterations=1)&g&~nd.binary_erosion(M);J=[(NP[k],M),('intersectiones_tendineae_musculi_recti_abdominis',h)];print('RA',c,'intersections',[(int(t[i]),(np.where((L==i).any((1,2)))[0][[0,-1]]+o[0]).tolist()) for i in ok],flush=True)
    if k in('DIA','CT'):RI=interieur()
    for nom,m in J:
        f,iso=champ(m,SIG.get(k,(1.8,1.8,1.8)) if 'inter' not in nom else (1.,1.,1.),o[0],3. if k in('LD','EO') else .5 if k in('DIA','CT','LA','CO') or 'inter' in nom else 1.6);L,_=nd.label(f>iso);n=np.bincount(L.ravel());n[0]=0;gar=n>=(max(250,.04*n.max()) if k=='RA' else n.max());f[(L>0)&~gar[L]]=iso-1;perdu=1-n[gar].sum()/n.sum()
        v,t,_,_=marching_cubes(f,iso);p=vers(v,o,c,k);p=dedans(p,*RI) if k in('DIA','CT') else p;p=lisse_t(p,t);q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
        if V<0:t=t[:,::-1]
        R_.append((nom+(f'_{c}' if k not in('DIA','CT') else ''),p.astype('f4'),t.astype('i4'),abs(V)/1000,perdu))
    return R_
if __name__=='__main__':
    seul=sys.argv[1:]
    J=[('dx',k) for k in('DIA','CT')]+[(c,k) for k in NP if k not in('DIA','CT') for c in('dx','sn')]
    if seul:J=[j for j in J if j[1] in seul]
    with ProcessPoolExecutor(5) as P:R_=[r for q in P.map(un_p,J) for r in q]
    O=dict(np.load('/tmp/mus/ventres_p.npz')) if seul else {}
    O.update({n+s:x for n,p,t,V,_ in R_ for s,x in(('/v',p),('/t',t))});np.savez('/tmp/mus/ventres_p.npz',**O)
    for n,p,t,V,e in R_:print(n,len(p),'%.1f cm3'%V,'perdu %.1f %%'%(100*e),p.min(0).round(),p.max(0).round())
