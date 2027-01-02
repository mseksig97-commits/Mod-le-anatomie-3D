"""Muscles de la main : mêmes règles que mailler.py, ouverture plus fine ; lombricaux complétés par un cylindre le long de leur trajet relevé."""
import sys,numpy as np
sys.path.insert(0,'/tmp/mus')
from mailler import *
N3=dict(APB='abductor_pollicis_brevis',FPB='flexor_pollicis_brevis',OP='opponens_pollicis',ADP='adductor_pollicis',ADM='abductor_digiti_minimi_manus',FDMB='flexor_digiti_minimi_brevis_manus',ODM='opponens_digiti_minimi_manus',PB='palmaris_brevis',
 **{f'LU{i}':f'lumbricalis_manus_{i}' for i in(1,2,3,4)},**{f'IOD{i}':f'interosseus_dorsalis_manus_{i}' for i in(1,2,3,4)},**{f'IOP{i}':f'interosseus_palmaris_{i}' for i in(1,2,3)})
OSH=('os_metacarpi_1','os_metacarpi_2','os_metacarpi_3','os_metacarpi_4','os_metacarpi_5','os_hamatum','os_trapezium','os_capitatum')
def un3(a):
    c,k=a;A=np.load(f'/tmp/mus/l_ma{c}.npz');x0,x1,y0,y1,z0,z1=A['zone'];H=A['W']==list(A['noms']).index(k)+1;e=(1,.66,.66);s=nd.find_objects(H.astype('i1'))[0];s=tuple(slice(max(0,q.start-6),q.stop+6) for q in s);h=H[s];u=3
    o=np.array([s[0].start+z0,s[1].start+y0,s[2].start+x0],float)
    fin=k[:2] in('LU','PB')
    if not fin:
        r=.9;m=np.pad(h,4);g=nd.distance_transform_edt(m,sampling=e)>r;m=nd.distance_transform_edt(~g,sampling=e)<r+.3;m&=np.pad(h,4)|(nd.binary_dilation(np.pad(h,4)));L=label(m);n=np.bincount(L.ravel());n[0]=0;m=np.isin(L,np.where(n>max(60,.12*n.max()))[0])
    else:m=np.pad(h,4)
    f=np.where(m,nd.distance_transform_edt(m,sampling=e),-nd.distance_transform_edt(~m,sampling=e))+0.
    o-=4
    if k[:2]=='LU':
        zz=[q for q in range(len(m)) if m[q].any()];C=np.array([np.argwhere(m[q]).mean(0) for q in zz]);C=np.stack([nd.gaussian_filter1d(C[:,i],3,mode='nearest') for i in(0,1)],1);Q=np.concatenate([C[:-1]*(1-w)+C[1:]*w for w in(0,.25,.5,.75)]+[C[-1:]]);qz=np.concatenate([np.array(zz[:-1])+w*np.diff(zz) for w in(0,.25,.5,.75)]+[zz[-1:]])
        G=np.stack(np.indices(m.shape),-1)*np.array(e);d=cKDTree(np.c_[qz,Q*.66]).query(G)[0];f=np.maximum(np.minimum(f,2.2),1.75-d)
    if k=='PB':f=f+.45
    m=f>0;vol=m.sum();f=nd.gaussian_filter(np.clip(f,-4,4),(.9,1.2,1.2) if not fin else (.6,.8,.8));iso=np.partition(f.ravel(),-vol)[-vol]
    f=nd.zoom(f,(1,1,1));v,t,_,_=marching_cubes(np.pad(f,1,constant_values=-4),iso);v=v-1+o;p=np.stack([(2*(v[:,2]+.25)-1024)*.33,(568-2*(v[:,1]+.25))*.33,963-v[:,0]],1)
    p=modele(p,c,OSH);p=lisse_t(p,t,14);q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    if V<0:t=t[:,::-1]
    return f'{N3[k]}_{c}',p.astype('f4'),t.astype('i4'),abs(V)/1000,label(np.pad(f,1,constant_values=-4)>iso).max()
if __name__=='__main__':
    with ProcessPoolExecutor(4) as Q:R=list(Q.map(un3,[(c,k) for k in N3 for c in('dx','sn')]))
    np.savez('/tmp/mus/ventres_ma.npz',**{n+s:x for n,p,t,V,_ in R for s,x in(('/v',p),('/t',t))})
    for a,b in zip(R[::2],R[1::2]):print(a[0][:-3],'%.2f / %.2f cm3'%(a[3],b[3]),'morceaux',a[4],b[4])
