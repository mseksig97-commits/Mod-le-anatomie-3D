"""Ventres de l'avant-bras : mêmes règles que mailler.py ; brachioradial et long extenseur radial prolongés sur les étiquettes du bras."""
import sys,numpy as np
sys.path.insert(0,'/tmp/mus')
from mailler import *
N2=dict(PT='pronator_teres',FCR='flexor_carpi_radialis',FCU='flexor_carpi_ulnaris',FDS='flexor_digitorum_superficialis',FDP='flexor_digitorum_profundus',FPL='flexor_pollicis_longus',PQ='pronator_quadratus',BR='brachioradialis',ECRL='extensor_carpi_radialis_longus',ECRB='extensor_carpi_radialis_brevis',ED='extensor_digitorum',EDM='extensor_digiti_minimi',ECU='extensor_carpi_ulnaris',SUP='supinator',APL='abductor_pollicis_longus_et_extensor_pollicis_brevis',EPL='extensor_pollicis_longus',EI='extensor_indicis')
# coupes extrêmes retenues, lues sur les images (droite ; gauche : environ 12 coupes plus haut au coude, 30 au poignet)
LIMA={'dx':dict(ECRL=(1495,1614),ECRB=(1526,1652),ED=(1532,1722),EDM=(1572,1712),ECU=(1546,1702),SUP=(1536,1612),APL=(1590,1692),EPL=(1622,1712),EI=(1676,1716),FCU=(1540,1724),FDP=(1562,1712),FDS=(1528,1720),FCR=(1540,1652),PT=(1518,1612),FPL=(1598,1712),PQ=(1684,1722),BR=(1424,1622)),
'sn':dict(ECRL=(1483,1600),ECRB=(1510,1622),ED=(1516,1690),EDM=(1556,1684),ECU=(1530,1676),SUP=(1520,1596),APL=(1572,1664),EPL=(1594,1684),EI=(1646,1688),FCU=(1520,1698),FDP=(1546,1688),FDS=(1514,1692),FCR=(1524,1632),PT=(1504,1598),FPL=(1580,1684),PQ=(1652,1698),BR=(1412,1604))}
JOINT={'dx':1522,'sn':1496}
def lisse_lim(b0,b1):pass
def un2(a):
    c,k=a;A=np.load(f'/tmp/mus/l_av{c}.npz');Z0=A['zone'];x0,x1,y0,y1,z0,z1=Z0;lo,hi=LIMA[c][k]
    B=np.load(f'/tmp/mus/l_eb{c}.npz');b=B['zone'];X0,X1=min(x0,b[0]),max(x1,b[1]);Y0,Y1=min(y0,b[2]),max(y1,b[3]);H=np.zeros((z1-b[4],Y1-Y0,X1-X0),bool)
    H[z0-b[4]:,y0-Y0:y1-Y0,x0-X0:x1-X0]=A['W']==list(A['noms']).index(k)+1
    if k in('BR','ECRL'):
        j=JOINT[c];m=B['W']==list(B['noms']).index(k)+1;H[:j-b[4]]=0;H[:j-b[4],b[2]-Y0:b[3]-Y0,b[0]-X0:b[1]-X0]=m[:j-b[4]]
    z0=b[4];x0,y0=X0,Y0;H[:lo-z0]=0;H[hi-z0:]=0
    for q in range(1487 if False else 1488,1500):H[q-z0]=H[(1487 if q<1494 else 1500)-z0] if lo<1488 else H[q-z0]
    e=(1,.66,.66);bb=tuple(slice(max(0,s.start-10),s.stop+10) for s in nd.find_objects(H.astype('i1'))[0]);m=np.pad(H[bb],4);o=np.array([bb[0].start-4+z0,bb[1].start-4+y0,bb[2].start-4+x0]);del H
    r=1.1 if k in('EDM','EPL','EI','ECU','APL') else 1.5
    g=nd.distance_transform_edt(m,sampling=e)>r;m&=nd.distance_transform_edt(~g,sampling=e)<r+.4
    if k in('FDS','FCR','PT','BR','FCU','ECRL'):   # veines et fascia superficiels pris près du coude : ouverture plus forte
        u=(1575 if c=='dx' else 1560)-o[0];r2=2.6 if k in('FDS','FCR') else 2.2;g=nd.distance_transform_edt(m,sampling=e)>r2;h=nd.distance_transform_edt(~g,sampling=e)<r2+.4;m[:max(0,u)]&=h[:max(0,u)]
    L=label(m);n=np.bincount(L.ravel());n[0]=0;m=np.isin(L,np.where(n>max(250,.08*n.max()))[0]);nc=(n>max(250,.08*n.max())).sum()
    d=nd.distance_transform_edt(~m,sampling=e)<2;m=(nd.distance_transform_edt(d,sampling=e)>2)|m
    f=np.where(m,nd.distance_transform_edt(m,sampling=e),-nd.distance_transform_edt(~m,sampling=e)).astype('f4')
    if lo<1487 and hi>1500:
        i,j=1487-o[0],1500-o[0]
        for q in range(i+1,j):f[q]=f[i]*(j-q)/(j-i)+f[j]*(q-i)/(j-i)
    vol=(f>0).sum();f=np.clip(f,-6,6);f=nd.gaussian_filter(f,(2.0,1.8,1.8));iso=np.partition(f.ravel(),-vol)[-vol]
    v,t,_,_=marching_cubes(f,iso);v=v+o;p=np.stack([(2*(v[:,2]+.25)-1024)*.33,(568-2*(v[:,1]+.25))*.33,963-v[:,0]],1)
    p=modele(p,c,('humerus','ulna','radius'));p=lisse_t(p,t);q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    if V<0:t=t[:,::-1]
    return f'{N2[k]}_{c}',p.astype('f4'),t.astype('i4'),abs(V)/1000,nc
if __name__=='__main__':
    with ProcessPoolExecutor(4) as Q:R=list(Q.map(un2,[(c,k) for k in N2 for c in('dx','sn')]))
    np.savez('/tmp/mus/ventres_av.npz',**{n+s:x for n,p,t,V,_ in R for s,x in(('/v',p),('/t',t))})
    for a,b in zip(R[::2],R[1::2]):print(a[0][:-3],'%.1f / %.1f cm3'%(a[3],b[3]),'morceaux',a[4],b[4],'z',a[1][:,2].min().round(),a[1][:,2].max().round(),b[1][:,2].min().round(),b[1][:,2].max().round())
