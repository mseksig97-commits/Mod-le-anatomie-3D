"""net_tr.py côté : borne chaque muscle autour de ses repères (droite) ou de l'étiquette miroir (gauche), dans sa hauteur lue, sans passer la ligne médiane, et garde les grands morceaux."""
import sys,numpy as np,json
sys.path.insert(0,'/tmp/mus')
from seg_tr import *
from concurrent.futures import ThreadPoolExecutor
CIB=['TRA','LEV','RH','SA','LD','PMA','PMI','SUB','TMA'];CAP=dict(TRA=9,LEV=9,RH=8,SA=8.5,LD=15,PMA=12,PMI=7.5,SUB=4,TMA=16)
FIN_G=1381  # bas du grand rond à gauche, relu sur les coupes
# correction de hauteur du côté gauche (coupes), lue après coup
def mediane(z0,z1):
    from ovl import transf
    Z=np.load('/tmp/ep/lisse.npz');P=[];S=[]
    for n in ['cervicalis_%d'%i for i in range(3,8)]+['thoracica_%02d'%i for i in range(1,13)]+['lumbalis_%d'%i for i in range(1,4)]:
        v=transf('vertebra_'+n,Z[f'vertebra_{n}/v'].astype(float));m=v[:,1]>np.quantile(v[:,1],.88);P.append((963-v[m,2].mean(),(1024+v[m,0].mean()/.33)/2-.25))
    for n in('manubrium_sterni','corpus_sterni'):
        v=transf(n,Z[n+'/v'].astype(float))
        for q in(.1,.5,.9):
            z=np.quantile(v[:,2],q);m=abs(v[:,2]-z)<6;S.append((963-z,(1024+(v[m,0].min()+v[m,0].max())/2/.33)/2-.25))
    k=np.arange(z0,z1);P.sort();S.sort();return np.interp(k,*zip(*P)),np.interp(k,*zip(*S))
def main(c):
    A=dict(np.load(f'l_tr{c}.npz'));W=A.get('W0',A['W']).copy();N=list(A['noms']);x0,x1,y0,y1,z0,z1=A['zone'];iT,iL=N.index('TMA')+1,N.index('LD')+1;kb=(1393 if c=='dx' else FIN_G)-z0;q=W[kb:];q[q==iT]=iL;mp,ma=mediane(z0,z1);X=np.arange(x0,x1);V=np.zeros_like(W)
    if c=='dx':_,G=lire('g/tronc_dx.txt')
    else:M=np.load('m_trsn.npz')['L'];Q=lignes(lire('g/tronc_sn.txt')[1],N,W.shape,x0,y0,z0,z1)
    def un(n):
        i=N.index(n)+1;m=W==i;out=np.zeros(m.shape,bool);
        if c=='dx':
            q=np.zeros(m.shape,bool);H={}
            for a,K in G.items():
                if nom(a)!=n:continue
                ks=sorted(K)
                for k in range(max(ks[0],z0),min(ks[-1],z1-1)+1):
                    p0=max(r for r in ks if r<=k);p1=min(r for r in ks if r>=k);w=0 if p0==p1 else (k-p0)/(p1-p0);p=reech(K[p0],13)*(1-w)+reech(K[p1],13)*w
                    for u,v in zip(p[:-1],p[1:]):
                        yy,xx=ligne(int(u[1]-y0),int(u[0]-x0),int(v[1]-y0),int(v[0]-x0));ok=(yy>=0)&(xx>=0)&(yy<q.shape[1])&(xx<q.shape[2]);q[k-z0][yy[ok],xx[ok]]=1
            cap=CAP[n]
        else:q=M==i;cap=4.5;l=Q==i;kk=l.any((1,2))
        for k in range(len(m)):
            if (q[k].any() or (c=='sn' and kk[k])) and m[k].any():
                h=m[k]&(nd.distance_transform_edt(~q[k])*.66<cap)
                if c=='sn' and kk[k]:h=m[k]&(nd.distance_transform_edt(~l[k])*.66<CAP[n])
                med=(ma if n in('PMA','PMI','SUB') else mp)[k];h&=(X<med) if c=='dx' else (X>med);out[k]=h
        for z in range(1488,1500):out[z-z0]=out[(1487 if z<1494 else 1500)-z0]   # coupes abîmées
        # ouverture : enlève peau, veines et ponts minces
        e=(1,.66,.66);b=nd.find_objects(out.astype('i1'))[0];b=tuple(slice(max(0,s.start-4),s.stop+4) for s in b);b0=b;o=np.pad(out[b],3);r=.75 if n in('SUB','LEV','PMI') else 1.5 if n=='TRA' else .95
        g=nd.distance_transform_edt(o,sampling=e)>r;o&=nd.distance_transform_edt(~g,sampling=e)<r+.7;L,_=nd.label(o,np.ones((3,3,3)));t=np.bincount(L.ravel());t[0]=0;o=(t>max(300,.03*t.max()))[L][3:-3,3:-3,3:-3]
        if c=='sn' and n=='SA':   # lame mince et pâle, coupes 1302 à 1352 : ruban de 3,6 mm autour du tracé lu
            l=np.zeros(m.shape,bool);l[1302-z0:1353-z0]=(Q==i)[1302-z0:1353-z0];b=(slice(1255-z0,1530-z0),slice(0,W.shape[1]),slice(0,230));o2=np.zeros(m.shape,bool);o2[b0]=o;tub=nd.distance_transform_edt(~l[b],sampling=(1,.66,.66))<1.8;o=o2[b]|(tub&~A['O'][b]);return n,i,b,o,1
        return n,i,b,o,(t>max(300,.03*t.max())).sum()
    with ThreadPoolExecutor(4) as E:
        for n,i,b,o,nb in E.map(un,CIB):
            V[b][o]=i;k=np.where(o.any((1,2)))[0]+b[0].start+z0;print(n,round(o.sum()*.4356/1000,1),'cm3',nb,'morceaux, coupes',k[0],k[-1])
    A['W0']=W;A['W']=V;np.savez_compressed(f'l_tr{c}.npz',**A)
if __name__=='__main__':main(sys.argv[1])
