"""Côté gauche : repères miroir (miroir.py), mêmes règles que seg_tr.py."""
import sys
sys.path.insert(0,'/tmp/mus')
from seg_tr import *
def main(man=None,seuil=80):
    A=np.load('/tmp/mus/m_trsn.npz');zone=A['zone'];x0,x1,y0,y1,z0,z1=zone;mk=A['E'].astype('i4');L0=list(A['noms']);I=np.load('/tmp/mus/vt.npy',mmap_mode='r')[z0-1001:z1-1001,y0-30:y1-30,x0-130:x1-130].astype('f4')
    R,Gr,B=(nd.gaussian_filter(I[...,k],(.5,.7,.7)) for k in range(3))
    osn=[os.path.basename(p)[4:-5] for p in glob.glob('/tmp/mus/rec_*.json')];osn=[n for n in osn if n.startswith(('costa','vert','clav','scap','hum','manu','corp')) and not n.endswith('_dx')]
    O=seg.os_masque(osn,x0,x1,y0,y1,z0,z1);F=np.zeros(O.shape,bool);B2=np.load('/tmp/mus/l_ebsn.npz');W0=B2['W'];N=list(B2['noms']);a=B2['zone'];gard=[N.index(n)+1 for n in('SS','IS','TMi','SSc','D','CB','BB','TLo','TLa','TMe','BRA') if n in N]
    s=[slice(max(p,q),min(r,t)) for p,r,q,t in((z0,z1,a[4],a[5]),(y0,y1,a[2],a[3]),(x0,x1,a[0],a[1]))];F[tuple(slice(u.start-o,u.stop-o) for u,o in zip(s,(z0,y0,x0)))]=np.isin(W0[tuple(slice(u.start-o,u.stop-o) for u,o in zip(s,(a[4],a[2],a[0])))],gard)
    IN=cage(zone,'sn',O);M=(Gr<seuil)&(R>B*1.2)&(R>24)&~O&~F;M=nd.binary_opening(M,np.ones((1,2,2)));i=L0.index('IN')+1;mk[mk==i]=0;mk[~M]=0;mk[IN&M]=i;_,G=lire('/tmp/mus/g/tronc_sn.txt');Q=lignes(G,L0,mk.shape,x0,y0,z0,z1)
    for j in np.unique(Q[Q>0]):
        for k in np.where((Q==j).any((1,2)))[0]:h=mk[k];h[h==j]=0
    m=(Q>0)&~O;mk[m]=Q[m]
    co=nd.gaussian_filter(I[...,1],(.3,.6,.6));C=co-nd.grey_opening(co,(1,7,7))+.15*co;W=watershed(C,mk,mask=M|(mk>0))
    np.savez_compressed('/tmp/mus/l_trsn.npz',W=W.astype('u1'),noms=L0,zone=zone,O=O);print({n:round(float((W==i+1).sum()*.4356/1000),1) for i,n in enumerate(L0)})
if __name__=='__main__':main()
