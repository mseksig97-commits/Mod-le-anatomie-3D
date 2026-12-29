import sys;sys.argv=['x','rien'];src=open('/tmp/men/rendu.py').read().split("V=lambda")[0];exec(src)
Z['lx']=np.load('/tmp/m7/maillages.npz');C['lx']=(.38,.58,.68);Z['ll']=Z['lx'];C['ll']=(.72,.28,.05);Z['mb']=Z['lx'];C['mb']=(.80,.45,.18)
import bmesh
N=[k[:-2] for k in Z['lx'].files if k.endswith('/v')]
s=lambda n:'lx' if n.startswith('cart') else 'mb' if n.startswith(('membr','conus')) else 'll'
A=[('os','os_hyoideum')]+[(s(n),n) for n in N];K=[[-42,-64,-296],[24,-20,-228]]
scene('lx1',A,0,5,K,900,1000);scene('lx2',A,90,5,K,900,1000);scene('lx3',A,180,8,K,900,1000)
# demi-larynx gauche vu de l'intérieur
class D(dict):pass
H={}
for q,n in A:
    if n.endswith('_dx'):continue
    v,t=Z[q][n+'/v'],Z[q][n+'/t'];H[n+'/v']=v;H[n+'/t']=t if n.endswith('_sn') else t[(v[t][:,:,0]>-8.7).all(1)]
for q in('os','lx','ll','mb'):Z[q]=H
scene('lx4',[(q,n) for q,n in A if not n.endswith('_dx')],-90,5,[[-9,-64,-296],[24,-20,-228]],900,1000)
