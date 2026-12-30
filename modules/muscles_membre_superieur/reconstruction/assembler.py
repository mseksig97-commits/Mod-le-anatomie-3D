"""Réunit ventres, tendons et fascias sous leurs identifiants, allège les maillages et mesure volumes et contacts."""
import json,sys,numpy as np,fast_simplification as fs
sys.path.insert(0,'/tmp/mus')
from tendons import M,Z,zone,os_
from fascias import lisse_o,epaissir,EP
from scipy.spatial import cKDTree
T=np.load('/tmp/mus/tendons.npz');N=np.load('/tmp/mus/nappes.npz');O={};R={}
def vol(v,t):q=v[t].astype(float);return float(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6000)
def pose(n,v,t,**k):
    if vol(v,t)<0:t=t[:,::-1]
    O[n+'/v']=v.astype('f4');O[n+'/t']=t.astype('i4');O[n+'/comble']=np.zeros(len(v),bool)
    e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);c=np.unique(e,axis=0,return_counts=True)[1];R[n]=dict(volume_cm3=round(vol(v,t),1),triangles=len(t),aretes_non_manifold=int((c!=2).sum()),**k)
def sortir(w,n):
    # après lissage, ramène à la surface les rares sommets entrés dans l'os
    for b in('humerus','scapula','clavicula','radius','ulna'):
        a,m,K=os_(b+n[-3:]);d,i=K.query(w,distance_upper_bound=6);q=np.isfinite(d);j=i[q];s=((w[q]-a[j])*m[j]).sum(1);w[q]+=np.maximum(.1-s,0)[:,None]*m[j]
    return w
for S,f in((M,lambda n:'musculus_'+n),(T,lambda n:n)):
    for k in S:
        if k[-1]!='v':continue
        n=k[:-2];v,t=S[k],S[n+'/t'];w,u=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(t,np.int32),target_reduction=.6,agg=3);u=np.asarray(u);w=lisse_o(np.asarray(w),u,90 if S is M else 6)[0];w=sortir(w,n) if S is M else w;d=cKDTree(w).query(v[::7])[0];pose(f(n),w,u,ecart_max=round(float(d.max()),2))
for k in N.files:
    if k[-1]=='v':n=k[:-2];pose(n,*epaissir(N[k],N[n+'/t'],1.0 if 'laterale' in n else EP))
np.savez_compressed('/tmp/mus/a10/maillages.npz',**O);json.dump(R,open('/tmp/mus/mesures.json','w'),indent=1)
# étendue du contact tendon-os
for c in('dx','sn'):
    for q in('supraspinatus','infraspinatus','teres_minor','subscapularis','teres_major'):
        v,n,t=os_('humerus_'+c);w=O[f'tendo_{q}_{c}/v'];i=np.where(cKDTree(w).query(v)[0]<1.6)[0];x=v[i];print(q,c,len(i),'AP %.0f'%np.ptp(x[:,1]),'x %.0f'%np.ptp(x[:,0]),'z %.0f'%np.ptp(x[:,2]))
print(len(R),'pieces',sum(r['triangles'] for r in R.values()),'tri; non fermées',[(n,r['aretes_non_manifold']) for n,r in R.items() if r['aretes_non_manifold']]);print({n:r['volume_cm3'] for n,r in R.items()})
