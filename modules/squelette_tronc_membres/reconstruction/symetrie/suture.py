"""Referme la suture sagittale ouverte par la moyenne des deux côtés : le bord médial du pariétal droit est ramené contre le plan médian, effet éteint à 45 mm ; gauche = miroir. Mesure les autres paires médianes."""
import numpy as np
from scipy.ndimage import gaussian_filter1d as G, minimum_filter1d as Mi
P='/tmp/ep/lisse.npz';O=dict(np.load(P));A=np.load('/mnt/project-files/squelette/donnees-de-travail/maillages-260-avant-symetrie.npz')
v=O['os_parietale_dx/v'].astype(float);c=np.array([10.,-105.]);th=np.degrees(np.arctan2(v[:,2]-c[1],v[:,1]-c[0]));u=-v[:,0]
near=u<25;lo,hi=np.percentile(th[near],[.2,99.8]);b=np.arange(lo,hi+1,1.);g=np.array([u[near&(abs(th-t)<.8)].min() if (near&(abs(th-t)<.8)).any() else np.nan for t in b]);ok=~np.isnan(g);g=np.interp(b,b[ok],g[ok])
bons=np.where(g<1.5)[0];i0,i1=bons[0],bons[-1];E=np.clip((b-b[i0]+16)/16,0,1);E=E*E*(3-2*E);print('suture de',b[i0].round(),'à',b[i1].round(),'degrés')
print('ouverture par côté avant',g.round(1).max(),'degrés',lo.round(),hi.round())
for _ in range(3):
    g=np.array([u[near&(abs(th-t)<.8)].min() if (near&(abs(th-t)<.8)).any() else 0 for t in b]);d=np.interp(th,b,G(g,.6))
    h=np.clip(g-.1,0,None);h[:i0]=h[i0];h[i1:]=h[i1];d=np.interp(th,b,G(h,1.)*E)
    s=np.clip((u-np.interp(th,b,g))/45,0,1);w=1-s*s*(3-2*s);u=np.maximum(u-np.clip(d,0,None)*w,.05)
g=np.array([u[near&(abs(th-t)<.8)].min() for t in b if (near&(abs(th-t)<.8)).any()]);print('après, sur la suture',g[i0:i1].max().round(2))
n=np.stack([-u,v[:,1],v[:,2]],1);print('déplacement max',np.abs(n-v).max().round(1))
O['os_parietale_dx/v']=n.astype('f4');O['os_parietale_sn/v']=(n*[-1,1,1]).astype('f4')
t=O['os_parietale_dx/t'];O['os_parietale_sn/t']=t[:,::-1].copy();np.savez(P,**O)
for k in sorted(O):
    if k.endswith('_dx/v') and not k.startswith('dens'):
        s=k[:-5];f=lambda Z:(-Z[s+'_dx/v'][:,0]).min()+Z[s+'_sn/v'][:,0].min()
        if s+'_sn/v' in A.files and k in A.files and f(A)<8 and s.startswith('os_') and A[k][:,2].mean()>-330:print(s,'écart médian avant',round(float(f(A)),1),'après',round(float(f(O)),1))
