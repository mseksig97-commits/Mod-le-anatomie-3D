"""Contrôles : chevauchements (part des sommets d'une pièce dans une autre), étanchéité"""
import sys;sys.path.insert(0,'/tmp/cp')
from lig import *
import pickle
O=pickle.load(open('/tmp/cp/c.pkl','rb'));Lg=np.load('/tmp/m5/maillages.npz')
def dans(v,w,t):
    lo=np.maximum(v.min(0),w.min(0))-1;hi=np.minimum(v.max(0),w.max(0))+1
    if (hi<=lo).any():return 0,0
    n=np.ceil((hi-lo)/.4).astype(int)+1;B=voxel(w,t[((w[t].max(1)[:,:2]>=lo[:2])&(w[t].min(1)[:,:2]<=hi[:2])).all(1)],lo,n,.4);A=voxel(*v_t,lo,n,.4);k=A&B;return k.sum()*.064,(nd.distance_transform_edt(k,sampling=.4).max() if k.any() else 0)
for n,o in O.items():
    v_t=(o['v'],o['t']);R=[]
    for m in NOMS:
        w,t=os_(m)
        if (w.min(0)<o['v'].max(0)).all() and (w.max(0)>o['v'].min(0)).all():
            a,b=dans(o['v'],w,t)
            if a>8:R.append((m,round(a),round(float(b),1)))
    for m in O:
        if m!=n and m[-2:]==n[-2:] and ('labrum' in m or 'zona' in m):
            a,b=dans(o['v'],O[m]['v'],O[m]['t'])
            if a>8:R.append((m,round(a),round(float(b),1)))
    q=o['v'][o['t']];print(n,'vol %.2f cm3'%(abs(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2])))/6000),R)
