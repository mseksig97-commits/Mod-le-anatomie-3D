"""Ligaments voisins : part dans les os (avant/après correction des hanches) et part dans la capsule"""
import sys;sys.path.insert(0,'/tmp/cp')
from lig import *
import pickle
L=np.load('/tmp/m5/maillages.npz');O=pickle.load(open('/tmp/cp/c.pkl','rb'));A=np.load('/tmp/ep/lisse-avant-hanches.npz');B=np.load('/tmp/cp/lisse_h.npz');h=.4
def vx(v,t,lo,n):
    k=((v[t].max(1)[:,:2]>=lo[:2])&(v[t].min(1)[:,:2]<=(lo+n*h)[:2])).all(1);return voxel(v,t[k],lo,n,h)
N=sorted({k[:-2] for k in L.files if k.endswith('/v')})
for n in N:
    v,t=L[n+'/v'],L[n+'/t'];c=n[-2:]
    if c not in('dx','sn'):continue
    lo=v.min(0)-1;m=np.ceil((v.max(0)+1-lo)/h).astype(int)+1;X=None;r=[]
    for Z in(A,B):
        for b in('femur_'+c,'os_coxae_'+c):
            w=Z[b+'/v']
            if (w.min(0)<v.max(0)).all() and (w.max(0)>v.min(0)).all() and v[:,2].mean()>-960 and v[:,2].mean()<-840 and abs(v[:,0].mean())>45:
                if X is None:X=vx(v,t,lo,m)
                r.append(round(100*(X&vx(w,Z[b+'/t'],lo,m)).sum()/X.sum(),1))
    q=[]
    for k,o in O.items():
        if k[-2:]==c and k.startswith('caps') and (o['v'].min(0)<v.max(0)).all() and (o['v'].max(0)>v.min(0)).all():
            if X is None:X=vx(v,t,lo,m)
            p=100*(X&vx(o['v'],o['t'],lo,m)).sum()/X.sum()
            if p>1:q.append((k,round(p)))
    if r or q:print(n,'fem/cox avant,apres',r,q)
