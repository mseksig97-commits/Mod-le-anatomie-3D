"""Tendon d'insertion du droit de l'abdomen sur la crête et la symphyse du pubis."""
import sys;sys.path[:0]=['/tmp/mus']
from tendons_tr import *
import tendons as TT
from tendons_tr import _L
P=np.load('/tmp/mus/ventres_p.npz')
for k in _L.files:
    if k.startswith('os_coxae'):Z[k]=_L[k]
O={}
for c in('dx','sn'):
    b='os_coxae_'+c;m=P[f'musculus_rectus_abdominis_{c}/v'].astype(float);z=pres(b,np.concatenate([zone(b,'Crista pubica')]),4);sg=-1 if c=='dx' else 1
    m=m[m[:,2]>-868];print(c,z.mean(0).round(),z.min(0).round(),z.max(0).round());bas=m[m[:,2]<m[:,2].min()+6]
    v,t,V=tendon(m,z,[b],bout=bas.mean(0),rv=34,L=10,N=420,h=1.0,r=1.0,prof=8);O[f'tendo_musculi_recti_abdominis_{c}/v'],O[f'tendo_musculi_recti_abdominis_{c}/t']=v,t;print('%.1f cm3'%V,v.min(0).round(),v.max(0).round())
np.savez('/tmp/mus/tendons_p.npz',**O)
