"""Rapproche de l'os une attache décollée par la posture : déplacement doux, 12 mm de portée. coller_sym.py <finis.npz> : côté droit"""
import sys,numpy as np
from scipy.spatial import cKDTree as K
F=dict(np.load(sys.argv[1]));O=np.load('/tmp/ep/lisse.npz')
for m,b,z in(('rectus_abdominis','processus_xiphoideus',None),('pronator_teres','radius',None),('abductor_pollicis_brevis','phalanx_proximalis_manus_1',None),('flexor_pollicis_brevis','phalanx_proximalis_manus_1',None),('rhomboideus_major_et_minor','vertebra_thoracica_03',None),('rhomboideus_major_et_minor','vertebra_thoracica_04',None),('extensor_digiti_minimi','phalanx_proximalis_manus_5',None)):
    k=f'musculus_{m}_dx/v';v=F[k].astype(float);bn=b if 'vertebra' in b or 'xiph' in b else b+'_dx';o=O[bn+'/v'].astype(float);T=K(o)
    d,i=T.query(v);j=d.argmin();d0=d[j];U=np.zeros(v.shape)
    if .3<d0<14:
        s=max(8.,d0*1.6);u=(o[i[j]]-v[j])*(1+.4/d0);w=np.exp(-((v-v[j])**2).sum(1)/(2*s*s));v=v+w[:,None]*u;F[k]=v.astype('f4')
    print(m,b,'écart',round(float(d0),1),'->',round(float(T.query(v)[0].min()),1))
np.savez(sys.argv[1],**F)
