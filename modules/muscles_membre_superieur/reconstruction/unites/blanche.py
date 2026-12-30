"""Ligne blanche fine et ventre aplati, après le lissage. blanche.py <dossier> <autres.npz> ..."""
import sys,glob,re,numpy as np
from scipy import ndimage as nd
from masse import bords,deplacer_blanche,scene
import open3d as o3d
D=sys.argv[1];b=bords(D);O=np.load('/tmp/ep/lisse.npz');x,z=np.meshgrid(np.arange(-200,201,4.),np.arange(-960,-439,4.),indexing='ij')
def avant(s):r=np.stack([x,0*x-300,z,0*x,0*x+1,0*x],-1).astype('f4');return s.cast_rays(o3d.core.Tensor(r))['t_hit'].numpy()-300
os_=avant(scene([(O[k],O[k[:-1]+'t']) for k in O.files if k.endswith('/v') and re.search('cost|xiph|stern|coxae',k)]));os_=nd.minimum_filter(np.where(np.isfinite(os_),os_,300),5)
ex=avant(scene([(lambda q:(q['v'],q['t']))(np.load(f'{D}/musculus_obliquus_externus_abdominis_{c}.npz')) for c in('dx','sn')]));ex=np.where(np.isfinite(ex),ex,300)
b['libre']=nd.gaussian_filter(nd.minimum_filter(np.where(os_>=299,60,np.clip(os_-ex-12,0,60)),9),6)
for f in glob.glob(D+'/*abdominis*.npz'):q=dict(np.load(f));q['v']=deplacer_blanche(q['v'].astype(float),b).astype('f4');np.savez(f,**q)
for f in sys.argv[2:]:
    q=dict(np.load(f))
    for k in q:
        if k.endswith('/v') and re.search('abdominis|transversalis|abdom',k):q[k]=deplacer_blanche(q[k].astype(float),b).astype('f4')
    np.savez(f,**q)
e=bords(D);print('ligne blanche, largeur (mm)',[(int(e['z'][i]),round(float(e['dx'][i]+e['sn'][i]),1)) for i in range(2,len(e['z']),8)])
