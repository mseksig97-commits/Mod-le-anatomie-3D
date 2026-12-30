"""Applique le champ de croissance aux autres pièces. suivre_u.py <entrée> <sortie>"""
import sys,re,numpy as np
from scipy import ndimage as nd
z=np.load('/tmp/mu/champ_u.npz');u=z['u'].astype('f4');LO=z['lo'];S=float(z['s']);a=np.load(sys.argv[1]);O={}
for k in a.files:
    O[k]=a[k]
    if k.endswith('/v') and not re.search('intercostalis',k):v=a[k].astype(float);c=((v-LO)/S).T;O[k]=(v+np.stack([nd.map_coordinates(u[...,i],c,order=1,mode='nearest') for i in range(3)],1)).astype('f4')
np.savez(sys.argv[2],**O)
