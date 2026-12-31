"""Côté gauche = miroir du droit, et bord médial tenu à droite du plan médian. miroir.py <fichier.npz> [volumes.json]"""
import sys,json,numpy as np
f=sys.argv[1];d=dict(np.load(f));J=json.load(open(sys.argv[2])) if len(sys.argv)>2 else None
for n in {k.rsplit('/',1)[0] for k in d}:
    if not n.endswith('_dx'):continue
    v=d[n+'/v'].astype(float);x=v[:,0]
    if x.max()>-.1:q=x>-1.;v[q,0]=-.1-.9*np.exp(-(x[q]+1.)/.9);d[n+'/v']=v.astype('f4')
    m=n[:-2]+'sn';d[m+'/v']=(d[n+'/v']*[-1,1,1]).astype('f4');d[m+'/t']=d[n+'/t'][:,::-1].copy()
    for k in('T','uv','tour','comble'):
        if f'{n}/{k}' in d:d[f'{m}/{k}']=d[f'{n}/{k}']
    if n+'/p' in d:d[m+'/p']=(d[n+'/p']*[-1,1,1]).astype('f4')
    if J is not None and n in J:p=v[d[n+'/t']];J[n]=J[m]=round(abs(float(np.einsum('ij,ij->',p[:,0],np.cross(p[:,1],p[:,2]))))/6000,1)
np.savez(f,**d)
if J is not None:json.dump(J,open(sys.argv[2],'w'),indent=0)
