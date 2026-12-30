"""Pose les nappes refaites dans les fichiers de travail et recule le fascia transversalis derrière le transverse. integrer.py <larges.npz> <finis.npz> <autres...>"""
import sys,json,numpy as np
from scipy import ndimage as nd
L=dict(np.load(sys.argv[1]));C0=np.array([0.,-5.]);DT=np.radians(.7);DZ=1.5;Z0=-940
f=sys.argv[2];q=dict(np.load(f));J=json.load(open(f[:-4]+'.json'))
for k in L:
    if k[0]!='_':q[k]=L[k]
for n in {k.split('/')[0] for k in L if k[0]!='_'}:p=q[n+'/v'][q[n+'/t']].astype(float);J[n]=round(abs(float(np.einsum('ij,ij->',p[:,0],np.cross(p[:,1],p[:,2]))))/6000,1)
np.savez(f,**q);json.dump(J,open(f[:-4]+'.json','w'),indent=0)
for f in sys.argv[3:]:
    q=dict(np.load(f))
    for cs,sg in(('dx',-1),('sn',1)):
        k=f'fascia_transversalis_{cs}/v'
        if k not in q:continue
        v=q[k].astype(float);ti=L['_ti_'+cs];a=np.arctan2(sg*(v[:,0]-C0[0]),-(v[:,1]-C0[1]));r=np.hypot(v[:,0]-C0[0],v[:,1]-C0[1]);i=np.clip((a/DT).astype(int),0,ti.shape[0]-1);j=np.clip(((v[:,2]-Z0)/DZ).round().astype(int),0,ti.shape[1]-1)
        ex=r-(ti[i,j]-.6);D=np.zeros(ti.shape);np.maximum.at(D,(i,j),np.nan_to_num(ex,nan=0.).clip(0));D=nd.gaussian_filter(nd.grey_dilation(D,size=(7,7)),2.)*1.15;d=D[i,j];s=np.clip((r-d)/r,.2,1);v[:,0]=C0[0]+(v[:,0]-C0[0])*s;v[:,1]=C0[1]+(v[:,1]-C0[1])*s;q[k]=v.astype('f4');print(f,cs,'fascia reculé de',round(float(d.max()),1),'mm au plus,',int((d>.3).sum()),'points')
    np.savez(f,**q)
