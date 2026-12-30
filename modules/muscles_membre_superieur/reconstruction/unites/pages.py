"""Teinte de l'écran : la gaine du droit de l'abdomen est montrée comme transparente, donc colorée par le droit qu'elle recouvre."""
import numpy as np
from scipy.spatial import cKDTree as K
def voile(U):
    for s in('dx','sn'):
        r=U[f'musculus_rectus_abdominis_{s}/v'];Tr=U[f'musculus_rectus_abdominis_{s}/T'];k=K(r[:,[0,2]])       # recouvrement jugé de face
        n=f'musculus_obliquus_externus_abdominis_{s}';v=U[n+'/v'];T=U[n+'/T'].astype(float).copy();d,i=k.query(v[:,[0,2]],k=12);c=np.clip((3-d[:,0])/2,0,1)*(v[:,1]<-35);U[n+'/T']=(T*(1-c)+c*np.minimum(T,.1+.9*Tr[i].mean(1))).astype('f4')
    return U
