import numpy as np
from skimage.draw import polygon2mask
a=np.load('/tmp/mus/a12/maillages.npz');b=np.load('/tmp/mus/a14/maillages.npz');av=None
try: av=np.load('/tmp/mus/a12_avant/maillages.npz')
except Exception as e: print(e)
def sec(M,n,z):
    v=M[n+'/v'].astype(float);t=M[n+'/t'];h=v[:,2]-z+1e-6;s=h[t]>0;k=s.any(1)&~s.all(1);g=np.zeros((400,400),int)
    T=t[k];P=[]
    for i,j in((0,1),(1,2),(2,0)):
        x=T[:,i];y=T[:,j];c=(h[x]>0)!=(h[y]>0);u=np.full((len(T),2),np.nan);f=(h[x]/(h[x]-h[y]))[:,None];u[c]=(v[x]+f*(v[y]-v[x]))[c,:2];P.append(u)
    P=np.stack(P,1);seg=P[~np.isnan(P[:,:,0])].reshape(-1,2,2)
    ys=np.arange(-200,200)+.5
    # remplissage pair-impair
    m=np.zeros((400,400),bool)
    for r,y in enumerate(ys):
        c=(seg[:,0,1]>y)!=(seg[:,1,1]>y);q=seg[c]
        if len(q):
            x=np.sort(q[:,0,0]+(y-q[:,0,1])/(q[:,1,1]-q[:,0,1])*(q[:,1,0]-q[:,0,0]))
            for i in range(0,len(x)-1,2):m[r,(np.arange(-200,200)+.5>x[i])&(np.arange(-200,200)+.5<x[i+1])]=1
    return m
for z in range(-420,-700,-25):
    o=[z]
    for c in('dx','sn'):
        L=sec(a,'musculus_latissimus_dorsi_'+c,z);o.append((c,L.sum(),sec(av,'musculus_latissimus_dorsi_'+c,z).sum() if av else 0,[(n[9:15],int((L&sec(b,n+c,z)).sum())) for n in('musculus_iliocostalis_','musculus_longissimus_thoracis_','musculus_obliquus_externus_abdominis_','musculus_serratus_posterior_inferior_')]))
    print(o)
