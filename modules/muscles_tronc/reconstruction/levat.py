import numpy as np
from scipy import ndimage as nd
from scipy.interpolate import PchipInterpolator
from skimage.draw import line
x0,x1,y0,y1,z0,z1=430,650,85,300,1812,1905
Q={}
for l in open('/tmp/mus/g/plancher.txt'):
    if l[0]=='#':continue
    n,c,k,*v=l.split();Q.setdefault(c,{}).setdefault(n,{})[int(k)]=(np.array([[float(a) for a in q.split(',')] for q in v[:-1]]),float(v[-1]))
T=np.linspace(0,1,120)
def ech(p):t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];return np.c_[np.interp(T*t[-1],t,p[:,0]),np.interp(T*t[-1],t,p[:,1])]
for c in('dx','sn'):
    W=np.zeros((z1-z0,y1-y0,x1-x0),'u1')
    for j,n in enumerate(('LA','CO')):
        q=Q[c][n];k=sorted(q);a=np.arange(k[0],k[-1]+1);L=PchipInterpolator(k,np.stack([ech(q[i][0]) for i in k]))(a);L=nd.gaussian_filter1d(L,3,axis=1,mode='nearest');R=PchipInterpolator(k,[q[i][1] for i in k])(a);s=np.ones(W.shape,bool);rr=np.zeros(W.shape,'f4')
        for l,kk in zip(L,a):
            u=(kk-k[0])/(k[-1]-k[0]);co=lambda q,f:f*(1-np.sqrt(1-(1-min(1,q))**2))
            s0,s1=((.0,1-max(0,.55*(1-u/.62))) if n=='CO' else (co(u/.2,.12)*0+co((1-u)/.25,.10),1-co(u/.3,.35)-co((1-u)/.3,.30)))
            i=np.round(l[int(s0*119):int(s1*119)+1]).astype(int)
            for u,w in zip(i[:-1],i[1:]):r,cc=line(u[1]-y0,u[0]-x0,w[1]-y0,w[0]-x0);s[kk-z0,r,cc]=0
        d=nd.distance_transform_edt(s,sampling=(1,.66,.66));ra=np.interp(np.arange(z0,z1),a,R)[:,None,None];W[(d<ra)&(W==0)]=j+1
        print(c,n,'%.1f cm3'%((W==j+1).sum()*.4356/1000))
    np.savez_compressed(f'/tmp/mus/n_pp{c}.npz',W=W,noms=['LA','CO'],zone=[x0,x1,y0,y1,z0,z1])
