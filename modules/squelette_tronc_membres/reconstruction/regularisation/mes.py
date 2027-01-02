import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np
from vos import *
o=np.load('/tmp/ep/lisse.npz');K={}
def marche(v,p,d,pas=3.,r=16,ep=2.,n=60):
    """centre, direction, demi-axes de la section, pas à pas"""
    p=np.array(p,float);d=np.array(d,float);d/=np.linalg.norm(d);R=[]
    for _ in range(n):
        for _ in range(3):
            q=v[(np.abs((v-p)@d)<ep)&(np.linalg.norm(v-p,axis=1)<r)]
            if len(q)<12:return R
            w=q-q.mean(0);w-=np.outer(w@d,d);c,E=np.linalg.eigh(w.T@w/len(q));a=E[:,2];b=E[:,1];lo=np.array([(w@a).min(),(w@b).min()]);hi=np.array([(w@a).max(),(w@b).max()]);p=q.mean(0)+a*(lo+hi)[0]/2+b*(lo+hi)[1]/2
        R.append((p.copy(),d.copy(),(hi-lo)/2,a*np.sign(a[2])));
        if len(R)>1:
            e=R[-1][0]-R[max(0,len(R)-5)][0];d=e/np.linalg.norm(e)
        p=p+d*pas
    return R
if __name__=='__main__':
    for i in range(1,11):
        v=o[f'costa_{i:02d}_dx/v'];c=o[f'cartilago_costalis_{i:02d}_dx/v']
        from scipy.spatial import cKDTree as KD
        D,_=KD(c).query(v);j=v[D<2.];J=j.mean(0) if len(j) else v[D.argmin()]
        # côté côte : partir à 60 mm du joint et revenir vers lui
        s=np.linalg.norm(v-J,axis=1);q=v[(s>58)&(s<62)];p=q.mean(0);R=marche(v,p,J-p)
        print(i,'joint',J.round(1),'n',len(j));print('   ',' '.join(f'{np.linalg.norm(r[0]-J):.0f}:{r[2][0]:.1f}x{r[2][1]:.1f}' for r in R[::2]))
    for s in('manubrium_sterni','corpus_sterni','processus_xiphoideus'):
        v=o[s+'/v'];print(s,v.min(0).round(),v.max(0).round())
        for z in np.arange(np.ceil(v[:,2].min()),v[:,2].max(),8):
            q=v[abs(v[:,2]-z)<1.5];w=q[q[:,0]<q[:,0].min()+2];print('  z',z,'bord',q[:,0].min().round(1),'y',w[:,1].min().round(),w[:,1].max().round(),end=';')
        print()
    print([k[:-2] for k in o.files if k.endswith('dx/v') and any(x in k for x in('costochond','sternocost','chondr','costoxiph'))],o.files[:3])
    d={k:o[k] for k in o.files if k[-2:] in('/v','/t') and ('cartilago_cost' in k or 'costa_' in k or k.startswith(('corpus_st','manubrium','processus_x')))}
    bande([vue(d,lambda n:True,np.array(c,float),a,e,n=1000,asp=1) for c,a,e in(((-55,-60,-540),(0,1,0),75),((-60,-60,-540),(0,-1,0),75))],'/tmp/ct/b.png')
