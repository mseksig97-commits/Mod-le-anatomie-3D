"""Étape 2 : suiveurs, coupe au plan médian et miroir. -> os2.npz : os droits + médians exactement symétriques, 5e orteil droit complété"""
import numpy as np,json
from scipy.spatial import cKDTree as K
O=dict(np.load('/tmp/ep/lisse.npz'));R=dict(np.load('os1.npz'));C=np.load('champ.npz');T=K(C['p']);M=np.array([-1.,1,1]);HH=json.load(open('H.json'))
def suivre(v):
    d,i=T.query(v,k=40);w=1/(d+.5)**3;return v+(C['d'][i]*w[...,None]).sum(1)/w.sum(1)[:,None]
def symetriser(v,t,A=(),eps=.05):
    """garde la moitié droite (x<=0), coupe au plan, colle le miroir ; A : attributs par point"""
    v=v.copy();v[np.abs(v[:,0])<eps,0]=0;x=v[:,0];s=(x>0);T_=x[t];gar=(T_<=0).all(1)&~(T_==0).all(1);cr=(T_>0).any(1)&(T_<0).any(1)
    V=[*v];A=[list(a.astype(float)) for a in A];memo={};F=[*t[gar].tolist()]
    def mil(i,j):
        k=(min(i,j),max(i,j))
        if k not in memo:
            i,j=k;f=x[i]/(x[i]-x[j]);p=v[i]+(v[j]-v[i])*f;p[0]=0;memo[k]=len(V);V.append(p)
            for a in A:a.append(a[i]+(a[j]-a[i])*f)
        return memo[k]
    for tr in t[cr]:
        P=[]
        for a,b in((0,1),(1,2),(2,0)):
            i,j=int(tr[a]),int(tr[b])
            if x[i]<=0:P.append(i)
            if x[i]*x[j]<0:P.append(mil(i,j))
        for q in range(1,len(P)-1):F.append([P[0],P[q],P[q+1]])
    V=np.array(V);F=np.array(F,int);F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,2]!=F[:,0])];u,inv=np.unique(F,return_inverse=True);F=inv.reshape(-1,3);V=V[u];A=[np.array(a)[u] for a in A]
    n=len(V);med=V[:,0]==0;mi=np.where(med,np.arange(n),np.cumsum(~med)-1+n);F2=mi[F][:,::-1];return np.concatenate([V,V[~med]*M]),np.concatenate([F,F2]),[np.concatenate([a,a[~med]]) for a in A]
if __name__=='__main__':
    out={}
    for k in O:
        n,h=k.rsplit('/',1)
        if h=='v' and not n.endswith('_sn') and n not in R and n!='phalanx_media_distalis_pedis_5_dx':R[n]=suivre(O[k].astype(float))
    H=np.linalg.inv(np.array(HH['phalanx_proximalis_pedis_5_dx']))
    for b in('media','distalis'):
        n=f'phalanx_{b}_pedis_5_';v=O[n+'sn/v']*M;R[n+'dx']=v@H[:3,:3].T+H[:3,3];O[n+'dx/t']=O[n+'sn/t'][:,::-1];O[n+'dx/comble']=O[n+'sn/comble']
    ouv=[]
    for n,v in R.items():
        t=O[n+'/t'];c=O[n+'/comble']
        if n.endswith('_dx'):
            x=v[:,0];q=x>-.6;dep=float(x.max())
            if dep>-.15:v=v.copy();v[q,0]=-.15-.45*np.exp((-.6-np.maximum(x[q],-.6))/.6*1.0);print(n,'dépassait le plan médian de',round(dep,2),'mm')
        else:
            v,t,(c,)=symetriser(v,t,[c]);c=c>.5;e=np.sort(np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1);_,k=np.unique(e,axis=0,return_counts=True)
            if (k!=2).any():ouv.append((n,int((k!=2).sum())))
        out[n+'/v'],out[n+'/t'],out[n+'/comble']=v.astype('f4'),np.asarray(t,'i4'),c
        if n.endswith('_dx'):m=n[:-2]+'sn';out[m+'/v'],out[m+'/t'],out[m+'/comble']=(v*M).astype('f4'),np.asarray(t[:,::-1],'i4'),c
    print('arêtes non fermées',ouv);np.savez('os2.npz',**out);print(len(out)//3,'os')
