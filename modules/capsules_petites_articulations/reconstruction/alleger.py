"""Allège chaque capsule en gardant une ligne sur deux de sa grille (deux faces de 32 rangées de 144 points) et mesure l'écart ; usage : alleger.py <p.pkl> <maillages.npz>"""
import pickle,sys
import bpy  # charge mathutils
import numpy as np
from mathutils.bvhtree import BVHTree
def coque(v,pr,pc):
    n=len(v)//2//144;r=sorted({0,1,2,n-3,n-2,n-1,*range(2,n-2,pr)});c=np.arange(0,144,pc);q,m=len(r),len(c)
    w=np.concatenate([v[k*n*144:(k+1)*n*144].reshape(n,144,3)[np.ix_(r,c)].reshape(-1,3) for k in(0,1)])
    i=np.arange(q-1)[:,None];j=np.arange(m)[None];a,b=i*m+j,i*m+(j+1)%m;d,e=a+m,b+m;f=np.concatenate([np.stack(x,-1).reshape(-1,3) for x in((a,b,d),(b,e,d))]);k=q*m
    j=np.arange(m);J=(j+1)%m;h=(q-1)*m;t=np.concatenate([f,f[:,::-1]+k,np.stack([j,j+k,J],1),np.stack([J,j+k,J+k],1),np.stack([j+h,J+h,j+h+k],1),np.stack([J+h,J+h+k,j+h+k],1)])
    return w.astype('f4'),t.astype('i4')
vol=lambda v,t:np.einsum('ij,ij->',v[t[:,0]].astype(float),np.cross(v[t[:,1]].astype(float),v[t[:,2]]))/6
if __name__=='__main__':
    D={};E=[]
    for n,o in pickle.load(open(sys.argv[1],'rb')).items():
        v,t=coque(o['v'],2,2);V0=abs(vol(o['v'],o['t']))
        if vol(v,t)<0:t=t[:,::-1].copy()
        e=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);assert len(np.unique(e,axis=0))==len(e) and (np.unique(np.sort(e,1),axis=0,return_counts=True)[1]==2).all(),n
        z=BVHTree.FromPolygons(v.tolist(),t.tolist());d=[z.find_nearest(x)[3] for x in o['v'][::3].tolist()];E.append((round(max(d),3),round(100*(vol(v,t)/V0-1),1),n));D[n+'/v']=v;D[n+'/t']=t;D[n+'/comble']=np.zeros(len(v),bool)
    np.savez(sys.argv[2],**D);print(len(E),'pièces ; écart maximal (mm)',sorted(E)[-3:],'volume (%)',min(e[1] for e in E),max(e[1] for e in E),'triangles',sum(len(D[k]) for k in D if k.endswith('/t')))
