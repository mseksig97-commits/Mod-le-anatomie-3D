import numpy as np,json,sys
from scipy.spatial import cKDTree as K
z=np.load('/tmp/cryo/entier.npz');R={}
for s in('dx','sn'):
    h,u,r=(z[f'{o}_{s}/v'].astype(float) for o in('humerus','ulna','radius'));m={}
    ax=h[h[:,2]>h[:,2].max()-40].mean(0)-h[(h[:,2]>h[:,2].min()+60)&(h[:,2]<h[:,2].min()+90)].mean(0);ax/=np.linalg.norm(ax)
    p=(h-h.mean(0))@ax;d=h[p<p.min()+35];q=d-np.outer(d@ax,ax);from scipy.spatial import ConvexHull as H
    e=np.linalg.svd(np.eye(3)-np.outer(ax,ax))[0][:,:2];q=d@e;q=q[H(q).vertices];D=np.linalg.norm(q[:,None]-q[None],axis=-1);i,j=np.unravel_index(D.argmax(),D.shape);m['largeur_epicondylienne']=round(D.max(),1)
    # tete radiale : axe du col, coupes perpendiculaires
    t=r[r[:,2]>r[:,2].max()-60];a=r[(r[:,2]>r[:,2].max()-22)&(r[:,2]<r[:,2].max()-14)].mean(0);b=r[r[:,2]>r[:,2].max()-3].mean(0)
    a=r[(r[:,2]>r[:,2].max()-18)&(r[:,2]<r[:,2].max()-13)].mean(0);n=b-a;n/=np.linalg.norm(n);e=np.linalg.svd(np.eye(3)-np.outer(n,n))[0][:,:2];k=(r-b)@n;T=[]
    for c in np.arange(-24,2,1.):
        w=(r[(abs(k-c)<.4)&(np.linalg.norm(r-b,axis=1)<30)])@e
        if len(w)>30:
            f=[np.ptp(w@[np.cos(x),np.sin(x)]) for x in np.radians(range(0,180,5))];T.append((c,max(f),min(f)))
    T=np.array(T);cc=T[T[:,0]<-8];m['col_radial_max_min']=[round(cc[:,1].min(),1),round(cc[:,2].min(),1)]
    best=None;e1,e2=e.T
    for ta in np.radians(range(-16,17,4)):
        for tb in np.radians(range(-16,17,4)):
            n2=n+np.tan(ta)*e1+np.tan(tb)*e2;n2/=np.linalg.norm(n2);E=np.linalg.svd(np.eye(3)-np.outer(n2,n2))[0][:,:2];rr=r[np.linalg.norm(r-b,axis=1)<22];k2=(rr-b)@n2
            for c in np.arange(-9,-1,1.):
                w=rr[abs(k2-c)<.35]@E
                if len(w)<40:continue
                f=[np.ptp(w@[np.cos(x),np.sin(x)]) for x in np.radians(range(0,180,10))]
                if best is None or max(f)-min(f)<best[0]:best=(max(f)-min(f),max(f),min(f),c)
    m['tete_radiale_max_min']=[round(best[1],1),round(best[2],1)]
    L=lambda v:round(float(max(np.linalg.norm(v[a_]-v,axis=1).max() for a_ in H(v).vertices[::1])),1);m.update(longueur_humerus=L(h),longueur_ulna=L(u),longueur_radius=L(r))
    for n_,A,B in(('humero_ulnaire',h,u),('humero_radial',h,r),('radio_ulnaire',u[u[:,2]>u[:,2].max()-60],r[r[:,2]>r[:,2].max()-40])):
        g=K(A).query(B)[0];m['interligne_min_'+n_]=round(float(np.quantile(g,.0005)),2)
    R[s]=m
print(json.dumps(R,indent=0));json.dump(R,open('/tmp/cryo/mesures.json','w'))
