"""Longueur périphérique des ménisques (bord externe, vu de dessus), à comparer à Kohn 1994."""
import sys,numpy as np
D=np.load(sys.argv[1])
for n in('meniscus_medialis','meniscus_lateralis'):
    for c in('dx','sn'):
        q=D[f'{n}_{c}/v'][:,:2].astype(float);o=(q.min(0)+q.max(0))/2
        for _ in range(3):
            d=q-o;a=np.arctan2(d[:,1],d[:,0]);r=np.linalg.norm(d,axis=1);b=np.floor((a+np.pi)/(2*np.pi)*72).astype(int)%72;P=[(i,q[b==i][r[b==i].argmax()]) for i in range(72) if (b==i).any()]
        i=[k for k,_ in P];g=[(i[(j+1)%len(i)]-i[j])%72 for j in range(len(i))];s=int(np.argmax(g))+1;X=np.array([p for _,p in P[s:]+P[:s]]);L=np.linalg.norm(np.diff(X,axis=0),axis=1);print(n,c,'secteurs vides',max(g)-1,'longueur',L.sum().round(1),'plus grand pas',L.max().round(1))
