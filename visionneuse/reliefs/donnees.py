"""reliefs.json pour la visionneuse : 64 échantillons au plus par relief, repères numérotés posés sur l'os"""
import pickle,json,sys,numpy as np
from reliefs import *
from scipy.spatial import cKDTree as KT
S=pickle.load(open(sys.argv[1],'rb'));O={}
def reduit(P,R,m=64):
    if len(P)<=m:return np.arange(len(P)),R
    k=[0];d=np.linalg.norm(P-P[0],axis=1)
    while len(k)<m:i=int(d.argmax());k.append(i);d=np.minimum(d,np.linalg.norm(P-P[i],axis=1))
    k=np.array(k);a=np.linalg.norm(P[:,None]-P[k],axis=2);q=a.argmin(1);R2=R[k].copy()
    for j in range(m):
        z=q==j;R2[j]=max(R2[j],(a[z,j]+R[z]*.55).max())
    return k,R2
G=0
for n,L_ in sorted(S.items()):
    v,_,N,_=os_(n);K=KT(v);o=[]
    for x in L_:
        T=[p for p in x['p'] if type(p[1]) is tuple and p[1][0]=='T'];Q=[p for p in x['p'] if p not in T] if not T else []
        d=dict(la=x['la'],fr=x['fr'])
        if x['ta']:d['ta']=x['ta']
        if T:
            p,(_,u),h=T[0];z=np.where(abs((v-p)@u)<h*.35)[0];z=z if len(z) else K.query(p,k=20)[1];f=np.array([-.25 if v[:,0].mean()<0 else .25,-1,.1]);i=z[(N[z]@f).argmax()]
            d['s']=[round(float(a),2) for a in(*p,*u,h)];E=[(v[i],N[i])]
        elif Q:
            P=np.array([p[0] for p in Q],float);R=np.array([p[2] for p in Q]);M=np.array([p[1] if p[1] is not None and type(p[1]) is not tuple else np.zeros(3) for p in Q]);D=np.array([p[1][1] if type(p[1]) is tuple else p[1] if p[1] is not None else np.zeros(3) for p in Q])
            # groupes séparés (droite et gauche d'un os impair)
            g=-np.ones(len(P),int);c=0
            for i in range(len(P)):
                if g[i]>=0:continue
                f=[i];g[i]=c
                while f:
                    a=f.pop();z=np.where((g<0)&(np.linalg.norm(P-P[a],axis=1)<(R+R[a])*1.1))[0];g[z]=c;f+=list(z)
                c+=1
            t=sorted(range(c),key=lambda j:-(R[g==j]**2).sum());t=t if len(t)==2 else t[:1];E=[]
            for j in t:
                z=np.where(g==j)[0];m=P[z].mean(0);i=z[np.linalg.norm(P[z]-m,axis=1).argmin()]
                if abs(D[i]).sum()>0 and abs(M[i]).sum()==0:                 # tête (bille) : point de l'os vers la vue ; trou : son centre
                    q=P[i];w=np.where((np.linalg.norm(v-q,axis=1)<R[i])&(N@D[i]>.6))[0]
                    b=((v[w]-q)@D[i])-2*np.linalg.norm((v[w]-q)-((v[w]-q)@D[i])[:,None]*D[i],axis=1) if len(w) else [];E.append((v[w[b.argmax()]] if len(w) and b.max()>.3*R[i] else q,D[i]))
                else:
                    q=K.query(P[i])[1];u=M[i] if abs(M[i]).sum() else N[q];E.append((v[q],u))
            k,r=reduit(P,R);d['p']=[round(float(a),1) for a in np.c_[P[k],r].ravel()];d['n']=[int(round(a*99)) for a in M[k].ravel()] if abs(M).sum() else 0
        else:print('vide',n,x['fr']);continue
        d['e']=[[round(float(a),2) for a in(*p,*u)] for p,u in E];o.append(d)
    O[n]=o;G+=len(o)
json.dump(O,open(sys.argv[2],'w'),ensure_ascii=False,separators=(',',':'));print(len(O),'os',G,'reliefs')
