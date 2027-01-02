"""Reliefs de tous les os : définis sur un os type, reportés sur l'os gauche et sur les os en série par recalage affine.
usage : transfert.py sortie.pkl"""
import sys,re,pickle,numpy as np
from reliefs import *
import vues
from scipy.spatial import cKDTree as KT
from multiprocessing import get_context
SERIE={}
for i in(3,4,6,7):SERIE[f'vertebra_cervicalis_{i}']='vertebra_cervicalis_5'
for i in range(1,13):
    if i!=6:SERIE[f'vertebra_thoracica_{i:02d}']='vertebra_thoracica_06'
for i in(1,2,4,5,6):SERIE[f'vertebra_lumbalis_{i}']='vertebra_lumbalis_3'
for i in(3,4,5,7,8,9,10):SERIE[f'costa_{i:02d}_dx']='costa_06_dx'
def base(n):return n[:-3] if n[-3:] in('_dx','_sn') else n
def loc(n,v):
    return (v-cadre(n,'A')[3])@repere(n).T
def recale(a,b,serie):
    """a -> b dans leurs repères locaux (miroir compris) ; rend la fonction et l'écart médian"""
    va,vb=loc(a,os_(a)[0]),loc(b,os_(b)[0]);rg=np.random.default_rng(0)
    A=va[rg.permutation(len(va))[:5000]];B=vb[rg.permutation(len(vb))[:12000]]
    Ta=KT(B);sc=(np.ptp(B,0)/np.ptp(A,0)) if serie else np.ones(3);ma,mb=(A.max(0)+A.min(0))/2,(B.max(0)+B.min(0))/2
    M=np.diag(sc);t=mb-ma*sc;best=None
    if a.startswith('costa'):                             # même départ : tête de la côte
        pass
    for it in range(60):
        P=A@M+t;d,i=Ta.query(P);TP=KT(P);d2,j=TP.query(B[::4])
        X=np.r_[A,A[j]];Y=np.r_[B[i],B[::4]];w=np.r_[d,d2];k=w<=np.percentile(w,90)
        X,Y=X[k],Y[k];mx,my=X.mean(0),Y.mean(0)
        if it<25 or not serie:
            U,S,W=np.linalg.svd((X-mx).T@(Y-my));D=np.diag([1,1,np.sign(np.linalg.det(U@W))]);R=U@D@W
            s=(np.sqrt(((Y-my)**2).sum()/((X-mx)**2).sum())) if serie else 1
            if serie and it<25:                            # garder l'échelle par axe de départ
                G=np.diag(sc);U,S,W=np.linalg.svd(((X-mx)@G).T@(Y-my));R=G@U@np.diag([1,1,np.sign(np.linalg.det(U@W))])@W;s=1
            M=R*s
        else:M=np.linalg.solve((X-mx).T@(X-mx)+1e-3*len(X)*np.eye(3),(X-mx).T@(Y-my)+1e-3*len(X)*M)
        t=my-mx@M
    d,_=Ta.query(A@M+t);Rb=repere(b);cb=cadre(b,'A')[3]
    f=lambda p:(loc(a,p)@M+t)@Rb+cb
    g=lambda u:(lambda q:q/np.linalg.norm(q,axis=-1,keepdims=True))((np.atleast_2d(u)@repere(a).T@np.linalg.inv(M).T)@Rb)
    return f,g,abs(np.linalg.det(M))**(1/3),float(np.median(d)),M
def reporte(R,a,b,serie):
    f,g,s,e,M=recale(a,b,serie);v,_,N,_=os_(b);K=KT(v);Ks=KT(os_(a)[0]);o=[]
    for x in R:
        P=[]
        for q,n,r in x['p']:
            p=f(q[None])[0]
            if type(n) is tuple:
                u=g(n[1][None])[0]
                P.append((p,(n[0],u),r*s));continue
            if n is None:
                if Ks.query(q)[0]<1:p=v[K.query(p)[1]]
                P.append((p,None,r*s));continue
            m=g(n[None])[0];d,i=K.query(p,k=1500,distance_upper_bound=12);i=i[np.isfinite(d)]
            if not len(i):continue
            ok=N[i]@m>.4
            if not ok.any():continue
            j=i[np.argmax(ok)]
            P.append((v[j],N[j],r*s))
        o.append(dict(x,p=P))
    return o,e
def direct(a):return all(re.match(r'^\s*[JC] ',g) for g in a[2].split(';'))
L=lat();D=lire()
def fait(n):
    try:
        k=base(n);dx=k+'_dx' if n[-3:]=='_sn' else n
        if dx in SERIE:
            a=SERIE[dx];R,e=reporte(compile_(a,D[base(a)],L),a,dx,True)
            if n!=dx:R,e2=reporte(R,dx,n,False);e=max(e,e2)
            if n in D:
                U={x['ta']:x for x in compile_(n,D[n],L)};R=[U.get(x['ta'],x) for x in R]
            return n,R,e
        if k not in D:return n,None,0
        try:Z[dx+'/v']
        except KeyError:dx=n
        if n==dx:return n,compile_(n,D[k],L),0
        R=compile_(dx,D[k],L);T,e=reporte(R,dx,n,False);U=compile_(n,[a for a in D[k] if direct(a) and k not in('clavicula','scapula','os_temporale')],L);U={(x['ta'],x['fr']):x for x in U}
        return n,[U.get((x['ta'],x['fr']),x) for x in T],e
    except Exception as x:
        import traceback;return n,'ERR '+traceback.format_exc()[-400:],0
if __name__=='__main__':
    T=[k[:-2] for k in Z.files if k.endswith('/v')] if hasattr(Z,'files') else [k[:-2] for k in np.load(os.environ['MAILLAGES']).files if k.endswith('/v')]
    T=[n for n in T if not re.search('dens_|cartilago|alveolaris|^dens',n)]
    with get_context('fork').Pool(4) as p:O=p.map(fait,T,1)
    S={}
    for n,R,e in O:
        if type(R) is str:print('!!',n,R);continue
        if R is None:print('sans relief :',n);continue
        k=base(n)
        if k=='vertebra_cervicalis_6':
            q=[x for x in R if x['ta']==1035][0];R.append(dict(q,ta=1056,la=L[1056],fr='Tubercule carotidien'))
        m=re.match(r'vertebra_thoracica_(\d+)',k)
        if m and int(m[1])>=10:
            R=[x for x in R if x['ta']!=1061 and not(x['ta']==1062 and int(m[1])>10)]
            for x in R:
                if x['ta']==1060:x.update(ta=1066,la=L[1066],fr='Fossette costale')
        S[n]=R
        if e>1.2:print(f'{n} écart {e:.1f}')
    print(len(S),sum(map(len,S.values())));pickle.dump(S,open(sys.argv[1],'wb'))
