"""Étape 4 : ligaments, disques, larynx, capsules, muscles et fascias suivent les os (symétrie, cinq lombaires, articulations), puis le côté gauche est le miroir du droit.
suivre_sym.py <entrée.npz> <sortie.npz> [muscles]"""
import sys,re,json,numpy as np,time
sys.path[:0]=['/tmp/sy']
from scipy import ndimage as nd,sparse as sp
from scipy.spatial import cKDTree as K
from sym1 import souple,M
from sym2 import symetriser
from pose import rot
PAS=3.;O1=None
class Champ:
    """déplacement des os étendu à l'espace, poids en 1/d^4 environ"""
    def __init__(s,p,d,ech=(1,2,4,8,16,32,64),cache=None):
        import os
        if cache and os.path.exists(cache):q=np.load(cache);s.lo=q['lo'];s.F=[*q['F']];return
        s.lo=p.min(0)-60;n=np.ceil((p.max(0)+60-s.lo)/PAS).astype(int)+1;i=np.round((p-s.lo)/PAS).astype(int);k=np.ravel_multi_index(i.T,n);c=np.bincount(k,minlength=n.prod()).astype('f4');N=(c>0).astype('f4').reshape(n);S=[np.divide(np.bincount(k,d[:,a],minlength=n.prod()).astype('f4'),c,out=np.zeros(len(c),'f4'),where=c>0).reshape(n) for a in range(3)]
        f=lambda v:sum(nd.gaussian_filter(v,e,truncate=3.5,mode='constant')/e for e in ech)
        w=f(N)+1e-12;s.F=[f(x)/w for x in S]
        if cache:np.savez(cache,lo=s.lo,F=np.stack(s.F))
    def __call__(s,q):
        c=((q-s.lo)/PAS).T;return np.stack([nd.map_coordinates(F,c,order=1,mode='nearest') for F in s.F],1)
def lisseur(t,n):
    e=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);A=sp.coo_matrix((np.ones(len(e)*2,'f4'),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(n,n)).tocsr();A.data[:]=1;return sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def main(src,dst,mus):
    t0=time.time();E=dict(np.load(src));H={k:np.array(v) for k,v in json.load(open('/tmp/sy/H.json')).items()};C=np.load('/tmp/sy/champ.npz');jo=np.load('/tmp/sy/joints.npz',allow_pickle=True);S=jo['S'];bas=set(jo['bas'].tolist());JJ=list(jo['J']);O=dict(np.load('/tmp/sy/os2.npz'));os_=[k[:-2] for k in O if k.endswith('/v') and not k.endswith('_sn/v')]
    noms=sorted({k.rsplit('/',1)[0] for k in E});ECH=re.compile(r'pedis_5_(laterale_|mediale_)?(dx|sn)$');out={};P={};T={};A={}
    ap=lambda h,v:v@h[:3,:3].T+h[:3,3]
    for n in noms:
        if n.endswith('_sn'):
            m=n[:-2]+'dx'
            if m in noms:continue
            v=E[n+'/v'].astype(float)
            if 'pedis_5' in n:v=ap(np.linalg.inv(H['phalanx_proximalis_pedis_5_dx']),v*M)
            else:
                b='mandibula' if 'pterygoid' in n else 'os_hyoideum';h=H[b];v=ap(np.linalg.inv(h),v*M) # position moyenne vue du côté droit
            P[m]=v;src_=n;T[m]=E[n+'/t'][:,::-1].copy();A[m]={k.rsplit('/',1)[1]:E[k] for k in E if k.rsplit('/',1)[0]==n and k[-2:] not in('/v','/t')};A[m]['_fait']=True
        elif 'interphalange' in n and 'pedis_5' in n and n.endswith('_dx') and n[:-2]+'sn' not in noms:print('retiré',n)
        else:P[n]=E[n+'/v'].astype(float);T[n]=E[n+'/t'];A[n]={k.rsplit('/',1)[1]:E[k] for k in E if k.rsplit('/',1)[0]==n and k[-2:] not in('/v','/t')}
    F=Champ(C['p'],C['d'],cache='/tmp/sy/f1.npz')
    for n in P:
        if '_fait' in A[n]:A[n].pop('_fait');continue
        P[n]=P[n]+F(P[n])
    del F;print('symétrie',round(time.time()-t0),'s',flush=True)
    # cinq lombaires
    def ech(L,k=4000):
        p=[];d=[]
        for n in L:v=O[n+'/v'];v=v[::max(1,len(v)//k)];p.append(v);d.append(np.tile(S if n in bas else 0*S,(len(v),1)))
        return np.concatenate(p).astype(float),np.concatenate(d)
    libre=re.compile('vertebra_lumbalis_[234]' if mus else 'vertebra_lumbalis_3');br=re.compile('humerus|ulna|radius|os_(scaph|lunat|triq|pisi|trapez|capit|hamat|metacarpi)|manus|sesamoideum_(pollicis|indicis)');F=Champ(*ech([n for n in os_ if not libre.search(n) and not br.search(n)]),cache='/tmp/sy/f2m.npz' if mus else '/tmp/sy/f2l.npz')
    from sym1 import BRAS
    REN=lambda n:re.sub(r'l3_l4|l4_l5|l5_l6|l6_s1',lambda m:{'l4_l5':'l3_l4','l5_l6':'l4_l5','l6_s1':'l5_s1'}[m[0]],n)
    mb={'biceps_brachii','membre'}
    KB=K(np.concatenate([O[n+'/v'][::20] for n in os_ if br.search(n)]));KT=K(np.concatenate([O[n+'/v'][::20] for n in os_ if not br.search(n)]))
    for n in list(P):
        if 'l3_l4' in n:print('retiré',n);[q.pop(n) for q in(P,T,A)];continue
        u=F(P[n])
        if n.endswith('_dx') and np.median(KB.query(P[n][::20])[0]-KT.query(P[n][::20])[0])<0 or 'manus' in n:u*=0                                 # le bras pend de l'épaule : il ne remonte pas avec le bassin
        P[n]=P[n]+u
    print('lombaires',round(time.time()-t0),'s',flush=True)
    # articulations : les pièces du bras ne sont tenues que par les os du bras (la main reposait contre la cuisse), et inversement
    R_='/home/user/Mod-le-anatomie-3D/modules/';ids=lambda m:{x['id'] for x in json.load(open(R_+m+'/structures.json'))};MS=ids('muscles_membre_superieur');MT=ids('muscles_tronc_epaule')
    JB=re.compile('os_coxae|femur|patella|tibia|fibula|talus|calcaneus|os_navi|os_cunei|os_cuboi|metatarsi|pedis|hallucis|os_sacrum|os_coccygis|vertebra_lumb')
    ref=np.concatenate([O[n+'/v'][::20]+(S if n in bas else 0) for n in os_ if not br.search(n)]);KT=K(ref)
    def famille(n):
        if n in MS:return 'bras'
        if n in MT:return 'epaule'
        return 'bras' if not mus and (np.median(KB.query(P[n][::5])[0]-KT.query(P[n][::5])[0])<0 or re.search('humer|cubiti|carp|manus|gleno|radi|ulna|pollic',n)) and not JB.search(n) else 'reste'
    FA={n:famille(n) for n in P};print({f:sum(x==f for x in FA.values()) for f in('bras','epaule','reste')})
    B={n:O[n+'/v'].astype(float)[::max(1,len(O[n+'/v'])//3000)]+(S if n in bas else 0) for n in os_ if n!='vertebra_lumbalis_3'};dx=[n for n in P if n.endswith('_dx')];L={n:None for n in dx}
    ax0=c0_=None
    for j in JJ:
        D=set(j['dist']);R=j['R'];t=j.get('t',np.zeros(3));w=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]]);th=np.arccos(np.clip((np.trace(R)-1)/2,-1,1));a=w/(np.linalg.norm(w)+1e-15);c=j['c'];pd=np.concatenate([B[n] for n in B if n in D]);loc=pd.mean(0);ray=np.linalg.norm(pd-loc,axis=1).max()+160
        J_=j['nom'];haut=any(br.search(n) for n in D);tr=J_=='épaule';ex=4. if 'supin' not in J_ and 'radius' not in J_ else 2.;KK={}
        def arbres(f):
            if f not in KK:
                dd=[n for n in B if n in D and (f=='bras' or not haut or n=='humerus_dx')];pr=[n for n in B if n not in D and ((not JB.search(n) if tr else br.search(n)) if haut else not br.search(n))]
                a_,b_=np.concatenate([B[n] if f=='bras' or n!='humerus_dx' else B[n][B[n][:,2]>B[n][:,2].max()-120] for n in dd]),np.concatenate([B[n] for n in pr]);b_=b_[np.linalg.norm(b_-loc,axis=1)<ray+120];KK[f]=K(a_),K(b_)
            return KK[f]
        for n in dx:
            f=FA[n]
            if haut and f!='bras' and not(tr and (f=='epaule' or not mus)) or not haut and f!='reste':continue
            q=P[n];lo,hi=q.min(0),q.max(0)
            if np.linalg.norm(np.maximum(0,np.maximum(lo-loc,loc-hi)))>ray:continue
            s=np.linalg.norm(q-loc,axis=1)<ray;kd,kp=arbres(f)
            d1=np.full(len(q),1e3);d1[s]=kd.query(q[s],workers=4)[0]
            if d1.min()>70:continue
            d2=np.full(len(q),1.);d2[s]=kp.query(q[s],workers=4)[0];x=(d1+.05)**ex;y=(d2+.05)**ex;g=np.where(s,y/(x+y),0.)
            if J_=='supination' or J_=='réglage radius':          # torsion répartie du coude au poignet, qui garde le volume ; tenue par l'os au voisinage de l'os
                ra=B['radius_dx'];ax_=a if J_=='supination' else ax0;sr=(ra-c0_)@ax_ if J_!='supination' else (ra-c)@a
                if J_=='supination':ax0,c0_=a,c
                u=np.clip(((q-c0_)@ax0-10)/(np.percentile(np.abs(sr),98)-25),0,1);pr_=np.exp(-(np.minimum(d1,d2)/7.)**2);g=np.where(s,u+(g-u)*pr_,0.)
            if g.max()<.02:continue
            if L[n] is None:L[n]=lisseur(T[n],len(q))
            h=np.median(np.linalg.norm(q[T[n][::50,0]]-q[T[n][::50,1]],axis=1));k=int(np.clip((4/max(h,.3))**2,4,25))
            for _ in range(k):g=.5*g+.5*(L[n]@g)
            z=q-c;ct,st=np.cos(g*th)[:,None],np.sin(g*th)[:,None];P[n]=z*ct+np.cross(a,z)*st+(z@a)[:,None]*a*(1-ct)+c+g[:,None]*t
        for n in B:
            if n in D:B[n]=(B[n]-c)@R.T+c+t
    print('articulations',round(time.time()-t0),'s',flush=True)
    if mus:
        vol=lambda v,t:float(np.einsum('ij,ij->',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])))/6
        for n in P:
            if 'T' not in A[n] or not n.startswith(('musc','vent')) :continue
            n0=n if n+'/v' in E else n[:-2]+'sn';V0=abs(vol(E[n0+'/v'].astype(float),E[n0+'/t']));v,t=P[n],T[n];r0=abs(vol(v,t))/V0
            if .93<r0<1.07 or V0<500:continue
            W=L.get(n);W=lisseur(t,len(v)) if W is None else W;ch=np.clip(1-A[n]['T'].astype(float),.05,1)
            for _ in range(20):ch=W@ch
            for it in range(8):
                N=np.zeros(v.shape);w=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])/2;[np.add.at(N,t[:,i],w/3) for i in range(3)];ar=np.linalg.norm(N,axis=1);sg=np.sign(vol(v,t))
                for _ in range(12):N=W@N
                N/=np.linalg.norm(N,axis=1,keepdims=True)+1e-12;dl=(V0-abs(vol(v,t)))/(ar*ch).sum();dl=np.clip(dl,-.7,.7);v=v+sg*dl*ch[:,None]*N
                if abs(abs(vol(v,t))/V0-1)<.03:break
            P[n]=v
            if abs(r0-1)>.2:print('volume',n,round(r0,2),'->',round(abs(vol(v,t))/V0,2))
    for n in P:
        v,t,X=P[n],T[n],A[n];m=REN(n);med=not n.endswith('_dx')
        if med:
            rng=np.random.default_rng(0);a=v[rng.choice(len(v),min(len(v),2500),replace=False)]
            for _ in range(2):v=v+souple(v,a,a*M,None);a=v[rng.choice(len(v),min(len(v),2500),replace=False)]
            r=K(v*M).query(v[::9])[0]
            if 'uv' not in X:
                nk=[k for k in X if len(X[k])==len(v)];cols=[X[k].reshape(len(v),-1) for k in nk];lar=[c.shape[1] for c in cols];v,t,Z=symetriser(v,t,[c[:,i] for c in cols for i in range(c.shape[1])]);i=0
                for k,l in zip(nk,lar):q=np.stack(Z[i:i+l],1);i+=l;q=q[:,0] if X[k].ndim==1 else q;X[k]=q>.5 if X[k].dtype==bool else q.astype(X[k].dtype)
                if 'p' in X:nn=len(v);g=v[:,0]>0;X['p'][g,0]=-X['p'][g,0]
            elif np.percentile(r,95)>.8:print('médian',n,'asymétrie restante p95',round(float(np.percentile(r,95)),1))
        else:
            x=v[:,0]
            if x.max()>-.1:q=x>-1.;v=v.copy();v[q,0]=-.1-.9*np.exp(-(x[q]+1.)/.9);x.max()>3 and print(n,'dépassait le plan médian de',round(float(x.max()),1))
        out[m+'/v'],out[m+'/t']=v.astype('f4'),np.ascontiguousarray(t.astype('i4'))
        for k in X:out[f'{m}/{k}']=X[k]
        if not med:
            m=m[:-2]+'sn';out[m+'/v'],out[m+'/t']=(v*M).astype('f4'),np.ascontiguousarray(t[:,::-1].astype('i4'))
            for k in X:out[f'{m}/{k}']=(X[k]*M).astype('f4') if k=='p' else X[k]
    np.savez(dst,**out);print(src,len({k.rsplit("/",1)[0] for k in out}),'pièces',round(time.time()-t0),'s',flush=True)
if __name__=='__main__':main(sys.argv[1],sys.argv[2],len(sys.argv)>3)
