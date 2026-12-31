"""Reliefs reportés sur le squelette symétrique : chaque point suit les sommets voisins de son os ; côté gauche = miroir du droit. reliefs_sym.py <entrée> <sortie>"""
import json,sys,numpy as np
from scipy.spatial import cKDTree as K
O=np.load('/tmp/ep/lisse.npz');A=np.load('os1.npz');Z2=np.load('os2.npz');Z=np.load('os3.npz');R=json.load(open(sys.argv[1]));jo=np.load('joints.npz',allow_pickle=True);S=jo['S'];bas=set(jo['bas'].tolist());M=np.array([-1.,1,1]);out={};E=[]
REN={'vertebra_lumbalis_4':'vertebra_lumbalis_3','vertebra_lumbalis_5':'vertebra_lumbalis_4','vertebra_lumbalis_6':'vertebra_lumbalis_5'}
for b,L in R.items():
    if b=='vertebra_lumbalis_3' or b=='phalanx_media_distalis_pedis_5_dx':continue
    if b.endswith('_sn'):
        if b[:-2]+'dx' in R:continue
        c=b[:-2]+'dx';v0=O[b+'/v'].astype(float)*M;mir=True
    else:c=b;v0=O[b+'/v'].astype(float);mir=False
    m=REN.get(c,c);med=not c.endswith('_dx')
    v1=(A[b].astype(float)+(S if b in bas else 0)) if med and b in A.files else (Z[m+'/v'].astype(float) if len(Z[m+'/v'])==len(v0) else None)
    if v1 is None:v1=v0+0;print('sans suivi',b)
    T0=K(v0);vf,tf=Z[m+'/v'].astype(float),Z[m+'/t'];n=np.zeros(vf.shape);w=np.cross(vf[tf[:,1]]-vf[tf[:,0]],vf[tf[:,2]]-vf[tf[:,0]]);[np.add.at(n,tf[:,i],w) for i in range(3)];n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9;Tf=K(vf);Q=v0[tf] if len(v0)==len(vf) else None
    def loc(p,k=120):
        i=T0.query(p,k=min(k,len(v0)))[1];a,q=v0[i],v1[i];ac,qc=a.mean(0),q.mean(0);U,_,V=np.linalg.svd((a-ac).T@(q-qc));r=V.T@np.diag([1,1,np.sign(np.linalg.det(V.T@U.T))])@U.T;return r,r@(p-ac)+qc
    X=[]
    for x in L:
        y=dict(x);f=M if mir else 1
        def pt(p,colle=True):
            r,q=loc(np.array(p,float)*f)
            if colle:d,i=Tf.query(q);E.append(d);q=vf[i] if d>1 else q
            return r,q
        if 'p' in x:
            q=np.array(x['p'],float).reshape(-1,4);nul=isinstance(x['n'],int);N=np.zeros((len(q),3)) if nul else np.array(x['n'],float).reshape(-1,3);P=[];D=[]
            for a,nn in zip(q,N):r,z=pt(a[:3],bool(np.any(nn)));P+=[*z.round(1).tolist(),a[3]];D+=np.round(r@(nn*f)).astype(int).tolist()
            y['p']=P;y['n']=0 if nul else D
        if 's' in x:r,z=pt(x['s'][:3],False);y['s']=[*z.round(2).tolist(),*(r@(np.array(x['s'][3:6])*f)).round(2).tolist(),*x['s'][6:]]
        y['e']=[]
        for e in x['e']:r,z=pt(e[:3]);y['e'].append([*z.round(2).tolist(),*(r@(np.array(e[3:6])*f)).round(2).tolist()])
        X.append(y)
    out[m]=X
    if not med:
        G=[]
        for y in X:
            g=dict(y)
            if 'p' in y:q=np.array(y['p']).reshape(-1,4)*[-1,1,1,1];g['p']=q.round(1).ravel().tolist();g['n']=0 if y['n']==0 else (np.array(y['n']).reshape(-1,3)*[-1,1,1]).ravel().tolist()
            if 's' in y:g['s']=[-y['s'][0],*y['s'][1:3],-y['s'][3],*y['s'][4:]]
            g['e']=[[-e[0],e[1],e[2],-e[3],e[4],e[5]] for e in y['e']];G.append(g)
        out[m[:-2]+'sn']=G
# mêmes os qu'avant, plus ceux complétés
json.dump(out,open(sys.argv[2],'w'),ensure_ascii=False,separators=(',',':'));print(len(R),'->',len(out),'écart à la surface p95',np.percentile(E,95).round(2),'max',max(E).round(2),'manquent',set(REN.get(k,k) for k in R)-set(out)-{'vertebra_lumbalis_3'})
