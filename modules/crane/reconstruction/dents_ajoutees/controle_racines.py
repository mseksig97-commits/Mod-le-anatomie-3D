"""Part de racine à découvert, percement des os et des couronnes.

Dossier de travail : variable TRAVAIL (par défaut le dossier courant).
"""
import os
B_ = os.environ.get("TRAVAIL", ".")
import numpy as np,json
import importlib.util as u
s=u.spec_from_file_location('alv',os.path.join(os.path.dirname(os.path.abspath(__file__)), 'os_alveolaire.py'));A=u.module_from_spec(s);s.loader.exec_module(A)
Z=np.load(B_+'/alv.npz');P=A.P;out={}
for a in('superior','inferior'):
    D=[k[:-2] for k in Z.files if k.endswith('/v') and k.startswith('dens') and a in k]
    T=np.concatenate([Z[n+'/v'] for n in D]);o=T.min(0)-6;n=np.ceil((np.ptp(T,axis=0)+12)/P).astype(int)
    al=[k[:-2] for k in Z.files if k.endswith('/v') and 'alveolaris' in k and (('mandib' in k)==(a=='inferior'))]
    bo=['mandibula'] if a=='inferior' else ['maxilla_dx','maxilla_sn','os_palatinum_dx','os_palatinum_sn']
    B=np.zeros(n,bool)
    for q in al+bo:B|=A.voxel(Z[q+'/v'].astype(float),Z[q+'/t'],o,n)
    from scipy import ndimage as nd
    dent=np.zeros(n,bool)
    for q in D:dent|=A.voxel(Z[q+'/v'].astype(float),Z[q+'/t'],o,n)
    vide=~(B|dent);l,_=nd.label(vide);dehors=l==np.bincount(l[vide]).argmax()   # air relié à l'extérieur
    for m in D:
        v=Z[m+'/v'].astype(float);t=Z[m+'/t'];z=v[:,2];e=z.min() if a=='superior' else z.max();h=abs(z-e);hc=A.HC[a][next(A.FDI[k] for k in A.FDI if k in m)]
        c0,c1=v[h<hc*.7].mean(0),v[h>hc+2].mean(0);ax=(c1-c0)/np.linalg.norm(c1-c0);tip=c0+ax*np.percentile((v-c0)@ax,.5);cj=A.COL.get(m) or A.collet(v,ax,tip,hc)
        q=v[t].mean(1);N=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);S=np.linalg.norm(N,axis=1);H=(q-tip)@ax-cj
        def at(M,d):
            i=np.round((q+N/S[:,None].clip(1e-9)*d-o)/P).astype(int);return M[tuple(np.clip(i,0,n-1).T)]
        nu=at(dehors,.6);R=H>2.5;C=H<0
        out[m]=dict(racine_visible_pct=round(float(100)*S[R&nu].sum()/S[R].sum(),1),couronne_couverte_pct=round(float(100)*S[C&at(B,.6)].sum()/S[C].sum(),1),collet_mm=round(cj,1));print(m,out[m])
json.dump(out,open(B_+'/alv.json','w'),indent=1,default=float)
