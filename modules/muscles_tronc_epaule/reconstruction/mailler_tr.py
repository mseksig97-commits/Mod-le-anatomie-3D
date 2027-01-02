"""Muscles du tronc rejoignant l'épaule : mêmes règles que mailler.py, os du tronc compris."""
import sys,os,json,numpy as np
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,'/tmp/mus')
from mailler import *
N3=dict(TRA='trapezius',LEV='levator_scapulae',RH='rhomboideus_major_et_minor',SA='serratus_anterior',LD='latissimus_dorsi',PMA='pectoralis_major',PMI='pectoralis_minor',SUB='subclavius',TMA='teres_major')
T=lambda a,b:['vertebra_thoracica_%02d'%i for i in range(a,b+1)];C_=lambda a,b:['vertebra_cervicalis_%d'%i for i in range(a,b+1)];L_=lambda a,b:['vertebra_lumbalis_%d'%i for i in range(a,b+1)];R=lambda a,b:['costa_%02d'%i for i in range(a,b+1)]
OSM=dict(TRA=['scapula','clavicula']+C_(4,7)+T(1,12),LEV=['scapula']+C_(3,6),RH=['scapula']+C_(7,7)+T(1,6),SA=['scapula']+R(1,9),LD=['scapula','humerus']+R(6,12)+T(6,12)+L_(1,3),PMA=['humerus','clavicula','manubrium_sterni','corpus_sterni']+R(2,7),PMI=['scapula']+R(2,5),SUB=['clavicula']+R(1,1),TMA=['scapula','humerus'])
_a=np.load('/tmp/ep/lisse.npz');VO={k[:-2]:_a[k] for k in _a.files if k.endswith('/v') and k.split('_')[0] in('costa','vertebra','scapula','clavicula','humerus','manubrium','corpus') or k.startswith(('os_sacrum','os_coxae'))}
_K={}
def modele2(p,c,os_):
    D=[];Q=[]
    for o in os_:
        n=o if o in VO else f'{o}_{c}'
        if n not in _K:v=transf(n,VO[n].astype(float));_K[n]=cKDTree(v[::3])
        D.append(_K[n].query(p)[0]);Q.append(inverse(n,p))
    w=1/(np.stack(D,1)+4)**3;w/=w.sum(1,keepdims=True);return sum(w[:,i:i+1]*q for i,q in enumerate(Q))
E_=(1,.66,.66);ABIM=[]
def champ(m,sig,z=0,r=1.6):
    d=nd.distance_transform_edt(~m,sampling=E_)<r;m=(nd.distance_transform_edt(d,sampling=E_)>r)|m
    f=np.where(m,nd.distance_transform_edt(m,sampling=E_),-nd.distance_transform_edt(~m,sampling=E_)).astype('f4');
    if z<1487 and z+len(f)>1500:
        i,j=1487-z,1500-z
        for q in range(i+1,j):f[q]=f[i]*(j-q)/(j-i)+f[j]*(q-i)/(j-i)
    for i0,j0 in ABIM:
        if z<i0 and z+len(f)>j0:
            i,j=i0-z,j0-z
            for q in range(i+1,j):f[q]=f[i]*(j-q)/(j-i)+f[j]*(q-i)/(j-i)
    vol=(f>0).sum();f=nd.gaussian_filter(np.clip(f,-6,6),sig);return f,np.partition(f.ravel(),-vol)[-vol]
def vers(v,o,c,k):
    v=v+o;return modele2(np.stack([(2*(v[:,2]+.25)-1024)*.33,(568-2*(v[:,1]+.25))*.33,963-v[:,0]],1),c,OSM[k])
def un(a):
    c,k=a;A=np.load(f'/tmp/mus/l_tr{c}.npz');N=list(A['noms']);x0,x1,y0,y1,z0,z1=map(int,A['zone']);m=A['W']==N.index(k)+1
    s=tuple(slice(max(0,q.start-8),min(d,q.stop+8)) for q,d in zip(nd.find_objects(m.astype('i1'))[0],m.shape));m=np.pad(m[s],3);o=np.array([s[0].start-3+z0,s[1].start-3+y0,s[2].start-3+x0]);mince=k in('SA','SUB','LEV','PMI','RH')
    f,iso=champ(m,(1.6,1.3,1.3) if mince else (1.8,1.7,1.7),o[0],5. if k=='LD' else 1.6);L,_=nd.label(f>iso);n=np.bincount(L.ravel());n[0]=0;f[(L>0)&(L!=n.argmax())]=iso-1;print(k,c,[(int(n[i]),(np.where((L==i).any((1,2)))[0][[0,-1]]+o[0]).tolist()) for i in np.argsort(-n)[:4] if n[i]>200],flush=True);perdu=1-n.max()/n.sum()
    v,t,_,_=marching_cubes(f,iso);p=lisse_t(vers(v,o,c,k),t);q=p[t];V=np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6
    if V<0:t=t[:,::-1]
    return f'{N3[k]}_{c}',p.astype('f4'),t.astype('i4'),abs(V)/1000,perdu
if __name__=='__main__':
    J=[(c,k) for k in N3 for c in('dx','sn')]
    with ProcessPoolExecutor(6) as P:R_=list(P.map(un,J))
    np.savez('/tmp/mus/ventres_tr.npz',**{n+s:x for n,p,t,V,_ in R_ for s,x in(('/v',p),('/t',t))})
    for n,p,t,V,e in R_:print(n,len(p),'%.1f cm3'%V,'perdu %.1f %%'%(100*e),p.min(0).round(),p.max(0).round())
