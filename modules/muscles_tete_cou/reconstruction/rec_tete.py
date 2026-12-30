"""Calage rigide du crâne, puis de la mandibule, de C1, C2 et de l'os hyoïde sur les coupes. rec_tete.py crane|mandibula|..."""
import sys;sys.path[:0]=['/tmp/mus']
import json,numpy as np
from scipy.spatial.transform import Rotation as Ro
from scipy import ndimage as nd
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
V=np.load('/tmp/mus/vt.npy',mmap_mode='r');Z=np.load('/tmp/ep/lisse.npz')
VO=['os_frontale','os_parietale_dx','os_parietale_sn','os_occipitale','os_temporale_dx','os_temporale_sn','os_sphenoideum','os_zygomaticum_dx','os_zygomaticum_sn','maxilla_dx','maxilla_sn']
X=lambda p:np.stack([963-p[:,2]-1001,(568-p[:,1]/.33)/2-.25-30,(1024+p[:,0]/.33)/2-.25-130])
def geo(N,m=6000,ext=False):
    P=[];Q=[]
    for n in N:
        v=Z[n+'/v'].astype(float);t=Z[n+'/t'];nn=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);s=np.sign(np.einsum('ij,ij->',v[t[:,0]]-v.mean(0),nn));W=np.zeros_like(v)
        for j in range(3):np.add.at(W,t[:,j],nn*s)
        P.append(v);Q.append(W/np.linalg.norm(W,axis=1)[:,None].clip(1e-9))
    P=np.concatenate(P);Q=np.concatenate(Q)
    if ext:   # face externe : aucun autre point du crâne plus loin dans la même direction
        c=np.array([-8,-15,-110.]);d=P-c;r=np.linalg.norm(d,axis=1);u=np.floor(np.degrees(np.arctan2(d[:,0],d[:,1]))/4).astype(int);w=np.floor(np.degrees(np.arcsin(d[:,2]/r))/4).astype(int);M={}
        for i,k in enumerate(zip(u,w)):M[k]=max(M.get(k,0),r[i])
        k=np.array([r[i]>M[a]-1.5 for i,a in enumerate(zip(u,w))])&((Q*d).sum(1)>.5*r);P,Q=P[k],Q[k]
    i=np.random.default_rng(0).choice(len(P),min(m,len(P)),replace=False);return P[i],Q[i]
I0=None
def cartes(lo,hi):
    I=np.array(V[lo[0]:hi[0],lo[1]:hi[1],lo[2]:hi[2]]).astype('f4');F={}
    for s in(4.,2.,1.5,1.):
        H=0
        for j in range(3):
            a=nd.gaussian_filter(I[...,j],(s*.66,s,s));g=np.gradient(a);H=H+np.sqrt((g[0]*.66)**2+g[1]**2+g[2]**2)
        F[s]=np.minimum(H,np.percentile(H,98.5))
    return F,nd.gaussian_filter(np.minimum(I[...,1],170),(.5,.8,.8))
def cale(N,deb,sig,ext,pen,nom):
    p,n=geo(N,ext=ext);o=p.mean(0);b=np.concatenate([X((p-o)@Ro.from_rotvec(q[3:]/60).as_matrix().T+o+q[:3]).T for q in deb]);lo=np.maximum(b.min(0).astype(int)-20,0);hi=np.minimum(b.max(0).astype(int)+20,V.shape[:3]);F,L=cartes(lo,hi);R=[]
    def f(q,s,tout=False,k=1):
        M=Ro.from_rotvec(q[3:]/60).as_matrix().T;P=(p[::k]-o)@M+o+q[:3];Q=n[::k]@M;S=lambda A,B:nd.map_coordinates(A,X(B)-lo[:,None],order=1,mode='constant',cval=0)
        a=S(F[s],P).mean()*s**.5;c=(S(L,P-1.5*Q)-S(L,P+2.*Q)).mean();e=-a-.25*c+pen*((q-deb[0])**2).sum();return (e,a,c) if tout else e
    for q in deb:
        for s in sig[:1]:q=minimize(f,q,args=(s,False,4),method='Powell',options=dict(xtol=.1,ftol=1e-3)).x
        R.append((f(q,sig[0]),tuple(q)))
    R.sort();fin=[]
    for e,q in R[:3]:
        q=np.array(q)
        for s in sig[1:]:q=minimize(f,q,args=(s,False,1),method='Powell',options=dict(xtol=.02,ftol=1e-5)).x
        fin.append((f(q,1.),tuple(q)))
    fin.sort();print(nom,[(round(e,2),np.round(q,1).tolist()) for e,q in fin],f(np.array(fin[0][1]),1.,True),flush=True);q=np.array(fin[0][1]);r=q[3:]/60
    A=Ro.from_rotvec(r).as_matrix()
    for m in N if nom!='crane' else [k[:-2] for k in Z.files if k.endswith('/v') and (k.startswith(('os_front','os_pari','os_occ','os_sph','os_temp','os_eth','maxilla','os_zyg','os_pal','os_nas','os_lac','vomer','concha')))and 'navic' not in k]:
        c=Z[m+'/v'].astype(float).mean(0);json.dump(dict(t=((c-o)@A.T+o+q[:3]-c).tolist(),r=r.tolist(),c=c.tolist()),open(f'/tmp/mus/rec_{m}.json','w'))
    return q,o
if __name__=='__main__':
    d=60*np.pi/180
    D=[np.array([14,20,5,rx*d,0,rz*d],float)+np.r_[0,y,z,0,0,0] for rx in(-12,0,12) for rz in(-8,) for y in(-8,8) for z in(-8,8)]
    if sys.argv[1:]==['autres']:
        h=json.load(open('/tmp/mus/co/crane.json'));q=np.array(h['q']);o=np.array(h['o']);A=Ro.from_rotvec(q[3:]/60).as_matrix()
        for n,ov in(('mandibula',(-6,0,6)),('vertebra_cervicalis_1',(-4,0,4)),('vertebra_cervicalis_2',(-4,0,4)),('os_hyoideum',(-3,0,3))):
            c=geo([n])[0].mean(0);t=(c-o)@A.T+o+q[:3]-c
            if n=='os_hyoideum':b=Z[n+'/v'].astype(float);b=b[(b[:,1]<b[:,1].min()+8)].mean(0);t=np.array([(523+.25)*.66-1024*.33,568*.33-(332.25)*.66,963-1225.])-b;print('hyoide',t)
            cale([n],[np.r_[t+(0,y,z),q[3:]] for y in(0,*ov) for z in(0,*ov)],(2.,1.),False,.01,n)
        sys.exit()
    if sys.argv[1:]==['hyo']:
        for n,b in ()and (('vertebra_cervicalis_5',(15,24,-6.5,8,0,1)),('vertebra_cervicalis_6',(15.5,26,-5.5,7,0,0)),('vertebra_cervicalis_7',(16,27.5,-4.5,6,0,0))):
            b=np.array(b,float);cale([n],[b]+[b+np.r_[0,y,z,0,0,0] for y in(-3,0,3) for z in(-3,0,3)],(2.,1.),False,.01,n)
        n='os_hyoideum';b=np.array((16.3,24.8,-12.1,7,1,1.2));cale([n],[b],(1.,),False,.06,n)
        sys.exit()
    if sys.argv[1:]==['cou']:
        for n in ['vertebra_cervicalis_%d'%i for i in range(3,8)]+['vertebra_thoracica_01','vertebra_thoracica_02']:
            r=json.load(open(f'/tmp/mus/co/rec0/rec_{n}.json'));p=geo([n])[0].mean(0);c=np.array(r['c']);A=Ro.from_rotvec(r['r']).as_matrix();t=(p-c)@A.T+c+r['t']-p;b=np.r_[t,np.array(r['r'])*60]
            print(np.round(b,1));cale([n],[b]+[b+np.r_[x,y,z,0,0,w] for x in(-4,0,) for y in(-5,0,5) for z in(-10,-5,0,5) for w in(0,)],(2.,1.),False,.004,n)
        sys.exit()
    q,o=cale(VO,D,(4.,2.,1.),True,0.,'crane');json.dump(dict(q=q.tolist(),o=o.tolist()),open('/tmp/mus/co/crane.json','w'))
    # mandibule, os hyoïde, C1, C2 : départ sur la position donnée par le crâne
