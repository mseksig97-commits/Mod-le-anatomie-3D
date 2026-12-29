"""Recalage rigide des os de la hanche et de l'épaule (scanner) sur les cryosections ; coupes tous les 1 mm"""
import sys,os,pickle,numpy as np;sys.path.insert(0,'/tmp/cp')
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from scipy import ndimage as nd
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro
REG=dict(hanche_dx=(1805,1890,560,960,300,700),hanche_sn=(1805,1890,1150,1550,300,700),epaule_dx=(1240,1330,400,850,230,680),epaule_sn=(1240,1330,1330,1780,230,680))
BOS={'hanche':(('os_coxae',),('femur',)),'epaule':(('scapula',),('humerus',))}
def pix(p,r):n0,n1,x0,x1,y0,y1=REG[r];return np.stack([963-p[...,2]-n0,(568-p[...,1]/.33)-y0,1024+p[...,0]/.33-x0])
def tel():
    from cr import f
    for a,b in(('hanche_dx','hanche_sn'),('epaule_dx','epaule_sn')):
        n0,n1=REG[a][:2]
        with ThreadPoolExecutor(12) as e:I=list(e.map(lambda n:np.asarray(f(f'{n}a')),range(n0,n1)))
        for r in(a,b):x0,x1,y0,y1=REG[r][2:];np.save(f'/tmp/cp/w_{r}.npy',np.stack([i[y0:y1,x0:x1] for i in I]))
def F(r):
    I=np.load(f'/tmp/cp/w_{r}.npy');o={}
    for s in(5,2.5,1.2):
        H=0
        for k in range(3):
            a=nd.gaussian_filter(I[...,k].astype('f4'),(s*.33,s,s));H=H+np.sqrt(sum(np.gradient(a,h,axis=x)**2 for x,h in enumerate((3.,1.,1.))))
        o[s]=np.minimum(H/3,np.percentile(H/3,99.5)).astype('f4')
    return o
def normales(v,t):
    n=np.zeros_like(v);f=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    for i in range(3):np.add.at(n,t[:,i],f)
    s=np.sign((v[t[:,0]]*f).sum());return s*n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-9)
def un(r):
    Z=np.load('/tmp/cp/lisse_h.npz');reg,c=r.split('_');G=F(r);R={}
    B=[f'{b[0]}_{c}' for b in BOS[reg]];z0,z1=963-REG[r][1]+4,963-REG[r][0]-4;ini=None
    for n in B[::-1]:   # la tête d'abord, puis l'os porteur
        v=Z[n+'/v'].astype(float);k=(v[:,2]>z0)&(v[:,2]<z1)
        if n.startswith('scap'):s=1 if c=='dx' else -1;k&=(v[:,0]*s<-95)
        if n.startswith('os_c'):s=1 if c=='dx' else -1;k&=(v[:,0]*s<-50)
        v=v[k];v=v[np.random.default_rng(0).choice(len(v),5000,replace=False)];o=v.mean(0)
        def score(p,s,m=1):return -nd.map_coordinates(G[s],pix((v[::m]-o)@Ro.from_rotvec(p[3:]/50).as_matrix().T+o+p[:3],r),order=1,cval=0).mean()
        g=[(score(np.r_[x,y,z,0,0,0],5,6),x,y,z) for x in range(-30,31,3) for y in range(-15,55,3) for z in range(-12,13,3)];g.sort();best=None
        st=[np.r_[q[1:],0,0,0].astype(float) for q in g[:6]]+([np.r_[ini[:3],0,0,0]] if ini is not None else [])
        for p in st:
            for s in(5,2.5,1.2):p=minimize(score,p,args=(s,2),method='Powell',options=dict(xtol=.03,ftol=1e-5)).x
            e=score(p,1.2)
            if best is None or e<best[0]:best=(e,p)
        R[n]=(best[1],o);ini=best[1];print(n,round(best[0],2),best[1].round(2),flush=True)
        q=(v-o)@Ro.from_rotvec(best[1][3:]/50).as_matrix().T+o+best[1][:3]
    return R
def applique(R,n,v):p,o=R[n];return (v-o)@Ro.from_rotvec(p[3:]/50).as_matrix().T+o+p[:3]
if __name__=='__main__':
    if not os.path.exists('/tmp/cp/w_epaule_sn.npy'):tel()
    R={}
    with ProcessPoolExecutor(4) as e:
        for x in e.map(un,REG):R.update(x)
    pickle.dump(R,open('/tmp/cp/recal.pkl','wb'))
