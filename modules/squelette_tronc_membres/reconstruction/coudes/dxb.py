import sys;sys.path.insert(0,'/tmp')
src=open('/tmp/fin.py').read();exec(src[:src.index("\nfor c,s in(('g'")].replace("recal2","recal3"))
from concurrent.futures import ProcessPoolExecutor
t=outils('g');b0=src
def scoreR(p,X,N,rm=234):
    i,r=t['prof'](p,X,N,-1.);e,r2=t['prof'](p,X,N,1.6);w=(r<rm)&(r2<rm);return (i-e)[w].mean() if w.sum()>120 else 0
def rc(p,cE):
    R=Ro.from_rotvec(p[:3]).as_matrix();return np.r_[p[:3],R@(cE-p[6:9])+p[6:9]+p[3:6]-cE,cE]
def run(a):
    n,rg,k,d0,pen,rm=a;X,N=t['surf'](n,*rg);cE=X.mean(0);b=rc(q[k],cE)
    app=lambda d:np.r_[(Ro.from_rotvec(np.radians(d[3:]))*Ro.from_rotvec(b[:3])).as_rotvec(),b[3:6]+d[:3],cE]
    f=lambda d:-scoreR(app(d),X,N,rm)+pen*(d[3:]**2).sum()
    m=minimize(f,np.array(d0,float),method='Nelder-Mead',options=dict(xatol=.03,fatol=.1,maxiter=350,initial_simplex=np.r_[[np.array(d0,float)],np.array(d0,float)+np.eye(6)*1.2]))
    return n,rm,d0,round(-m.fun),m.x.round(2),app(m.x)
if __name__=='__main__':
    J=[(1,(300,460),'humerusbas_dx',(0,0,z,rx,ry,0),.5,rm) for rm in(229,234) for z,rx,ry in((0,0,0),(3,0,0),(-3,0,0),(0,0,4),(0,0,-4),(3,4,0))]
    J+=[(2,(420,640),'avantbrasF_dx',(0,0,z,0,ry,0),.5,235) for z in(-3,0,3,5) for ry in(0,)]
    with ProcessPoolExecutor(4) as e:R=list(e.map(run,J))
    for r in R:print(r[:5])
    H=max([r for r in R if r[0]==1 and r[1]==229],key=lambda r:r[3]);U=max([r for r in R if r[0]==2],key=lambda r:r[3])
    q['humerusG_dx']=H[5];q['ulnaG_dx']=U[5];np.savez('/tmp/cryo/recal4.npz',**q)
    import sup;sup.q=q
    sup.planche('g','dx',[1505,1515,1520,1525,1532,1539,1543,1546,1550,1553,1560,1570,1590,1600,1615],(-245,-195,15,80),'/tmp/cryo/sup_dx.png',[('humerus',1,'humerusG',(0,255,0)),('ulna',2,'ulnaG',(255,80,80)),('radius',3,'avantbrasF',(80,180,255))],sc=6)
