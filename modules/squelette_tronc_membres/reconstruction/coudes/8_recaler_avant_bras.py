import sys;sys.path.insert(0,'/tmp')
exec(open('/tmp/bas.py').read().split("for c,s in(('g'")[0].replace("recal.npz","recal2.npz").replace("u[380:480]","u[380:600]"))
src=open('/tmp/bas.py').read();
def outils(c):
    S=np.load(f'/tmp/cryo/seg_{c}.npy',mmap_mode='r');ns={'np':np,'nd':nd,'Ro':Ro,'marching_cubes':marching_cubes,'S':S,'c':c,'Uz':Uz,'O':O,'pas':pas}
    b=src[src.index("    def surf("):src.index("    X,N=surf(1,300,460)")];import textwrap;exec(textwrap.dedent(b),ns);return ns
for c,s in(('g','dx'),('d','sn')):
    t=outils(c);XU,NU=t['surf'](2,380,695);XR,NR=t['surf'](3,380,690 if c=='g' else 585);X=np.r_[XU,XR];N=np.r_[NU,NR];p0=q[f'avantbras_{s}'];cE=X.mean(0);R=Ro.from_rotvec(p0[:3]).as_matrix();b=np.r_[p0[:3],R@(cE-p0[6:9])+p0[6:9]+p0[3:6]-cE,cE]
    def app(d):return np.r_[(Ro.from_rotvec(np.radians(d[3:]))*Ro.from_rotvec(b[:3])).as_rotvec(),b[3:6]+d[:3],cE]
    f=lambda d,X=X,N=N:-t['score'](app(d),X,N)+.6*(d[3:]**2).sum()
    for nom,Xo,No in(('avantbras',X,N),('ulna',XU,NU),('radius',XR,NR)):
        m=minimize(lambda d:f(d,Xo,No),np.zeros(6),method='Nelder-Mead',options=dict(xatol=.02,fatol=.05,maxiter=500,initial_simplex=np.r_[[np.zeros(6)],np.eye(6)*.8]));p=app(m.x)
        print(s,nom,'score %.0f -> %.0f'%(t['score'](b,Xo,No),t['score'](p,Xo,No)),'dep',m.x[:3].round(2),'rot',m.x[3:].round(2),'dz',[(d,round(t['score'](p+np.r_[0,0,0,0,0,d,0,0,0],Xo,No))) for d in(-2,-1,1,2)],flush=True);q[f'{nom}F_{s}']=p
np.savez('/tmp/cryo/recal3.npz',**{k:v[:9] for k,v in q.items()})
import sup
sup.q=np.load('/tmp/cryo/recal3.npz')
H=('humerus',1,'humerusbas',(0,255,0));U=('ulna',2,'avantbrasF',(255,80,80));R=('radius',3,'avantbrasF',(80,180,255))
sup.planche('d','sn',[1500,1505,1510,1515,1518,1521,1524,1527,1530,1540],(185,240,20,85),'/tmp/cryo/sup_sn.png',[H,U,R])
sup.planche('g','dx',[1505,1515,1525,1532,1539,1546,1553,1570,1600,1625],(-245,-190,0,80),'/tmp/cryo/sup_dx.png',[H,U,R],sc=5)
