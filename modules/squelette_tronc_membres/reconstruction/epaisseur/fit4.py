import sys;sys.path.insert(0,'/tmp/ep')
from fit import *
from concurrent.futures import ProcessPoolExecutor
def tr(p,q,N,c0):
    a=p[2];R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);return (q-c0)@R.T+c0+p[:2],N@R.T
def score(F,q,n,h):
    g=lambda s:nd.map_coordinates(F,[568-(q[:,1]+s*n[:,1])/.33,1024+(q[:,0]+s*n[:,0])/.33],order=1);return np.clip(g(-h)-g(h),-20,80).mean()
def un(a):
    z,c=a;Z=np.load('/tmp/ex4/tout.npz');M=np.load('/tmp/ep/minces.npz');G,Gf,im_=ima(z);best=None
    V={f'costa_{i:02d}_{c}':(Z[f'costa_{i:02d}_{c}/v'],M[f'costa_{i:02d}_{c}/v'],Z[f'costa_{i:02d}_{c}/t']) for i in range(1,13)}
    for dz in np.arange(-15,15.1,3):
        K={n:contour(v,t,z+dz) for n,(v,w,t) in V.items() if v[:,2].min()+3<z+dz<v[:,2].max()-3};K={n:k for n,k in K.items() if k is not None and k[2]<260}
        if len(K)<3:continue
        q=np.concatenate([k[0] for k in K.values()]);N=np.concatenate([k[1] for k in K.values()]);c0=q.mean(0)
        g=[(score(Gf,q[::4]+[x,y],N[::4],2.),x,y) for x in range(-24,25,3) for y in range(-6,43,3)];s,x,y=max(g);p=np.array([x,y,0.])
        r=minimize(lambda p:-score(Gf,*tr(p,q,N,c0),2.),p,method='Nelder-Mead',options=dict(initial_simplex=np.array([p]+[p+e for e in np.diag([2,2,.06])])))
        if best is None or -r.fun>best[0]:best=(-r.fun,dz,r.x,c0,list(K))
    s,dz,p,c0,L=best;out=[];ov=[]
    for n in L:
        v,w,t=V[n];A,B=contour(v,t,z+dz),contour(w,t,z+dz)
        if B is None:continue
        q,N=tr(p,A[0],A[1],c0);e,f=ajuste(q,N,z,(0,0),3);q2,N2=tr(p,B[0],B[1],c0);e2,f2=ajuste(q2,N2,z,e[:2],1.5);out.append((n,e[3],e2[3],f,f2,np.hypot(*e[:2]),B[2]/A[2]))
        a=np.array([e2[0],e2[1],e2[2]]);ov.append(tr(a,q2,N2,q2.mean(0))[0])
    return z,c,s,dz,p,out,ov
if __name__=='__main__':
    T=[(z,c) for z in range(-380,-601,-5) for c in('dx','sn')]
    with ProcessPoolExecutor(4) as P:R=list(P.map(un,T))
    X=[]
    for z,c,s,dz,p,o,ov in R:
        print(z,c,'score %.0f dz %d'%(s,dz),p.round(2),[(n[6:8],round(a,2),round(b,2),int(f),round(d,1)) for n,a,b,f,g,d,_ in o]);X+=[(a,b) for n,a,b,f,g,d,_ in o if f>28 and d<3 and abs(a)<1.8]
    for s0,f0,d0 in((25,20,3),(30,20,3),(30,25,2),(35,25,2)):
        X=np.array([(a,b,s*10+(c=='dx')) for z,c,s,dz,p,o,ov in R if s>=s0 for n,a,b,f,g,d,_ in o if f>f0 and d<d0 and abs(a)<2.4])
        rng=np.random.default_rng(0);bt=[np.median(X[rng.integers(0,len(X),len(X)),0]) for _ in range(500)]
        print(s0,f0,d0,'n',len(X),'ancien',np.percentile(X[:,0],(25,50,75)).round(2),'nouveau',np.percentile(X[:,1],(25,50,75)).round(2),'IC95 med ancien',np.percentile(bt,(2.5,97.5)).round(2),'dx/sn',[np.median(X[X[:,2]%10%2==k,0]).round(2) if 0 else '' for k in(0,1)])
    raise SystemExit
    for i,z in enumerate((-460,-520)):
        im=Image.open(f'/tmp/ep/{963-z}a.png').convert('RGB');D=ImageDraw.Draw(im)
        for r in R:
            if r[0]==z:
                for q in r[6]:D.line([(1024+x/.33,568-y/.33) for x,y in np.r_[q,q[:1]]],fill=(0,255,0),width=1)
        W.paste(im.crop((500,100,1500,850)),(i%2*1000,0));W.paste(im.crop((600,150,850,525)).resize((500,750)),(i*1000,750));W.paste(im.crop((1150,150,1400,525)).resize((500,750)),(i*1000+500,750))
    W.save('/tmp/ep/cotes.png')
