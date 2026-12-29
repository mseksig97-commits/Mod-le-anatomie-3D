import sys,os;sys.path.insert(0,'/tmp/ep')
from fit import *
from concurrent.futures import ProcessPoolExecutor
zs=np.array(sorted(963-int(f[:4]) for f in os.listdir('/tmp/ep') if f.endswith('a.png')))
def un(n):
    im.clear();Z=np.load('/tmp/ex4/tout.npz');M=np.load('/tmp/ep/minces.npz');v,t,w=Z[n+'/v'],Z[n+'/t'],M[n+'/v'];a=[]
    L=[z for z in zs if v[:,2].min()+3<z<v[:,2].max()-3]
    if len(L)>12:L=[L[i] for i in np.linspace(0,len(L)-1,12).astype(int)]
    for z in L:
        A=contour(v,t,z)
        if A is None or A[2]<25:continue
        p,e=ajuste(A[0],A[1],z,(12.,25.),24);a.append((e,*p[:2]))
    if not a:return n,[]
    a=np.array(a);c=max(((np.clip(a[:,0]-8,0,30)*(np.hypot(a[:,1]-x,a[:,2]-y)<5)).sum(),x,y) for _,x,y in a);r=[]
    for z in L:
        b=None
        for dz in(-4,-2,0,2,4):
            A=contour(v,t,z+dz);B=contour(w,t,z+dz)
            if A is None or B is None or A[2]<25:continue
            p,e=ajuste(A[0],A[1],z,c[1:],4.5)
            if b is None or e>b[0]:b=(e,p,dz,A,B)
        if b:
            e,p,dz,A,B=b;q,f=ajuste(B[0],B[1],z,p[:2],1.5);r.append((e,p[3],q[3],np.hypot(p[0]-c[1],p[1]-c[2]),abs(p[2]),z))
    im.clear();return n,r
if __name__=='__main__':
    N=[n for n in sorted({k.split('/')[0] for k in M.files}) if n.startswith(('clavicula','scapula','vertebra','os_sacrum','os_coxae','patella','talus','calcaneus','os_metat','os_metac','tibia','femur','fibula','os_cub','os_nav','phalanx_proximalis_m','manubrium','os_cap'))]
    with ProcessPoolExecutor(4) as P:R=dict(P.map(un,N))
    import pickle,re,collections;pickle.dump(R,open('/tmp/ep/f5.pkl','wb'));G=collections.defaultdict(list)
    for n,r in R.items():
        ok=[x for x in r if x[0]>18 and x[3]<6 and x[4]<.3 and abs(x[1])<2.4];g=re.sub(r'(_\d+|_dx|_sn)','',n);G[g]+=[x[1:3] for x in ok]
    for g,x in G.items():
        if len(x)>2:x=np.array(x);print('%-28s n %3d ancien'%(g,len(x)),np.percentile(x[:,0],(25,50,75)).round(2),'nouveau',np.percentile(x[:,1],(25,50,75)).round(2))
        else:print(g,'trop peu',len(x))
