"""Germes de gauche : étiquettes de droite portées par les os (recalage miroir os par os), puis érodées."""
import sys,json,numpy as np
sys.path.insert(0,'/tmp/mus')
from ovl import transf
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as Ro
from scipy import ndimage as nd
Z=np.load('/tmp/ep/lisse.npz')
def fit(P,Q):
    a,b=P.mean(0),Q.mean(0);U,S,V=np.linalg.svd((P-a).T@(Q-b));d=np.sign(np.linalg.det(U@V));D=np.diag([1,1,d]);R=(U@D@V).T;s=(S*[1,1,d]).sum()/((P-a)**2).sum();return R*s,b-R*s@a
def icp(g,d):  # points gauche (coupe) -> droite (coupe) , 3x4
    L=transf(g,Z[g+'/v'].astype(float));R=transf(d,Z[d+'/v'].astype(float));rng=np.random.default_rng(0);l=L[rng.choice(len(L),4000)];m=l*[-1,1,1];T=cKDTree(R);best=None
    for tw in(0,-.35,.35):
        c=m.mean(0);A=Ro.from_euler('z',tw).as_matrix();b=R.mean(0)-A@c
        for i in range(80):
            q=m@A.T+b;e,j=T.query(q);k=e<np.percentile(e,95 if i<40 else 90);A,b=fit(m[k],R[j[k]])
        e=T.query(m@A.T+b)[0];e=np.median(e)
        if best is None or e<best[0]:best=(e,A,b)
    e,A,b=best;return e,A*np.array([-1,1,1]),b
def main(lab,osn,zone,sortie,ero):
    x0,x1,y0,y1,z0,z1=zone;A=np.load(lab);W=A['W'];X0,X1,Y0,Y1,Z0,Z1=A['zone'];T=[];K=[]
    for n in osn:
        e,a,b=icp(n+'_sn',n+'_dx');print(n,'écart médian miroir',round(e,2),'mm, échelle',round(np.linalg.norm(a[:,0]),3));v=transf(n+'_sn',Z[n+'_sn/v'].astype(float));T.append((a,b));K.append(cKDTree(v[::max(1,len(v)//6000)]))
    s=(4,6,6);g=[np.arange(z0,z1+s[0],s[0]),np.arange(y0,y1+s[1],s[1]),np.arange(x0,x1+s[2],s[2])];G=np.stack(np.meshgrid(*g,indexing='ij'),-1).reshape(-1,3).astype(float)
    p=np.stack([(2*(G[:,2]+.25)-1024)*.33,(568-2*(G[:,1]+.25))*.33,963-G[:,0]],1);D=np.stack([k.query(p)[0] for k in K],1);w=1/(D+3)**3;w/=w.sum(1,keepdims=True);q=sum(w[:,i:i+1]*(p@a.T+b) for i,(a,b) in enumerate(T))
    f=np.float32([963-q[:,2],(568-q[:,1]/.33)/2-.25,(1024+q[:,0]/.33)/2-.25]).reshape(3,*map(len,g))
    zi,yi,xi=np.mgrid[z0:z1,y0:y1,x0:x1].astype('f4');c=[(zi-z0)/s[0],(yi-y0)/s[1],(xi-x0)/s[2]];F=[nd.map_coordinates(f[i],c,order=1)-o for i,o in enumerate((Z0,Y0,X0))]
    L=nd.map_coordinates(W,F,order=0,cval=0);E=np.zeros_like(L)
    from concurrent.futures import ThreadPoolExecutor
    bb=nd.find_objects(L)
    def un(i):
        if bb[i-1] is None:return
        s=bb[i-1];m=np.pad(L[s]==i,1);d=nd.distance_transform_edt(m,sampling=(1,.66,.66)).astype('f4');lm=nd.maximum_filter(d,(1,25,25));r=(m&((d>ero)|(d>.72*lm))&(d>1.2))[1:-1,1:-1,1:-1];E[s][r]=i
    with ThreadPoolExecutor(4) as ex:list(ex.map(un,range(1,len(bb)+1)))
    np.savez(sortie,L=L,E=E,noms=A['noms'],zone=zone);print('ok')
if __name__=='__main__':main(sys.argv[1],sys.argv[2].split(','),list(map(int,sys.argv[3].split(','))),sys.argv[4],float(sys.argv[5]))
