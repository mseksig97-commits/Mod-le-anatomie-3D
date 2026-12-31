"""Grand rond, coracobrachial, biceps brachial et chef long du triceps, dessinés sur les os.
Chaque chef est un fuseau : stations (centre, demi-largeur, demi-épaisseur, sens de la largeur, part de tendon) reliées par une courbe lisse.
Les chefs sont réunis sans arête, puis soustraits des os, de la coiffe et des voisins déjà construits. groupe2.py"""
import sys;sys.path[:0]=['/tmp/sy','/tmp/mu']
import numpy as np,igl
from scipy.interpolate import PchipInterpolator as PC,CubicSpline as CS
from scipy.spatial import cKDTree as K
from scipy.ndimage import gaussian_filter,map_coordinates
from coiffe import sc,T,dehors,mailler,volume,O,sg
X_,Z_=(1,0,0),(0,0,1)
M={
'teres_major':[[((-98,90,-405),12,1.5,(-.3,-.35,.9),0),((-109,88.5,-402),16.5,4.6,(-.3,-.35,.9),0),((-127,73,-392),17.5,7.3,(-.3,-.3,.9),0),((-143,48.5,-378),17,7.2,(-.2,-.2,1),0),((-152,23,-361),16,4.6,(-.1,0,1),.25),((-156,2,-347),15,2.6,Z_,1),((-163,-7.8,-338),15,1.8,Z_,1),((-171.5,-8,-335),14,1.4,Z_,1)]],
'coracobrachialis':[[((-130,-12,-311),4,3,X_,.9),((-134,-14,-324),6,4,X_,.4),((-142,-14,-345),8.5,6,X_,0),((-153,-9,-370),9,7,X_,0),((-164,-2,-396),8,6,X_,0),((-172.5,3,-418),6,4,(1,1,0),.2),((-178,5.5,-438),4.5,2.2,(.2,1,0),.8),((-182,7,-456),4,1.8,(0,1,0),1)]],
'biceps_brachii':[
 [((-134,20.5,-300),2.6,1.8,(.3,-1,0),1),((-142,13,-294),2.8,1.8,(.6,-1,0),1),((-151,5,-290.5),3,1.8,(.7,-.8,0),1),((-161,-3,-290),3,1.8,(.8,-.7,0),1),((-169.5,-11,-296),3,1.8,(1,-.4,0),1),((-174,-13,-307),2.8,2,X_,1),((-176,-12.5,-326),2.8,2,X_,1),((-178,-12.5,-350),3.2,2.4,X_,1),((-182,-15,-375),6,4.5,X_,.5),((-189,-22,-405),12.5,9.5,X_,0),((-195,-29,-445),15.5,11.5,X_,0),((-198,-31,-485),14.5,11.5,X_,0),((-201,-29,-518),11,8.5,X_,.1),((-204,-25.5,-545),7,4.5,X_,.8),((-209,-22,-572),4.6,2.2,X_,1),((-217,-15.5,-591),4.2,2,(1,0,.3),1),((-224,-7,-602),4.2,1.9,(1,0,1),1),((-228,-2,-608),4,1.5,(.6,0,1),1)],
 [((-129.5,-13,-311),4,2.4,X_,1),((-136,-20,-325),5,3,X_,1),((-144,-24,-346),7,4.5,X_,.5),((-154,-26,-370),10,7.5,X_,0),((-166,-29,-402),13,10,X_,0),((-174,-32,-440),14.5,11.5,X_,0),((-180,-33,-480),13.5,11,X_,0),((-188,-31,-514),10.5,8,X_,.1),((-197.5,-27,-540),7,4.6,X_,.7),((-204,-24.3,-556),4.6,2.8,X_,1),((-209,-22,-572),2.5,1.2,X_,1)]],
'triceps_brachii_caput_longum':[[((-145.5,26,-335),6,2,(.4,-.6,.7),1),((-149.5,34,-348),6.5,2.6,(.8,-.6,.2),.9),((-157,43,-368),8.5,4.5,(1,-.2,0),.2),((-165,47,-396),14,10,X_,0),((-171,48,-432),18,13.5,X_,0),((-178,45,-470),16.5,12.5,X_,0),((-186.5,38,-506),12.5,8,X_,.3),((-195,30.5,-536),10,3.4,X_,1),((-203,27.5,-558),10,2,X_,1),((-207,27,-568),9,1.2,X_,1)]],
'triceps_brachii_caput_laterale':[[((-178,16.2,-355),6,2.2,(1,.3,0),.3),((-183,17.5,-376),9,5.5,(1,.4,0),0),((-191,22.5,-402),13.5,9.5,(1,.5,0),0),((-199,28.5,-432),16,11.5,(1,.55,0),0),((-206.5,31.5,-466),16.5,12,(1,.5,0),0),((-211.5,32,-500),14.5,9.5,(1,.4,0),0),((-213,30.5,-525),12.5,6,(1,.25,0),.3),((-211,28.5,-545),10,3,(1,.1,0),1),((-209,28,-560),8,1.8,X_,1),((-208,28,-568),7,1.2,X_,1)]],
'triceps_brachii_caput_mediale':[[((-183,17,-400),5,2,X_,.2),((-182.5,21,-425),9,6,X_,0),((-186,25,-455),14,9,X_,0),((-194,28,-490),19,10,X_,0),((-201,26,-520),20,8,X_,0),((-204,24,-540),17,5.5,X_,.2),((-206,23.5,-553),12,3,X_,.9),((-207,24.5,-562),8,1.3,X_,1)]],
'brachialis':[[((-187,-6,-400),6,2,X_,.2),((-190,-7,-422),14,6.5,X_,0),((-195,-7.5,-455),20.5,10.5,X_,0),((-200,-7,-490),22,12.5,X_,0),((-203,-7.5,-524),19.5,12,X_,0),((-207,-12.5,-552),13.5,9,X_,0),((-213,-13.5,-572),10.5,5.5,X_,.35),((-217,-5,-586),7.5,3.2,X_,1),((-219.5,2.5,-595),6.5,2.2,X_,1),((-221,6,-602),5.5,1.6,X_,1)]]}
RAYON=1.;PAS=.8
def tube(S,m=48,n=140):
    c=np.array([s[0] for s in S],float);l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))];g=np.linspace(0,l[-1],n)
    C=CS(l,c,bc_type='natural')(g);a,b,t=(PC(l,[s[i] for s in S])(g) for i in(1,2,4));W=PC(l,np.array([np.array(s[3],float)/np.linalg.norm(s[3]) for s in S]))(g)
    assert all(np.dot(p[3],q[3])>0 for p,q in zip(S,S[1:])),'sens de la largeur inversé'
    D=np.gradient(C,axis=0);D/=np.linalg.norm(D,axis=1,keepdims=True);W-=(W*D).sum(1,keepdims=True)*D;W/=np.linalg.norm(W,axis=1,keepdims=True);N=np.cross(D,W);q=np.linspace(0,2*np.pi,m,endpoint=False)
    f=lambda x:np.sign(x)*np.abs(x)**.88                                                    # section un peu plus plate qu'une ellipse
    P=C[:,None]+(a[:,None]*f(np.cos(q)))[...,None]*W[:,None]+(b[:,None]*f(np.sin(q)))[...,None]*N[:,None]
    V=np.r_[P.reshape(-1,3),C[:1],C[-1:]];i=(np.arange(n-1)[:,None]*m+np.arange(m)).ravel();j=(np.arange(n-1)[:,None]*m+(np.arange(m)+1)%m).ravel();e=np.arange(m);k=(e+1)%m;z=(n-1)*m
    F=np.r_[np.c_[i,j,j+m],np.c_[i,j+m,i+m],np.c_[np.full(m,n*m),k,e],np.c_[np.full(m,n*m+1),z+e,z+k]];return V,F,C,W,N,a,b,t
OSN=['scapula_dx','humerus_dx','radius_dx','ulna_dx','clavicula_dx']
def construire(n,avant):
    TB=[tube(S) for S in M[n]];lo,hi=np.min([t[0].min(0) for t in TB],0)-4,np.max([t[0].max(0) for t in TB],0)+4
    gr=lambda p:np.stack(np.meshgrid(*[np.arange(a,b,p) for a,b in zip(lo,hi)],indexing='ij'),-1)
    def tout(q):
        D=np.stack([dehors(t[0],t[1],q) for t in TB]);d=D[0]
        for e in D[1:]:h=np.clip(.5+.5*(e-d)/3.,0,1);d=e*(1-h)+d*h-3.*h*(1-h)*(h*(1-h)*4)      # réunion adoucie
        for b in OSN:
            w=O[b+'/v']
            if ((w.max(0)>lo)&(w.min(0)<hi)).all():d=np.maximum(d,.2-dehors(w,O[b+'/t'].astype(int),q))
        for a in avant:
            if ((a[0].max(0)>lo)&(a[0].min(0)<hi)).all():d=np.maximum(d,.4-dehors(a[0],a[1],q))
        return d
    q3=gr(3.);d=tout(q3);q=gr(PAS);z=map_coordinates(d,((q-lo)/3.).reshape(-1,3).T,order=1,mode='nearest').reshape(q.shape[:-1]);m=np.abs(z)<4;z[m]=tout(q[m]);v,t=mailler(gaussian_filter(z,.7/PAS),PAS,lo)
    # attributs : teinte du tendon, coordonnée constante le long des fibres
    R=[]
    for i,(V,F,C,W,N,a,b,te) in enumerate(TB):
        k=K(C).query(v)[1];r=v-C[k];x,y=(r*W[k]).sum(1)/a[k],(r*N[k]).sum(1)/b[k];R.append((np.hypot(x,y),te[k],np.c_[x*a.max()*1.2,y*b.max()*1.2,np.full(len(v),60.*i)]))
    c=np.argmin([r[0] for r in R],0);tt=np.array([r[1] for r in R])[c,np.arange(len(v))];p=np.array([r[2] for r in R])[c,np.arange(len(v))]
    print(n,'volume',round(volume(v,t),1),'faces',len(t),flush=True);return v,t,sg(tt,.25,.75),p
if __name__=='__main__':
    co=np.load('coiffe.npz');av=[(co[k+'/v'],co[k+'/t']) for k in(x[:-2] for x in co.files if x.endswith('/v')) if 'supraspin' not in k];R={}        # le supra-épineux est refait ensuite, autour du tendon du biceps
    for n in('coracobrachialis','biceps_brachii','triceps_brachii_caput_longum','triceps_brachii_caput_laterale','triceps_brachii_caput_mediale','teres_major','brachialis') if len(sys.argv)<2 else sys.argv[1:]:
        v,t,te,p=construire(n,av);av.append((v,t));k=f'musculus_{n}_dx'
        for a,b in zip('vtTp',(v,t,te,p)):R[f'{k}/{a}']=b
    np.savez('groupe2.npz',**R)
