"""Pose des dents du donneur sur les arcades du sujet, contacts, occlusion bouche fermée et part de racine dans l'os.

Lit et écrit dans le dossier de travail donné par la variable TRAVAIL (par défaut le dossier courant).
"""
import os
B = os.environ.get("TRAVAIL", ".")
import numpy as np,sys,json
from scipy.spatial import cKDTree
import numpy as np
from scipy.spatial import cKDTree
D=np.load(B+'/donneur2.npz');Z=np.load(B+'/lisse.npz')
N={43:'dens_caninus_inferior_dx',42:'dens_incisivus_lateralis_inferior_dx',41:'dens_incisivus_medialis_inferior_dx',31:'dens_incisivus_medialis_inferior_sn',32:'dens_incisivus_lateralis_inferior_sn',33:'dens_caninus_inferior_sn',34:'dens_premolaris_primus_inferior_sn'}
def rep(v,haut=False,h=6):
    e=v[:,2].min() if haut else v[:,2].max();k=(v[:,2]-e<h) if haut else (e-v[:,2]<h);return v[k]
S=[];T=[]
for t,n in N.items():
    a,b=D[f'd{t}/v'],Z[n+'/v'];ca,cb=rep(a),rep(b)
    def md(c,tan):return np.ptp(c@tan)
    S.append(ca.mean(0));T.append(cb.mean(0));print(t,'long',np.ptp(a[:,2]).round(1),np.ptp(b[:,2]).round(1),'couronne dx,dy',np.ptp(ca,0)[:2].round(1),np.ptp(cb,0)[:2].round(1))
S,T=np.array(S),np.array(T)

Q=dict(pitch=-14.,elarg=0.,elh=-.07,biais=-.18,theta=7.,dy=0.,dz=0.,ux=-.7,uy=3.5,uz=2.,uroll=-2.,ovy=-1.2,ovz=.9);Q.update({k:float(v) for k,v in(a.split('=') for a in sys.argv[1:])})
S,T=np.array(S),np.array(T)
def rx(d):a=np.radians(d);c,s=np.cos(a),np.sin(a);return np.array([[1,0,0],[0,c,-s],[0,s,c]])
def rz(d):a=np.radians(d);c,s=np.cos(a),np.sin(a);return np.array([[c,-s,0],[s,c,0],[0,0,1]])
a,b=(S-S.mean(0))[:,:2],(T-T.mean(0))[:,:2];yaw=np.degrees(np.arctan2((a[:,0]*b[:,1]-a[:,1]*b[:,0]).sum(),(a*b).sum()))
R=rx(Q['pitch'])@rz(yaw);t0=T.mean(0)-R@S.mean(0)+[0,Q['dy'],Q['dz']]
xm=T[2:4,0].mean();yc=-92.
cond=Z['mandibula/v'];cond=cond[cond[:,2]>cond[:,2].max()-14];cond=cond[cond[:,1]>-45];AX=cond.mean(0)
def mapc(p,haut):
    q=R@p+t0;d=max(0,q[1]-yc);e=Q['elh'] if haut else Q['elarg'];k=e*min(d,20)/20;q=q.copy();q[0]=xm+(q[0]-xm)*(1+k)+(0 if haut else Q['biais']*d)
    if haut:q=q+[0,Q['ovy'],Q['ovz']*max(0,1-d/28)]
    return q
TT=[u+v for u in(10,20,30,40) for v in range(1,9)]
src=lambda t:(D[f'd{t}/v'],D[f'd{t}/t'])
def mir(t):
    v,k=src(t);m=src(41)[0][:,0].min()/2+src(31)[0][:,0].max()/2;v=v.copy();v[:,0]=2*m-v[:,0];return v,k[:,::-1]
P={}
for t in TT:
    v,k=mir(48) if t==38 else src(t)
    c=v.mean(0);e=.5;J=np.stack([(mapc(c+e*np.eye(3)[i],t<30)-mapc(c-e*np.eye(3)[i],t<30))/(2*e) for i in range(3)],1);U,_,W=np.linalg.svd(J);r=U@W
    v=(v-c)@r.T+mapc(c,t<30)
    if t<30:
        a=np.radians(Q['uroll']);ro=np.array([[np.cos(a),0,-np.sin(a)],[0,1,0],[np.sin(a),0,np.cos(a)]]);pv=np.array([xm,-85,-212.]);v=(v-pv)@ro.T+pv
        rr=rx(-Q['theta']);v=(v-AX)@rr.T+AX+[Q['ux'],Q['uy'],Q['uz']]
    P[t]=(v,k)
# --- espacement : blocs lateraux glisses le long de l'arcade contre les dents de cette femme
from scipy.spatial import cKDTree as KT
from skimage.measure import points_in_poly
def sig(q,b):
    v,k=b;f=v[k];n=np.zeros_like(v);fn=np.cross(f[:,1]-f[:,0],f[:,2]-f[:,0])
    for i in range(3):np.add.at(n,k[:,i],fn)
    n/=np.linalg.norm(n,axis=1)[:,None]+1e-9
    if np.einsum('ij,ij->',f[:,0],np.cross(f[:,1],f[:,2]))<0:n=-n
    d,i=KT(v).query(q);return np.where(((q-v[i])*n[i]).sum(1)<0,-d,d)
def ecart(a,b,ka=None,kb=None):
    """distance signee minimale de a a la surface b (negative = penetration)"""
    v,k=b;n=np.zeros_like(v);f=v[k];fn=np.cross(f[:,1]-f[:,0],f[:,2]-f[:,0])
    for i in range(3):np.add.at(n,k[:,i],fn)
    n/=np.linalg.norm(n,axis=1)[:,None]+1e-9
    if np.einsum('ij,ij->',f[:,0],np.cross(f[:,1],f[:,2]))<0:n=-n
    d,i=KT(v).query(a[0]);s=((a[0]-v[i])*n[i]).sum(1);return float(np.where(s<0,-np.abs(s),d).min())
E={t:(Z[n+'/v'],Z[n+'/t']) for t,n in N.items()}
def colle(chaine,fixe):
    prec=E[fixe]
    for j,t in enumerate(chaine):
        c0=prec[0].mean(0);c1=P[t][0].mean(0);u=c1-c0;u[2]=0;u/=np.linalg.norm(u);lo,hi=-6.,9.
        for _ in range(12):
            m=(lo+hi)/2;g=ecart((P[t][0][::3]+u*m,None),prec)
            if g>.05:hi=m
            else:lo=m
        for q in chaine[j:]:P[q]=(P[q][0]+u*hi,P[q][1])
        print('glisse',t,round(hi,2),end='; ');prec=P[t]
for q,dx in((35,-3.),(36,-1.5),(37,-.5)):P[q]=(P[q][0]+[dx,0,0],P[q][1])
colle([35,36,37],34);colle([44,45,46,47],43)
cot={11:[11,12,13,14,15,16,17],21:[21,22,23,24,25,26,27]}
for c,L in cot.items():
    for a,b in zip(L,L[1:]):
        for _ in range(30):
            g=ecart((P[b][0][::3],None),P[a])
            if g>.03:break
            u=P[b][0].mean(0)-P[a][0].mean(0);u[2]=0;u/=np.linalg.norm(u)
            for q in L[L.index(b):]:P[q]=(P[q][0]+u*max(.05,-g*.7),P[q][1])
print()
g=ecart((P[21][0][::3],None),P[11]);print('11|21',round(g,2))
if g<.03:
    for c,s in((11,-1),(21,1)):
        for q in cot[c]:P[q]=(P[q][0]+[s*(.03-g)/2*1.1,0,0],P[q][1])
# occlusion : dents du haut ramenees sur la mandibule (fermeture)
rr=rx(Q['theta']);F={t:((P[t][0]-AX-[Q['ux'],Q['uy'],Q['uz']])@rr.T+AX,P[t][1]) for t in P if t<30}
bas={**E,**{t:P[t] for t in(35,36,37,44,45,46,47)}}
for h in sorted(F):
    if h%10==8:continue
    r=sorted((round(ecart((F[h][0][::2],None),bas[b]),2),b) for b in bas if abs(F[h][0].mean(0)-bas[b][0].mean(0))[[0,1]].max()<14)
    print(h,r[:3],end=' | ')
print()
mb=(Z['mandibula/v'],Z['mandibula/t']);print('48/38 dans la mandibule, part des sommets de la couronne :')
for t in(38,48):
    v=P[t][0];c=v[v[:,2]>v[:,2].max()-6][::4];print(t,int((np.array([0]) if 0 else sig(c,mb)<-.3).mean()*100),'%')
for t in(8,):P.pop(18);P.pop(28);P.pop(38);P.pop(48)
O={}
for t,(v,k) in P.items():
    if t in(31,32,33,34,41,42,43):continue
    O[f'd{t}/v'],O[f'd{t}/t']=v,k
for n in ['mandibula','maxilla_dx','maxilla_sn','os_palatinum_dx','os_palatinum_sn']+list(N.values()):
    if n+'/v' in Z.files:
        O[('e' if n.startswith('dens') else '')+n+'/v'],O[('e' if n.startswith('dens') else '')+n+'/t']=Z[n+'/v'],Z[n+'/t']
np.savez(B+'/pl.npz',**O)

# racines : part de la longueur portee par l'os
X={'h':[(Z[n+'/v'],Z[n+'/t']) for n in('maxilla_dx','maxilla_sn')],'b':[mb]}
for t in sorted(P):
    if t in(31,32,33,34,41,42,43):continue
    v=P[t][0];h=t<30;z=v[:,2]-v[:,2].min() if h else v[:,2].max()-v[:,2];hc=10 if (h and t%10<4) else 7.5
    r=v[z>hc][::3];s=np.minimum.reduce([sig(r,b) for b in X['h' if h else 'b']]);print(t,'racine %.1f mm, dans l os %d%%'%(z.max()-hc,(s<0).mean()*100),end=' | ')
