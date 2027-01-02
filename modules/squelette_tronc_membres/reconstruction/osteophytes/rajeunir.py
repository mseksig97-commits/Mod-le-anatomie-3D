"""Efface les ostéophytes : bords des corps vertébraux ramenés à un débord régulier, puis petites excroissances des autres os.
Usage : rajeunir.py <os.npz> <disques.npz> <sortie.npz> [journal.json]   Les sommets gardent leur ordre : le déplacement se lit par différence."""
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import gaussian_filter1d as gf
from scipy.sparse import coo_matrix,diags
Z=dict(np.load(sys.argv[1]));DI=np.load(sys.argv[2])
VERT=[f'vertebra_cervicalis_{i}' for i in range(3,8)]+[f'vertebra_thoracica_{i:02d}' for i in range(1,13)]+[f'vertebra_lumbalis_{i}' for i in range(1,7)]
DN=sorted([k[:-2] for k in DI.files if k.endswith('/v') and 'intervertebralis' in k],key=lambda n:-DI[n+'/v'][:,2].mean());CD={n:DI[n+'/v'].mean(0).astype(float) for n in DN}
sm=lambda x:(lambda y:y*y*(3-2*y))(np.clip(x,0,1))
def adj(n,t):
    e=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)).tocsr();A.data[:]=1;return diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def normales(v,t):
    c=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]);n=np.stack([sum(np.bincount(t[:,j],c[:,i],len(v)) for j in range(3)) for i in range(3)],1);s=np.sign(np.einsum('ij,ij->',v[t[:,0]]-v[0],c));return s*n/np.linalg.norm(n,axis=1)[:,None].clip(1e-12)
def taubin(v,A,w,k):
    for _ in range(k):v=v+.5*w*(A@v-v);v=v-.52*w*(A@v-v)
    return v
# débord admis (mm) et arc traité (degrés depuis l'avant) : choix du projet. L'arc s'arrête avant l'uncus, la facette costale ou le pédicule
def region(n):return ((1.0,42,58),(1.2,46,62)) if 'cervic' in n else ((1.4,70,92),(1.6,70,92)) if 'thorac' in n else ((2.0,95,118),(2.0,95,118))
def corps(n,v,t):
    """débord des bords du corps, mesuré depuis la taille de la vertèbre, ramené à un débord régulier"""
    i=VERT.index(n);a=CD[DN[i]]-CD[DN[i+1]];h=np.linalg.norm(a);a/=h;c=(CD[DN[i]]+CD[DN[i+1]])/2;y=np.array([0,-1.,0]);y-=y@a*a;y/=np.linalg.norm(y);x=np.cross(a,y)
    T=np.arange(-130,131,4.);u=v.copy();info=[]
    def rep(u):q=u-c;return q@a,np.degrees(np.arctan2(q@x,q@y)),np.hypot(q@x,q@y)
    z,th,r=rep(v);B=[np.abs(th-k)<4 for k in T];W=np.array([np.percentile(r[b&(np.abs(z)<.12*h)],90) if (b&(np.abs(z)<.12*h)).any() else np.nan for b in B]);ok=np.isfinite(W);W=np.interp(T,T[ok],W[ok])
    from scipy.ndimage import median_filter;W=gf(median_filter(W,5,mode='nearest'),2.2,mode='nearest')
    for s,(cap,t0,t1) in zip((1,-1),region(n)):
        m=(s*z>.12*h)&(s*z<.75*h);lim=W+16;R=np.array([r[b&m&(r<lim[j])].max(initial=0) for j,b in enumerate(B)]);L=np.maximum(R-W,0);dans=np.abs(T)<t0
        base=float(np.clip(np.percentile(L[dans],30),.5*cap,cap));cible=np.minimum(L,base+.12*np.maximum(L-base,0));cible=gf(cible,2.,mode='nearest')
        cible=np.minimum(cible,L);g=np.where(L>.05,cible/np.maximum(L,.05),1);g=gf(g,1.2,mode='nearest')
        z,th,r=rep(u);Wi,gi=np.interp(th,T,W),np.interp(th,T,g);f=(1-sm((np.abs(th)-t0)/(t1-t0)))*sm((s*z-.08*h)/(.14*h))*(s*z<.8*h)*(r<Wi+15);rn=np.where(r>Wi,Wi+(r-Wi)*(1+(gi-1)*f),r)
        # hauteur : le bord ne dépasse plus le plateau que de 1 mm
        P=np.array([np.percentile(s*z[b&(r>.62*W[j])&(r<.85*W[j])&(s*z>.2*h)],80) if (b&(r>.62*W[j])&(r<.85*W[j])&(s*z>.2*h)).any() else np.nan for j,b in enumerate(B)]);k=np.isfinite(P);P=gf(np.interp(T,T[k],P[k]),2.5,mode='nearest');pi=np.interp(th,T,P)+.8;ex=np.where(r>.8*Wi,np.maximum(s*z-pi,0),0);dz=-s*.85*ex*f*sm((r/Wi-.8)/.15)
        q=u-c;rad=q-(q@a)[:,None]*a;u=u+rad*((rn/np.maximum(r,1e-6))-1)[:,None]+dz[:,None]*a;info.append((float(L[dans].max()),float((L-cible)[dans].max())))
    z,th,r=rep(u);t1=region(n)[0][2];info.append(None);return u,info[:2],(1-sm((np.abs(th)-t1+18)/18))*(np.abs(z)<.8*h)*(r<np.interp(th,T,W)+8)
def excroissances(v,t,A,fort,n=''):
    """saillies plus petites que leur voisinage : hauteur au-dessus de la surface très lissée, moins la hauteur moyenne de la crête voisine"""
    l=np.median(np.linalg.norm(v[t[:,0]]-v[t[:,1]],axis=1));taille=np.sort(np.ptp(v,axis=0))[1];s1=float(np.clip(.09*taille,.9,3.2))*fort;k=lambda s:int(np.clip((s/l)**2*2,2,120));u=v.copy()
    gros=s1>=3.19 and 'coccyg' not in n;irr=n.startswith(('femur','os_coxae'))   # maillages irréguliers : surface d'origine gardée hors des épines
    S=[(3.2,1.3,.2)]*2+[(1.8,1.15,.1)]*4 if gros else [(s1,1.05,.04)]*4   # fémur, os coxal : épines seulement, les larges reliefs sont normaux
    tot=np.zeros(len(v))
    for s1,ca,cb in S:
        vs=u.copy()
        for _ in range(k(s1)):vs=vs+.5*(A@vs-vs)
        N=normales(vs,t);h=((u-vs)*N).sum(1);h=np.where(np.linalg.norm(u-vs,axis=1)>2.5*np.abs(h),0,h) if gros else h;w=np.clip(h,0,None)+.02;a,b=h*w,w.copy()
        for _ in range(k(2.2*s1)):a=a+.5*(A@a-a);b=b+.5*(A@b-b)
        e=np.clip(h-ca*a/b-cb*s1,0,.9*s1);ee=e.copy()
        for _ in range(3):ee=ee+.5*(A@ee-ee)
        u=u-ee[:,None]*N;tot+=ee
    # relief irrégulier restant : filtre passe-bas sans retrait, borné
    q=taubin(u,A,1.,int(np.clip(9*(s1/l)**2,8,150)));N=normales(u,t);d=((q-u)*N).sum(1)[:,None]*N;m=np.linalg.norm(d,axis=1)[:,None];z=np.clip(tot/.15,0,1) if irr else np.ones(len(v))
    for _ in range(4 if irr else 0):z=np.maximum(z,.9*(A@z))
    return u+z[:,None]*d*np.minimum(1,.45*s1/np.maximum(m,1e-9))
EXCLUS=('os_frontale','os_parie','os_occip','os_sphen','os_temp','os_ethm','maxilla','os_zyg','os_palat','os_nasale','os_lacri','vomer','mandibula','os_hyo','dens','processus_alv','pars_alv','cartilago')
def un(n):
    v0=Z[n+'/v'].astype(float);t=Z[n+'/t'].astype(np.int64)
    if n.startswith(EXCLUS):return n,v0,None
    A=adj(len(v0),t);v=v0;I=[]
    if n in VERT:v,I,wc=corps(n,v,t);v=taubin(v,A,(np.minimum(1,wc))[:,None],130)
    v=excroissances(v,t,A,1.8 if 'coccyg' in n else 1.,n);d=np.linalg.norm(v-v0,axis=1);w=np.clip(d/.35,0,1)
    for _ in range(6):w=np.maximum(w,.96*(A@w))
    q=taubin(v,A,w[:,None],25);M=normales(v,t);v=v+((q-v)*M).sum(1)[:,None]*M;return n,v,(I,float(np.linalg.norm(v-v0,axis=1).max()),float((np.linalg.norm(v-v0,axis=1)>.5).mean()))
if __name__=='__main__':
    N=[k[:-2] for k in Z if k.endswith('/v')];N.sort(key=lambda n:-len(Z[n+'/v']))
    with ProcessPoolExecutor(4) as p:R=list(p.map(un,N))
    J={}
    for n,v,i in R:
        Z[n+'/v']=v.astype('f4')
        if i:J[n]=i
    np.savez(sys.argv[3],**Z)
    if len(sys.argv)>4:json.dump(J,open(sys.argv[4],'w'))
    for n in VERT:print(n[9:],[tuple(round(x,1) for x in a) for a in J[n][0]],'max %.1f'%J[n][1])
    print('autres',[(n,round(i[1],1),round(i[2],3)) for n,i in sorted(J.items(),key=lambda a:-a[1][1]) if n not in VERT][:40])
