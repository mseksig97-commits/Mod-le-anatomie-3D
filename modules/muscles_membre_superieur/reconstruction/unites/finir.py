"""Écarte les muscles voisins (jeu de 0,5 mm), refait les maillages et garde teinte et fibres."""
import edt,sys,glob,re,numpy as np;sys.path[:0]=['/tmp/mu']
from unite import *
from concurrent.futures import ProcessPoolExecutor
CH=[('triceps_brachii',),('biceps_femoris',),('rectus_femoris','vastus'),('gastrocnemius','soleus')]
fam=lambda n:next((i for i,c in enumerate(CH) if any(x in n for x in c)),n)
RG=[('longissimus_capitis',),('trapezius',),('splenius',),('latissimus',),('serratus_posterior',),('obliquus_externus',),('obliquus_internus',),('transversus_abd',),('rectus_abdominis','iliocostalis','longissimus_thoracis','transversospinales','quadratus_lumb')]
rang=lambda n:next((i for i,c in enumerate(RG) if any(x in n for x in c)),None)   # nappes minces : la plus superficielle garde son épaisseur, la profonde s'écarte
class O:pass
def charger(f):
    z=np.load(f);o=O();o.nom=f.split('/')[-1][:-4];o.lo=z['lo'];o.f=z['f'];o.n=o.f.shape;o.hi=o.lo+np.array(o.n)*H;o.b0=z['v'].min(0);o.b1=z['v'].max(0);return o
def un(a):
    f,D,BX=a;s=f[-6:-4];o=charger(f);F=o.f.astype('f4');G=F.copy();z=np.load(f);KA=cKDTree(z['v']);TA=z['T']
    for g in glob.glob(f'{D}/*.npz'):
        if g==f:continue
        b0,b1=BX[g]
        if (b0>o.b1+1).any() or (b1<o.b0-1).any():continue
        meme=fam(g.split('/')[-1][:-7])==fam(o.nom[:-3]) and g[-6:]==f[-6:]
        b=charger(g);d=(o.lo-b.lo)/H;k=np.round((np.maximum(o.b0,b0)-2-o.lo)/H).astype(int).clip(0);e=np.round((np.minimum(o.b1,b1)+2-o.lo)/H).astype(int);e=np.minimum(e,o.n)
        if (e<=k).any():continue
        A=tuple(slice(x,y) for x,y in zip(k,e));fa=F[A];q=np.argwhere(fa>-1.2)
        if not len(q):continue
        fb=nd.map_coordinates(b.f.astype('f4'),(q+k+d).T,order=1,mode='constant',cval=-6);m=fb>-1.2
        if meme:m&=z['T'][cKDTree(z['v']).query((q+k)*H+o.lo)[1]]<.5   # chefs d'un même muscle : écartés dans la chair, unis dans le tendon commun
        q=q[m]+k;ix=tuple(q.T);ra,rb=rang(o.nom),rang(g)
        if ra is not None and rb is not None and ra!=rb:
            if ra>rb:G[ix]=np.minimum(G[ix],-fb[m]-.5)
            continue
        if not len(q):continue
        # le tendon garde sa section, la chair voisine s'écarte
        if not meme:
            P=q*H+o.lo
            with np.load(g) as y:vb,Tb=y['v'],y['T']
            c=((vb>P.min(0)-4)&(vb<P.max(0)+4)).all(1);tb=Tb[c][cKDTree(vb[c]).query(P)[1]]>.5 if c.any() else np.zeros(len(P),bool);ta=TA[KA.query(P)[1]]>.5
        else:ta=tb=np.zeros(len(q),bool)
        x=(F[ix]-fb[m])/2-.25;x=np.where(ta&~tb,F[ix],np.where(tb&~ta,-fb[m]-.5,x));G[ix]=np.minimum(G[ix],x)
    if 'ame' in z.files and len(z['ame']) and True:                         # l'âme du tendon n'est jamais coupée
        sk=np.zeros(o.n,bool);i=np.round((z['ame']-o.lo)/H).astype(int);i=i[((i>=0)&(i<np.array(o.n))).all(1)];sk[tuple(i.T)]=1;G=np.maximum(G,(.95-edt.edt(np.ascontiguousarray(~sk),anisotropy=(H,)*3)).clip(-6).astype('f4'))
    m=O();m.f=G;m.lo=o.lo;v,t=Muscle.maillage(m,G);v,t=alleger(v,t);T=cKDTree(z['v']);d,i=T.query(v,k=3);w=1/(d+.05)**2;w/=w.sum(1,keepdims=True)
    q=v[t];return o.nom,v.astype('f4'),t,(z['T'][i]*w).sum(1).astype('f4'),(z['p'][i]*w[...,None]).sum(1).astype('f4'),float(np.einsum('ij,ij->',q[:,0],np.cross(q[:,1],q[:,2]))/6000)
if __name__=='__main__':
    D=sys.argv[1];R={};ME={};BX={}
    for g in glob.glob(D+'/*.npz'):
        with np.load(g) as y:BX[g]=(y['v'].min(0),y['v'].max(0))
    if len(sys.argv)>3:G_=[g for g in BX if re.search(sys.argv[3],g)]
    else:G_=list(BX)
    with ProcessPoolExecutor(3) as X:
        for n,v,t,T,p,V in X.map(un,[(f,D,BX) for f in sorted(G_)]):print(n,len(t),round(V,1),flush=True);R.update({n+'/v':v,n+'/t':t,n+'/T':T,n+'/p':p});ME[n]=V
    np.savez(sys.argv[2],**R);json.dump({k:round(x,1) for k,x in ME.items()},open(sys.argv[2][:-4]+'.json','w'),indent=0);print(len(ME))
