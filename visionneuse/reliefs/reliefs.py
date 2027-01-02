"""Compile les définitions de reliefs : reliefs.py <sortie.json> [os…]. Chaque relief = échantillons (point, normale, rayon mm) sur l'os."""
from vues import *
import json,re,glob
def lat():                                                 # noms latins complets, lus dans la Terminologia Anatomica 2, partie 2
    L={};k=None
    for l in open(os.environ.get('TA2','ta2-partie-2.txt')):
        l=l.lstrip('\f')
        m=re.match(r'^ {0,3}(\d{3,4}) ( *)(\S.*)$',l)
        if m:
            k=int(m[1]);s=l[m.start(3):]
            if k in L or k>1520:k=None;continue
            c0=m.start(3);L[k]=re.split(r' {2,}',s.rstrip())[0];col=c0
        elif k and k in L and l.strip() and len(L[k])<70:
            i=len(l)-len(l.lstrip())
            if -5<=i-col<=4:
                x=re.split(r' {2,}',l.strip())[0]
                L[k]+=' '+x
            else:k=None
        elif not l.strip():k=None if k is None else k
    return L
def picks(n,s,r):
    """liste de (point, normale) ; F remplit un polygone, une suite de points d'une même vue est reliée"""
    out=[];mode='';e=cadre(n,'A')[4]
    for g in s.split(';'):
        w=g.split();
        if w[0] in 'BOFJCN' and len(w[0])==1 and (w[0] in 'JC' or not re.match(r'^[-\d]',w[1])):mode=w.pop(0)
        else:mode=''
        if mode=='J':
            v,t,N,b=os_(n);o=w[0];c=n[-3:] if n[-3:] in('_dx','_sn') else ''
            if o[-1]=='*':o=o[:-1]+('_sn' if c=='_dx' else '_dx')
            else:
                for q in(o+c,o):
                    try:Z[q+'/v'];o=q;break
                    except KeyError:pass
            from scipy.spatial import cKDTree as KT
            K=KT(os_(o)[0]);d,i=K.query(v,distance_upper_bound=7);h=(v-cadre(n,'A')[3])@cadre(n,'A')[2]/e*100+50
            z=np.isfinite(d)
            if len(w)>2:z&=(h>float(w[1]))&(h<float(w[2]))
            z[z]&=(N[z]*(os_(o)[0][i[z]]-v[z])).sum(1)>.5*d[z]
            if z.sum()<5:raise Exception(('J vide',n,s))
            z&=d<np.percentile(d[z],10)+2.5 if len(w)!=4 else d<float(w[3]);k=np.where(z)[0];S=[]
            for q in k:
                if all(np.linalg.norm(v[q]-v[a])>r*.8 for a in S):S.append(q)
            # retirer les points de bord isolés
            S=[q for q in S if (np.linalg.norm(v[k]-v[q],axis=1)<r*.6).sum()>max(3,.25*np.median([(np.linalg.norm(v[k]-v[a],axis=1)<r*.6).sum() for a in S]))]
            out+=[(v[q],N[q],r) for q in S];continue
        if mode=='C':                                      # tranche : toute la surface entre deux hauteurs (axe vertical ; postérieur au pied ; y : hauteur de la vue S)
            R=repere(n);f=n.startswith(('os_metatarsi','phalanx')) and ('pedis' in n or 'metatarsi' in n);u=R[1] if f else R[2]
            if len(w)>2:u=-R[1] if w[2]=='y' else R[0]
            a,b=float(w[0]),float(w[1]);out.append((cadre(n,'A')[3]+u*((a+b)/2-50)/100*e,('T',u),(b-a)/200*e));continue
        vue=w[0];P=[tuple(map(float,x.split(','))) for x in w[1:]]
        if mode=='F':
            from matplotlib.path import Path as _P
            p=_P(P);q=np.array(P);s1=r*.95/e*100;y=q[:,1].min();j=0;P=[]
            while y<=q[:,1].max()+s1/2:
                x=q[:,0].min()+(j%2)*s1/2
                while x<=q[:,0].max():
                    if p.contains_point((x,y),radius=.01):P.append((x,y))
                    x+=s1
                y+=s1*.87;j+=1
        elif mode in('B','O'):
            for x,y in P:
                d=cadre(n,vue)[0]
                if mode=='B':q,N=point(n,vue,x,y);out.append((q+d*r,('O',-d),r*1.1))
                else:
                    a=[point(n,vue,x+np.cos(k)*r*1.15/e*100,y+np.sin(k)*r*1.15/e*100)[0] for k in np.arange(12)*np.pi/6];out.append((np.median(a,0),('O',-d),r*1.35))
            continue
        else:
            q=P;P=[q[0]]
            for a,b in zip(q[:-1],q[1:]):
                k=max(1,int(np.ceil(np.hypot(a[0]-b[0],a[1]-b[1])*e/100/(r*.8))));P+=[(a[0]+(b[0]-a[0])*i/k,a[1]+(b[1]-a[1])*i/k) for i in range(1,k+1)]
        for x,y in P:
            q,N=point(n,vue,x,y);out.append((q,None if mode=='N' else N,r))
    return out
def lire():
    D={};k=None
    for f in sorted(glob.glob('d/*.txt')):
        for l in open(f):
            l=l.strip()
            if not l or l[0]=='#':continue
            if l[0]=='[':
                k=l[1:-1].split()
                for q in k:D.setdefault(q,[])
                continue
            a=l.split('|')
            for q in k:D[q].append(a)
    return D
def compile_(n,lignes,L):
    o=[]
    for a in lignes:
        r=float(a[3]);
        try:p=picks(n,a[2],r)
        except Exception as x:print('!!',n,a[:2],repr(x)[:200]);continue
        o.append(dict(ta=int(a[0]) if a[0].isdigit() else None,la=L[int(a[0])] if a[0].isdigit() else None,fr=a[1],p=p))
    return o
def controle(n,R,vues,f=None,T=420,z=None):
    """vues de l'os avec chaque relief en couleur et son numéro"""
    import colorsys
    I=[]
    for w in vues:
        zz=None
        if '@' in w:w,q=w.split('@');zz=tuple(map(float,q.split('/')))
        im=image(n,w,T,(),zz);d,r,h,c,e=cadre(n,w);b=os_(n)[3];a=np.asarray(im).astype(float).copy();x0,x1,y0,y1=zz or (0,100,0,100);s=(x1-x0)/100*e;H=np.full((T//2,T//2,3),np.nan);M=H.copy()
        for j in range(T//2):
            for i in range(T//2):
                k=b.ray_cast(Ve(c+r*((x0/100-.5)*e+i*2/T*s)+h*((y1/100-.5)*e-j*2/T*s)-d*e),Ve(d))
                if k[0] is not None:H[j,i]=k[0];M[j,i]=k[1]
        D=ImageDraw.Draw(im,'RGBA');lab=[]
        for m,x in enumerate(R):
            g=np.zeros(H.shape[:2],bool)
            for q,N,ra in x['p']:
                v=np.linalg.norm(H-q,axis=2)<ra
                if type(N) is tuple:
                    if N[0]=='T':v=abs((H-q)@N[1])<ra
                elif N is not None:v&=(M@N)>-.2
                g|=v
            if not g.any():continue
            col=np.array(colorsys.hsv_to_rgb((m*.381)%1,.85,1))*255;G=np.repeat(np.repeat(g,2,0),2,1);a[G]=a[G]*.45+col*.55;y,xx=np.where(g);i=np.argmin((y-np.median(y))**2+(xx-np.median(xx))**2);lab.append((xx[i]*2,y[i]*2,m+1))
        im=Image.fromarray(a.clip(0,255).astype('u1'));D=ImageDraw.Draw(im)
        for x,y,m in lab:D.rectangle([x-1,y-7,x+8*len(str(m))+1,y+7],fill=(0,0,0));D.text((x,y-6),str(m),fill='white',font=F)
        D.text((4,2),n+' '+w,fill='white',font=F);I.append(im)
    return I
def _c(a):return controle(*a)[0]
if __name__=='__main__':
    L=lat();D=lire();f=sys.argv[1];J=[]
    for a in sys.argv[2:]:
        n,w=a.split(':');k=n[:-3] if n[-3:] in('_dx','_sn') else n;R=compile_(n,D[k],L)
        print(n,' '.join(f"{i+1}={x['fr']}[{x['la']}]({len(x['p'])})" for i,x in enumerate(R)));J+=[(n,R,[v]) for v in w.split(',')]
    from multiprocessing import get_context
    with get_context('fork').Pool(4) as p:I=p.map(_c,J,1)
    col=min(4,len(I));T=420;W=Image.new('RGB',(col*T,-(-len(I)//col)*T));[W.paste(i,(k%col*T,k//col*T)) for k,i in enumerate(I)];W.save(f)
