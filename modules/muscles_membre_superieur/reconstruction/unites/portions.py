"""Portions et chefs des muscles qui restent d'une seule pièce : chaque point reçoit la portion de sa fibre, d'après l'os où cette fibre s'attache. Aucune cloison n'est ajoutée.
Usage : portions.py <corps.npz> <reliefs.json> <sortie.npz>"""
import sys,re,json,numpy as np
from scipy.spatial import cKDTree as K
from scipy.sparse import coo_matrix
OS=np.load('/tmp/ep/lisse.npz')
B=lambda n:OS[n+'/v'].astype(float)
def relief(RE,os_,fr):
    for x in RE[os_]:
        if x['fr']==fr:return np.array(x['p']).reshape(-1,4)[:,:3]
    raise KeyError(fr)
# muscle : liste de (n° TA2, latin, français, attache décisive en clair, règle)
def table(RE,c):
    s='_'+c;sc='scapula'+s;
    ac=relief(RE,sc,'Acromion');ep=relief(RE,sc,'Épine de la scapula');bs=B(sc);da,de=K(ac).query(bs)[0],K(ep).query(bs)[0];ACR=bs[(da<de)&(da<25)];EPI=bs[(de<=da)&(de<20)]
    ste=np.concatenate([OS[k].astype(float) for k in OS.files if k.endswith('/v') and k[:-2] not in('clavicula_dx','clavicula_sn') and any(x in k for x in('manubrium','corpus_sterni','processus_xiph','cartilago_cost'))])
    cl=B('clavicula'+s)
    T={'deltoideus':[(2453,'Pars clavicularis','Partie claviculaire','clavicule',cl),(2454,'Pars acromialis','Partie acromiale','acromion',ACR),(2455,'Pars spinalis scapularis','Partie spinale','épine de la scapula',EPI)],
     'trapezius':[(2227,'Pars descendens','Partie descendante','clavicule',cl),(2228,'Pars transversa','Partie transverse','processus épineux de C7 à T3',ept(['cervicalis_7','thoracica_1','thoracica_2','thoracica_3'])),(2229,'Pars ascendens','Partie ascendante','processus épineux de T4 à T12',ept(['thoracica_%d'%i for i in range(4,13)]))],
     'pectoralis_major':[(2302,'Pars clavicularis','Partie claviculaire','clavicule',cl),(2303,'Pars sternocostalis','Partie sternocostale','sternum et cartilages costaux',ste)],
     'sternocleidomastoideus':[(2157,'Caput sternale','Chef sternal','manubrium du sternum',ste),(2158,'Caput claviculare','Chef claviculaire','clavicule',cl)]}
    return T
def ept(L):
    R=[]
    for i in L:
        k=[x for x in OS.files if x.endswith('/v') and x.startswith('vertebra_') and re.fullmatch('vertebra_'+i.split('_')[0]+'_0?'+i.split('_')[1]+'/v',x)][0];v=OS[k].astype(float);R.append(v[v[:,1]>v[:,1].max()-14])
    return np.concatenate(R)
def pennes(v,p,l,k=1,bandes=4,angle=20.):
    """partie acromiale du deltoïde : fibres obliques entre quatre bandes tendineuses (Lorne 2001). Places égales et angle choisis, faute de mesure. Ne change que la coordonnée des stries."""
    m=l==k;q=p[m];c=q.mean(0);w,V=np.linalg.eigh(np.cov((q-c).T));e=V[:,2];s=(q-c)@e;lo,hi=np.percentile(s,[1,99]);b=(hi-lo)/bandes;x=np.abs(((s-lo)/b)%1-.5)*b
    d=v[m]-q;a=np.linalg.norm(d,axis=1)*np.sign(-d[:,2]);r=p.copy();r[m]=q+e*((x-a*np.tan(np.radians(angle)))-s)[:,None]
    h,i=K(v).query(v,k=60);w=np.exp(-(h/6.)**2/2);w/=w.sum(1,keepdims=True)      # moyenne locale (6 mm) : pas de stries brisées
    for _ in range(2):r=np.einsum('ij,ijk->ik',w,r[i])
    return r
def etiqueter(v,t,p,G,d0=5.):
    D=np.stack([K(g).query(v)[0] for g in G],1);m=D.min(1);l=D.argmin(1);s=m<d0
    for k in range(len(G)):                                              # attache par un tendon étroit : au moins 40 points
        if (s&(l==k)).sum()<40:i=np.argsort(D[:,k])[:40];s[i]=True;l[i]=k
    d,i=K(p[s]).query(p,k=min(25,s.sum()));w=1/(d+1.);S=np.stack([(w*(l[s][i]==k)).sum(1) for k in range(len(G))],1);S/=S.sum(1,keepdims=True);S[s]=np.eye(len(G))[l[s]]
    n=len(v);e=np.concatenate([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);A=coo_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(n,n)).tocsr();A.data[:]=1;g=1/np.maximum(np.asarray(A.sum(1)).ravel(),1)
    for _ in range(25):S=.5*S+.5*(A@S)*g[:,None]
    from scipy.sparse.csgraph import connected_components
    L=S.argmax(1)
    for _ in range(3):                                                   # petits îlots : rendus à la portion qui les entoure
        e=A.tocoo();m=L[e.row]==L[e.col];c,j=connected_components(coo_matrix((np.ones(m.sum()),(e.row[m],e.col[m])),shape=(n,n)),False);b=np.bincount(j)
        for i in np.where(b<.03*n)[0]:
            y=L[e.col[(j[e.row]==i)&~m]]
            if len(y):L[j==i]=np.bincount(y).argmax()
    return L.astype('u1'),s.sum()
if __name__=='__main__':
    C=np.load(sys.argv[1]);RE=json.load(open(sys.argv[2]));R={}
    for c in('dx','sn'):
        for n,P in table(RE,c).items():
            k=f'musculus_{n}_{c}';v,t,p=C[k+'/v'].astype(float),C[k+'/t'],C[k+'/p'].astype(float);l,g=etiqueter(v,t,p,[x[4] for x in P]);R[k]=l
            q=v[t];w=np.einsum('ij,ij->i',q[:,0]-v.mean(0),np.cross(q[:,1]-v.mean(0),q[:,2]-v.mean(0)))/6000;print(k,g,[(x[2],round(float((l==j).mean()*100))) for j,x in enumerate(P)])
    np.savez_compressed(sys.argv[3],**R)
