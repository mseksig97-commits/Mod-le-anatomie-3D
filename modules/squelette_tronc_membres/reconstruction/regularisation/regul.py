"""Os harmonisés : petites cavités comblées, petites excroissances retirées, grain adouci. Lames minces et foramens gardés.
regul.py <entrée.npz> <sortie.npz> [os,os]"""
import sys;sys.path[:0]=['/tmp/mu','/tmp/ct'];import numpy as np,json,time
from scipy.ndimage import gaussian_filter,distance_transform_edt as edt,label,binary_dilation,maximum_filter
from skimage.measure import marching_cubes
import open3d as o3d
from champ import scene,champ
PEAU=('os_frontale','os_parietale','os_occipitale','os_temporale','os_zygom','os_sphen','os_ethm','maxilla','mandib','pars_alv','processus_alv','os_nasale','os_lacr','vomer','os_palat','dens_','cartilago')
def rayon(n,dim):
    """rayon des défauts visés (mm), adoucissement (mm)"""
    if 'vertebra' in n or n in('os_sacrum','os_coccygis'):return 1.6,1.6,.7
    if dim<16:return 1.4,1.1,.5
    if dim<45:return 3.,2.2,.8
    if n.startswith(('costa','clavicula','corpus','manub','proc')):return 2.5,1.8,1.
    if n.startswith('scapula'):return 2.2,1.6,.8
    return 3.,2.2,1.1
def traite(a):
    import os,pickle
    f=f'/tmp/ct/cache/{a[0]}.pkl'
    if os.path.exists(f):return pickle.load(open(f,'rb'))
    x=calcule(a);pickle.dump(x,open(f+'~','wb'));os.replace(f+'~',f);return x
def calcule(a):
    n,v,t,voisins,trous=a;v=v.astype(float);dim=np.ptp(v,axis=0).max();rc,ro,s=rayon(n,dim);h=float(np.clip(dim/260,.3,.75));h=max(h,(np.prod(np.ptp(v,axis=0)+2*rc+4)/6e6)**(1/3));m=int(np.ceil((rc+2)/h));lo=v.min(0)-m*h;N=np.ceil(np.ptp(v,axis=0)/h).astype(int)+2*m+1
    d=-champ(scene([(v,t)]),lo,N,h,b=6.);V0=(np.clip(.5-d/h,0,1)).sum()*h**3
    def ferme(z,r):return r-edt(z<=r,sampling=h)+h/2
    def ouvre(z,r):return edt(z>=-r,sampling=h)-r-h/2
    f=ferme(d,rc)
    # comblement : seulement les creux, pas les foramens nommés, pas l'interligne
    cr=(f<-.0)&(d>.15);P=np.zeros(d.shape,bool)
    for x,y,z_,r in trous:
        i=np.round((np.array([x,y,z_])-lo)/h).astype(int);q=int(np.ceil(r/h));sl=tuple(slice(max(0,a-q),a+q+1) for a in i);P[sl]=1
    z=np.where(P,d,np.minimum(d,f+.15))
    if voisins:
        dv=-champ(scene(voisins),lo,N,h,b=6.);z=np.where(z<d-.02,np.maximum(z,np.minimum(d,99)*0+np.minimum(.35-dv,6)),z);z=np.minimum(z,d)
    # retrait : ce que la boule de rayon ro n'atteint pas, si c'est petit
    g=ouvre(z,ro);ex=(z<0)&(g>.35);L,k=label(ex);nb=0
    if k:
        c=np.bincount(L.ravel())*h**3;pet=c<14*ro**3;pet[0]=False;M=binary_dilation(pet[L],iterations=2);z=np.where(M,np.maximum(z,g),z);nb=int((pet&(c>1.)).sum())
        f2=ferme(z,5. if n.startswith('humerus') else 2.6);z=np.where((f2<.4)&(d<0),np.minimum(z,np.maximum(d,f2-.4)),z)          # une lame mince n'est jamais percée
        if n.startswith('humerus'):              # fond de la fosse de l'olécrâne : lame continue
            R=json.load(open('/tmp/web/p/reliefs.json'))[n];c0=np.mean([np.array(x['p'],float).reshape(-1,4)[:,:3].mean(0) for x in R if x['la'] in('Fossa olecrani','Fossa coronoidea')],0);a_=np.indices(d.shape)[:,:,0,:];X_=a_[0]*h+lo[0]-c0[0];Z_=a_[2]*h+lo[2]-c0[2];ns=(z<0).sum(1);pr=X_**2+Z_**2<144;ycol=np.arange(d.shape[1])*h+lo[1];mi=np.where(ns>0,((z<0)*ycol[None,:,None]).sum(1)/np.maximum(ns,1),0);tr=pr&(ns*h<3.2);bo=(binary_dilation(tr,iterations=int(3/h))&(ns*h>=1)).astype(float);G_=lambda q:gaussian_filter(q,4/h);yp=G_(mi*bo)/np.maximum(G_(bo),1e-6);tr=binary_dilation(tr,iterations=int(2/h));z=np.where(tr[:,None,:],np.minimum(z,np.abs(ycol[None,:,None]-yp[:,None,:])-1.6),z);lame=tr[:,None,:]&(z<.5);print('trou',int(tr.sum()));print('fosse',c0.round())
        gros=(~pet)[L]&ex
        if n.startswith('humerus'):gros=gros|lame
    else:gros=np.zeros(d.shape,bool)
    # adoucissement, sauf sur les lames minces
    w=gaussian_filter((binary_dilation(gros,iterations=int(2/h))).astype('f4'),1/h);zs=gaussian_filter(z,s/h);z=zs*(1-w)+gaussian_filter(z,.35/h)*w
    a_,b_=-.6,.6
    for _ in range(12):                                             # volume du solide comblé conservé
        c=(a_+b_)/2;V=(np.clip(.5-(z-c)/h,0,1)).sum()*h**3
        if V<V0:a_=c
        else:b_=c
    c=float(np.clip(c,-.15,.15));vv,tt,_,_=marching_cubes(z-c,0.);vv=vv*h+lo
    q=o3d.geometry.TriangleMesh(o3d.utility.Vector3dVector(vv),o3d.utility.Vector3iVector(tt[:,::-1].astype(np.int32)));l,cc,_=q.cluster_connected_triangles();l,cc=np.asarray(l),np.asarray(cc)
    if len(cc)>1:q.remove_triangles_by_mask(cc[l]<cc.max()*.2);q.remove_unreferenced_vertices()
    q=q.filter_smooth_taubin(220 if n.startswith('scapula') else 110 if n.startswith('os_coxae') else 45,.5,-.52).simplify_quadric_decimation(max(1500,len(t)));vv,tt=np.asarray(q.vertices),np.asarray(q.triangles)
    if np.einsum('ij,ij->i',vv[tt[:,0]],np.cross(vv[tt[:,1]],vv[tt[:,2]])).sum()<0:tt=tt[:,::-1]
    return n,vv,tt,dict(cavites=int((np.bincount(label(cr&~P&(z<-.1))[0].ravel())[1:]*h**3>1.).sum()),excroissances=nb,volume=round(np.einsum('ij,ij->i',vv[tt[:,0]],np.cross(vv[tt[:,1]],vv[tt[:,2]])).sum()/6/V0-1,4))
if __name__=='__main__':
    o=np.load(sys.argv[1]);R=json.load(open('/tmp/web/p/reliefs.json'));T=[k[:-2] for k in o.files if k.endswith('/v')];B={k:(o[k+'/v'].min(0),o[k+'/v'].max(0)) for k in T}
    qui=[k for k in T if not k.endswith('_sn') and not k.startswith(PEAU)]
    if len(sys.argv)>3:qui=sys.argv[3].split(',')
    import re;job=[]
    for k in qui:
        lo,hi=B[k];vo=[(o[j+'/v'],o[j+'/t']) for j in T if j!=k and (B[j][0]<hi+4).all() and (B[j][1]>lo-4).all()]
        tr=[]
        for x in R.get(k,[]):
            if re.search(r'foram|canal|hiat|fissur|incisura scapulae|fovea',json.dumps(x,ensure_ascii=False),re.I) and 'p' in x:
                for p in np.array(x['p'],float).reshape(-1,4):tr.append((*p[:3],min(p[3],9.) if p[3]>0 else 4.))
        job.append((k,o[k+'/v'],o[k+'/t'],vo,tr))
    job.sort(key=lambda a:-len(a[1]));from multiprocessing import get_context;S={};J={}
    with get_context('spawn').Pool(4) as p:
        for n,v,t,i in p.imap_unordered(traite,job):S[n+'/v'],S[n+'/t']=v,t;J[n]=i;print(n,i,flush=True)
    M=np.array([-1.,1,1])
    for k in list(J):
        if k.endswith('_dx'):S[k[:-2]+'sn/v']=S[k+'/v']*M;S[k[:-2]+'sn/t']=S[k+'/t'][:,::-1]
    np.savez(sys.argv[2],**{**{k:o[k] for k in o.files if k not in S},**S});json.dump(J,open(sys.argv[2][:-4]+'.json','w'),indent=1)
