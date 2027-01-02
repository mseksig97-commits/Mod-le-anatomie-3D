"""Remaille la tête fémorale et l'acétabulum de part et d'autre de l'interligne relevé par hanche.py"""
import sys;sys.path.insert(0,'/tmp/cp')
from hanche import *
def limites(c):
    z=np.load(f'/tmp/cp/ray_{c}.npz');A,rr,C,R=z['A'],z['rr'],z['C'],float(z['R']);G=nd.gaussian_filter(A,(1,1,1.2),mode=('nearest','wrap','nearest'))
    i0=np.searchsorted(rr,R+.2);i1=np.searchsorted(rr,R+8.5)
    # plaque acétabulaire : premier franchissement de la mi-hauteur au-delà du creux
    out=np.full(A.shape[:2],np.nan);rb=out.copy();rf=out.copy();dr=rr[1]-rr[0]
    for i in range(A.shape[0]):
        for j in range(A.shape[1]):
            p=G[i,j];q=p[i0:i1];
            # premier maximum franc après un creux
            m=np.minimum.accumulate(q);ex=q-m;k=np.where(ex>220)[0]
            if not len(k):continue
            k0=q[:k[0]+1].argmin();pic=q[k0:min(len(q),k0+18)].max()
            if pic<420:continue
            h=(q[k0]+pic)/2;a=k0+np.argmax(q[k0:]>h);f=(h-q[a-1])/(q[a]-q[a-1]) if a>0 else 0;out[i,j]=rr[i0]+(a-1+f)*dr;rb[i,j]=rr[i0+k0]
            t=p[:i0+k0+1];w=t[np.searchsorted(rr,R-2.5):];pt=w.max();b=max(q[k0],0);h=(pt+b)/2;l=np.where(t>h)[0]
            if len(l):rf[i,j]=rr[l[-1]]+(t[l[-1]]-h)/(t[l[-1]]-t[l[-1]+1])*dr if l[-1]+1<len(t) else rr[l[-1]]
    ok=~np.isnan(out)&~np.isnan(rf);ok&=nd.uniform_filter(ok.astype(float),5,mode=('nearest','wrap'))>.5;L,_=nd.label(ok);s=np.bincount(L[L>0]);ok=(L==s.argmax())
    def lis(x):
        x=np.where(ok,x,np.nan);y=np.concatenate([x[:,-20:],x,x[:,:20]],1);from scipy.ndimage import generic_filter
        y=generic_filter(y,np.nanmedian,size=5,mode='nearest');m=~np.isnan(y);a=nd.gaussian_filter(np.where(m,y,0),1.5)/nd.gaussian_filter(m.astype(float),1.5).clip(1e-3);return np.where(ok,a[:,20:-20],np.nan)
    return C,R,lis(out),lis(rf),ok
def adj(n,t):
    from scipy.sparse import coo_matrix,diags
    e=np.r_[t[:,:2],t[:,1:],t[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)).tocsr();A.data[:]=1;return diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def un(c):
    import warnings;warnings.simplefilter('ignore')
    C,R,ra,rf,ok=limites(c);s=1 if c=='dx' else -1;print(c,'directions avec plaque',ok.mean().round(2),'interligne median',np.nanmedian(ra-rf).round(2),'p5-p95',np.nanpercentile(ra-rf,[5,95]).round(2),'tete',np.nanmedian(rf-R).round(2));np.savez(f'/tmp/cp/lim_{c}.npz',ra=ra,rf=rf,ok=ok,C=C,R=R)
    o={};fem,cox='femur_'+c,'os_coxae_'+c;lo=C-42;n=np.ceil(np.full(3,84)/H).astype(int)+1;X=np.stack(np.meshgrid(*[lo[i]+H*np.arange(n[i]) for i in range(3)],indexing='ij'),-1)-C
    r=np.linalg.norm(X,axis=-1);T=np.arccos(np.clip(s*X[...,0]/r.clip(1e-6),-1,1));F=np.arctan2(X[...,2],X[...,1])%(2*np.pi)
    it=T*180/np.pi-.5;ip=F*180/np.pi;f=lambda a,d:nd.map_coordinates(np.where(ok,a,d),[it,ip],order=1,mode=('nearest','wrap') if 0 else 'grid-wrap')
    near=nd.map_coordinates(ok.astype(float),[it,ip],order=1,mode='nearest')>.5
    idx=nd.distance_transform_edt(~ok,return_distances=False,return_indices=True);e=lambda a:nd.map_coordinates(a[tuple(idx)],[it,ip],order=1,mode='nearest');RA,RF=e(ra),e(rf)
    from scipy.ndimage import grey_dilation as gd;okd=gd(ok.astype(float),size=(35,35),mode=('nearest'));tour=(nd.map_coordinates(okd,[it,ip],order=1,mode='nearest')>.5)&(abs(r-R)<7)
    B1=voxel(*os_(fem),lo,n,H);B2=voxel(*os_(cox),lo,n,H);U=nd.binary_closing(B1|B2,iterations=2)|B1|B2;z=near&(r<R+20)&(r>R-7)
    N1=np.where(z,U&(r<RF)|((r<RF)&(r>R-7)),B1&~(near&(r>=RF)&(r<R+20)));N2=np.where(near&(r<R+20),U&(r>RA),B2&(r>R+.6)|False)
    N2=N2&(r>R+.3)
    N1&=~(tour&(T<np.radians(85))&~((F>np.radians(215))&(F<np.radians(325)))&(r>R+.7))
    for nom,B0,N in((fem,B1,N1),(cox,B2,N2)):
        N=nd.binary_opening(N,iterations=1)|(N&B0&~near);N=nd.binary_fill_holes(N);L,_=nd.label(N);N=L==np.bincount(L[L>0]).argmax();v,t=os_(nom);print('  ',nom,'cm3 dans la boite %.2f -> %.2f'%(B0.sum()*H**3/1000,N.sum()*H**3/1000))
        # solide complet
        a=np.floor((v.min(0)-3-lo)/H).astype(int);b=np.ceil((v.max(0)+3-lo)/H).astype(int);lo2=lo+a*H;n2=b-a+1;V=voxel(v,t,lo2,n2,H)
        i=np.maximum(0,-a);j=np.minimum(n,b+1);sl=tuple(slice(max(0,-a[k]),min(n2[k],n[k]-a[k])) for k in range(3));sb=tuple(slice(sl[k].start+a[k],sl[k].stop+a[k]) for k in range(3))
        D=np.zeros(n2,bool);D[sl]=(nd.binary_opening(N!=B0)|tour)[sb];V[sl]=N[sb];L,_=nd.label(V);V=L==np.bincount(L[L>0]).argmax()
        sd=(nd.distance_transform_edt(V)-nd.distance_transform_edt(~V)).astype('f4');sd=nd.gaussian_filter(sd,1.1);q,w,_,_=marching_cubes(sd,0.);q=q*H+lo2;w=w.astype(int)
        p=q[w]
        if np.einsum('ij,ij->',p[:,0],np.cross(p[:,1],p[:,2]))<0:w=w[:,::-1]
        from scipy.sparse.csgraph import connected_components;from scipy.sparse import coo_matrix
        _,l=connected_components(coo_matrix((np.ones(len(w)*2),(np.r_[w[:,0],w[:,1]],np.r_[w[:,1],w[:,2]])),(len(q),)*2),False);g=l==np.bincount(l).argmax();m=np.cumsum(g)-1;w=m[w[g[w[:,0]]]];q=q[g]
        # hors de la zone modifiée : retour exact sur la surface d'origine
        E=nd.distance_transform_edt(~D,sampling=H);d=nd.map_coordinates(E,((q-lo2)/H).T,order=1);k=np.clip((d-1.5)/3,0,1)
        A=adj(len(q),w)
        for _ in range(25):q=q+.5*(A@q-q)*1;q=q-.52*(A@q-q)
        if nom==fem:
            y=(1-k)[:,None]
            for _ in range(60):q=q+y*.5*(A@q-q);q=q-y*.52*(A@q-q)
        Q,Nn,K=surf(nom);dd,i=K.query(q,k=6);pr=q-(np.einsum('ijk,ijk->ij',q[:,None]-Q[i],Nn[i])[...,None]*Nn[i]).mean(1);good=(dd[:,0]<1.);pr=np.where(good[:,None],pr,q);q=q+(k*good)[:,None]*(pr-q)
        for _ in range(4):q=q+.5*(A@q-q);q=q-.52*(A@q-q)
        o[nom]=(q.astype('f4'),w.astype('i4'));dd=surf(nom)[2].query(q)[0];print('     sommets',len(v),'->',len(q),'ecart hors zone p99 %.2f'%np.percentile(dd[k>.99],99),'max deplacement %.1f'%dd.max())
    return o
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(2) as e:R=list(e.map(un,('dx','sn')))
    M=dict(np.load('/tmp/ep/lisse.npz'))
    for o in R:
        for n,(v,t) in o.items():M[n+'/v'],M[n+'/t'],M[n+'/comble']=v,t,np.zeros(len(v),bool)
    np.savez('/tmp/cp/lisse_h.npz',**M)
