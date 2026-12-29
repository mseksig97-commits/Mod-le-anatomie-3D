"""Maillage de chaque dent : couronne au seuil de l'émail, racine sur le masque lissé.

Lit et écrit dans le dossier de travail donné par la variable TRAVAIL (par défaut le dossier courant).
"""
import os
B = os.environ.get("TRAVAIL", ".")
import numpy as np
from scipy import ndimage as nd
import scipy.sparse as sp
from skimage.measure import marching_cubes
from skimage.segmentation import watershed
from concurrent.futures import ProcessPoolExecutor
L=np.load(B+'/inst.npz')['L'].astype('i4');SP=np.array([.3125,.3125,.25]);P=.2
I=np.load(B+'/006.npz')['i'][110:440,90:350,95:300]/1000.
D=nd.distance_transform_edt(L==0,sampling=SP);G=nd.gaussian_filter(I,.6)
L2=watershed(-G,L,mask=(L>0)|((D<.7)&(G>.45)))      # attribution des voxels juste hors du masque
def lisse(v,k,n,a=.5,b=-.52):
    ed=np.concatenate([k[:,[0,1]],k[:,[1,2]],k[:,[2,0]]]);A=sp.coo_matrix((np.ones(len(ed)),(ed[:,0],ed[:,1])),(len(v),)*2).tocsr();A=((A+A.T)>0).astype(float);A=sp.diags(1/np.asarray(A.sum(1)).ravel())@A
    for i in range(n):v=v+a*(A@v-v);v=v+b*(A@v-v)
    return v
def f(t):
    m=L==t;b=nd.find_objects((L2==t).astype('u1'))[0];s=tuple(slice(max(0,x.start-8),x.stop+8) for x in b);o=np.array([x.start for x in s])
    m=np.pad(m[s].astype('f4'),4);i=np.pad(I[s],4,mode='edge');l2=np.pad(L2[s],4);o=o-4
    haut=t<30;p=np.argwhere(m>0)[:,2]*.25;z=np.arange(m.shape[2])*.25
    bord=p.min() if haut else p.max();h=(z-bord) if haut else (bord-z)          # distance au bord occlusal
    hc=8.5 if t%10<4 else 6.5
    w=np.clip((hc-h)/1.5,0,1)[None,None]
    gr=nd.gaussian_filter(m,np.array([.45,.45,.7])/SP);V=m.sum();lv=np.sort(gr.ravel())[::-1][int(V)];r=gr-lv
    own=l2==t;aut=(l2>0)&~own
    ic=nd.gaussian_filter(i,.75);c=np.clip((ic-.47)/.2,-1,1)*.5
    da=nd.distance_transform_edt(~own,sampling=SP)-nd.distance_transform_edt(~aut,sampling=SP) if aut.any() else -np.ones(m.shape)*9
    c=np.minimum(c,np.clip(-da/.6,-.5,.5)); c=np.where(nd.distance_transform_edt(~own,sampling=SP)>.8,-.5,c)
    # chambre pulpaire et dentine sombre : comblees si le contour de la couche sus-jacente les enferme
    # email : premiere surface rencontree depuis la face occlusale ; tout ce qui est dessous, dans le masque, est plein
    s0=(c>0)&nd.binary_dilation(m>0,iterations=2);s=s0 if haut else s0[:,:,::-1]
    H=np.where(s.any(2),s.argmax(2),999).astype(float);H=np.minimum(H,nd.grey_opening(H,size=(7,7)))   # puits etroits limites
    q=np.arange(s.shape[2])[None,None]>=H[:,:,None]+2;q=q if haut else q[:,:,::-1];c=np.where(q&(m>0),.5,c)
    g=nd.gaussian_filter(w*c+(1-w)*np.clip(r,-.5,.5),.45);g=nd.zoom(g,SP/P,order=1)
    g=np.where(nd.binary_fill_holes(g>0)&(g<=0),.05,g)
    l,n=nd.label(g>0);q=np.bincount(l.ravel());q[0]=0;g=np.where((l==q.argmax())|(g<=0),g,-.01)
    v,k,_,_=marching_cubes(g,0);rr=(np.array(g.shape)-1)/(np.array(m.shape)-1);v=v/rr*SP+o*SP
    a=v[k];vol=np.einsum('ij,ij',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6 if 0 else np.einsum('ij,ij->',a[:,0],np.cross(a[:,1],a[:,2]))/6
    if vol<0:k=k[:,::-1]
    v=lisse(v,k,25);zz=v[:,2]-o[2]*.25;hv=(zz-bord) if haut else (bord-zz);u=lisse(v,k,60);w=np.clip((hv-hc)/2,0,1)[:,None];v=v*(1-w)+u*w
    return t,v,k,abs(vol),V*SP.prod()
if __name__=='__main__':
    o={}
    with ProcessPoolExecutor(4) as e:
        for t,v,k,a,b in e.map(f,[t for t in range(11,49) if t%10 in range(1,9)and(L==t).any()]):
            o[f'd{t}/v']=v;o[f'd{t}/t']=k;print(t,len(v),'%.0f/%.0f'%(a,b),end=' | ')
    np.savez(B+'/donneur2.npz',**o)
