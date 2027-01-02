import sys,numpy as np,open3d as o3d
from PIL import Image
from champ import scene
O=np.load('/tmp/ep/lisse.npz')
def im(L,c,ax,w,up,n=420):
    ax=np.array(ax,float);ax/=np.linalg.norm(ax);s=scene([(v,t) for v,t in L]);u=np.cross(up,ax).astype(float);u/=np.linalg.norm(u);g=np.linspace(-w,w,n);Y,X=np.meshgrid(-g,g,indexing='ij');o=np.asarray(c)-ax*300.+X[...,None]*u+Y[...,None]*np.asarray(up,float)
    r=s.cast_rays(o3d.core.Tensor(np.concatenate([o,np.broadcast_to(ax,o.shape)],-1).astype('f4')));N=r['primitive_normals'].numpy();g=r['geometry_ids'].numpy();h=np.isfinite(r['t_hit'].numpy());sh=np.abs(N@ax)*.75+.25
    return Image.fromarray(np.where(h[...,None],np.where(g[...,None]==0,[200,60,60],[225,215,190])*sh[...,None],20).astype('u1'))
def os_(c,w):return [(O[b],O[b[:-1]+'t']) for b in O.files if b.endswith('/v') and (O[b].min(0)<np.array(c)+w).all() and (O[b].max(0)>np.array(c)-w).all()]
def planche(srcs,vues,out):
    S=[np.load(s) for s in srcs];R=Image.new('RGB',(420*len(vues),420*len(S)))
    for i,(n,c,ax,w,up) in enumerate(vues):
        B=os_(c,w)
        for j,s in enumerate(S):
            if n+'/v' in s.files:R.paste(im([(s[n+'/v'],s[n+'/t'])]+B,c,ax,w,up),(i*420,j*420))
    R.save(out)
m='musculus_'
if __name__=='__main__':planche(['epais.npz','rest.npz'],[(m+'flexor_digitorum_brevis_dx',(-48,-20,-1750),(0,0,1),65,(0,1,0)),(m+'flexor_digitorum_brevis_sn',(35,-35,-1740),(0,0,1),65,(0,1,0)),(m+'extensor_hallucis_longus_dx',(-84,40,-1480),(0,1,0),70,(0,0,1)),(m+'biceps_brachii_sn',(150,-10,-300),(0,1,0),75,(0,0,1)),(m+'abductor_pollicis_longus_et_extensor_pollicis_brevis_sn',(115,-105,-749),(0,1,0),50,(0,0,1)),(m+'splenius_capitis_et_cervicis_dx',(-40,20,-240),(.6,-.8,0),90,(0,0,1))],'cmp.png')
