import bpy,numpy as np,math,sys
from mathutils import Vector
Z={'os':np.load('/tmp/ep/lisse.npz'),'av':np.load('/tmp/ep/lisse-260.npz'),'lg':np.load('/tmp/m5/maillages.npz'),'dm':np.load('/tmp/m6/maillages.npz')}
C={'os':(.80,.70,.52),'av':(.80,.70,.52),'lg':(.72,.28,.05),'dm':(.12,.42,.55)}
def scene(nom,pieces,az,el,cadre=None,W=900,H=900):
    bpy.ops.wm.read_factory_settings(use_empty=True);S=bpy.context.scene;P=[]
    for src,n in pieces:
        z=Z[src];v=z[n+'/v'].astype(float)/100;t=z[n+'/t'];m=bpy.data.meshes.new(n);m.from_pydata(v.tolist(),[],t.tolist());a=v[t]
        if np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()<0:m.flip_normals()
        m.polygons.foreach_set('use_smooth',[True]*len(t));o=bpy.data.objects.new(n,m);S.collection.objects.link(o)
        k=bpy.data.materials.new(n);k.use_nodes=True;b=k.node_tree.nodes['Principled BSDF'];b.inputs['Base Color'].default_value=(*C[src],1);b.inputs['Roughness'].default_value=.55;m.materials.append(k);P.append(v)
    P=np.concatenate(P)if cadre is None else np.array(cadre)/100;c=(P.min(0)+P.max(0))/2;a,e=math.radians(az),math.radians(el)
    d=Vector((math.sin(a)*math.cos(e),-math.cos(a)*math.cos(e),math.sin(e)));q=d.to_track_quat('Z','Y');M=np.array(q.to_matrix());r=(P-c)@M;L=np.ptp(r,0)
    cam=bpy.data.cameras.new('c');cam.type='ORTHO';cam.ortho_scale=max(L[0],L[1])*1.06;cam.clip_end=1000;o=bpy.data.objects.new('c',cam);o.location=Vector(c)+d*50;o.rotation_mode='QUATERNION';o.rotation_quaternion=q;S.collection.objects.link(o);S.camera=o
    for off,en in(((-.6,.5),3.2),((.8,.1),1.2)):
        l=bpy.data.lights.new('s','SUN');l.energy=en;l.angle=.15;s=bpy.data.objects.new('s',l);s.rotation_mode='QUATERNION';s.rotation_quaternion=(d+Vector(M[:,0])*off[0]+Vector(M[:,1])*off[1]).to_track_quat('Z','Y');S.collection.objects.link(s)
    w=bpy.data.worlds.new('w');S.world=w;w.use_nodes=True;w.node_tree.nodes['Background'].inputs[0].default_value=(.035,.035,.045,1);w.node_tree.nodes['Background'].inputs[1].default_value=3
    S.render.engine='CYCLES';S.cycles.samples=24;S.cycles.use_denoising=False;S.render.resolution_x=W;S.render.resolution_y=H;S.view_settings.view_transform='Standard';S.render.filepath=f'/tmp/r/{nom}.png';bpy.ops.render.render(write_still=True)
V=lambda *k:[('os',n) for n in k];k=sys.argv[1]
D=[('dm',n[:-2]) for n in Z['dm'].files if n.startswith('discus') and n.endswith('/v')]
if k=='rachis':scene(k,V(*[f'vertebra_lumbalis_{i}' for i in range(1,7)],'os_sacrum')+[d for d in D if d[1].split('_')[2][0]=='l'],60,8)
if k=='genou':scene(k,V('tibia_dx','fibula_dx')+[('dm','meniscus_medialis_dx'),('dm','meniscus_lateralis_dx')],0,60,cadre=[[-112,-15,-1295],[-40,45,-1262]] )
if k=='genou2':
    lig=[('lg',n[:-2]) for n in Z['lg'].files if n.endswith('/v') and n.endswith('_dx/v') and any(x in n for x in('cruciatum','collaterale_fibulare','collaterale_tibiale'))]
    scene(k,V('tibia_dx','fibula_dx','femur_dx')+[('dm','meniscus_medialis_dx'),('dm','meniscus_lateralis_dx')]+lig,20,5,cadre=[[-112,-15,-1330],[-40,45,-1215]])
if k in('tibav','tibap'):scene(k,[('av' if k=='tibav' else 'os','tibia_sn')],0,0,cadre=[[20,0,-1370],[90,40,-1255]])
if k=='cou':scene(k,V(*[f'vertebra_cervicalis_{i}' for i in range(2,8)])+[d for d in D if d[1].split('_')[2][0]=='c'],50,5)
if k=='rachisd':scene(k,V(*[f'vertebra_lumbalis_{i}' for i in range(1,7)],'os_sacrum')+[d for d in D if d[1].split('_')[2][0]=='l'],130,5)
if k=='tho':scene(k,V(*[f'vertebra_thoracica_{i:02d}' for i in range(1,13)])+[d for d in D if d[1].split('_')[2][0]=='t'],60,5)
