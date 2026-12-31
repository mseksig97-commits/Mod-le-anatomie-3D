"""Fichier Blender modifiable : une pièce par structure, rangée en collections, sommets soudés. modifiable.py <glb> <sortie.blend>"""
import bpy,sys,json,glob,bmesh
R='/home/user/Mod-le-anatomie-3D/modules/';D={}
for f in glob.glob(R+'*/structures.json'):
    m=f.split('/')[-2]
    for x in json.load(open(f)):D.setdefault(x['id'],(m,x.get('terme_francais'),x.get('terme_latin')))
G={'thorax_squelette':'1 Os - thorax','squelette_tronc_membres':'1 Os - tronc et membres','crane':'1 Os - crane et dents','muscles_tronc':'4 Muscles - tronc','muscles_tronc_epaule':'4 Muscles - epaule','muscles_membre_superieur':'4 Muscles - membre superieur','muscles_membre_inferieur':'4 Muscles - membre inferieur','muscles_tete_cou':'4 Muscles - tete et cou','ligaments':'2 Ligaments'}
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=sys.argv[1],merge_vertices=True)
S=bpy.context.scene;C={};sans=[];n=0
def col(nom):
    if nom not in C:C[nom]=bpy.data.collections.new(nom);S.collection.children.link(C[nom])
    return C[nom]
for o in [o for o in bpy.data.objects if o.type=='MESH']:
    i=o.name.split('.')[0];m=D.get(i)
    if not m:sans.append(o.name)
    M=o.matrix_world.copy();o.parent=None;o.matrix_world=M
    c=col(G.get(m[0],'3 '+m[0].replace('_',' ').capitalize()) if m else '5 Autres')
    for k in list(o.users_collection):k.objects.unlink(o)
    c.objects.link(o);n+=1
    if m:o['nom_francais']=m[1] or '';o['nom_latin']=m[2] or ''
for o in [o for o in bpy.data.objects if o.type!='MESH']:bpy.data.objects.remove(o)
bpy.ops.object.select_all(action='SELECT');bpy.context.view_layer.objects.active=next(o for o in bpy.data.objects)
bpy.ops.object.make_single_user(object=True,obdata=True);bpy.ops.object.transform_apply(location=True,rotation=True,scale=True)
bpy.ops.object.origin_set(type='ORIGIN_GEOMETRY',center='BOUNDS');bpy.ops.object.select_all(action='DESELECT')
S.unit_settings.system='METRIC';S.unit_settings.length_unit='MILLIMETERS'
ouv=0
for o in bpy.data.objects:
    b=bmesh.new();b.from_mesh(o.data);ouv+=any(e.is_boundary for e in b.edges);b.free()
print('pièces',n,'sans fiche',len(sans),sans[:8],'collections',{k:len(c.objects) for k,c in C.items()},'faces',sum(len(o.data.polygons) for o in bpy.data.objects),'pièces ouvertes',ouv,'taille',[round(max((o.matrix_world@o.data.vertices[0].co)[a] for o in bpy.data.objects)-min((o.matrix_world@o.data.vertices[0].co)[a] for o in bpy.data.objects),2) for a in range(3)])
bpy.ops.wm.save_as_mainfile(filepath=sys.argv[2],compress=True)
