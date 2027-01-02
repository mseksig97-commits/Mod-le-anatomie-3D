"""GLB allégés pour téléphone, un par famille. glb_leger.py <modele.blend> <dossier>"""
import bpy,sys,numpy as np,fast_simplification as fs
bpy.ops.wm.open_mainfile(filepath=sys.argv[1]);D=sys.argv[2]
fam=lambda c:'os' if c[0]=='1' else 'muscles-tronc-tete' if c[0]=='4' and ('tronc' in c or 'epaule' in c or 'tete' in c) else 'muscles-membres' if c[0]=='4' else 'ligaments-et-disques'
B={'os':110,'muscles-tronc-tete':90,'muscles-membres':70,'ligaments-et-disques':30};G={}
for c in list(bpy.data.collections):
    for o in list(c.objects):
        m=o.data;n=len(m.vertices);v=np.empty(n*3,'f4');m.vertices.foreach_get('co',v);v=v.reshape(-1,3);m.calc_loop_triangles();t=np.empty(len(m.loop_triangles)*3,'i4');m.loop_triangles.foreach_get('vertices',t);t=t.reshape(-1,3)
        a=np.linalg.norm(np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]),axis=1).sum()/2*1e6;f=fam(c.name);cible=int(max(600 if f!='ligaments-et-disques' else 350,B[f]*a**.4*.9));cible=max(cible,int(len(t)*(.12 if f!='ligaments-et-disques' else .4)))
        if cible<len(t)*.95:
            q,k=fs.simplify(v*1000,t,target_count=cible,agg=5);mat=list(m.materials);N=bpy.data.meshes.new(m.name);N.from_pydata((q/1000).tolist(),[],k.tolist());[N.materials.append(x) for x in mat];N.validate();N.shade_smooth();o.data=N
        G.setdefault(f,[]).append(o)
for f,L in G.items():
    bpy.ops.object.select_all(action='DESELECT');[o.select_set(True) for o in L];bpy.ops.export_scene.gltf(filepath=f'{D}/modele-leger-{f}.glb',export_format='GLB',use_selection=True,export_extras=True,export_normals=False,export_texcoords=False,export_copyright='Courtesy of the U.S. National Library of Medicine ; Dents ajoutées : STS-Tooth, Wang et al. 2025, doi:10.5281/zenodo.10597292, CC BY 4.0, modifiées');print(f,len(L),sum(len(o.data.polygons) for o in L))
