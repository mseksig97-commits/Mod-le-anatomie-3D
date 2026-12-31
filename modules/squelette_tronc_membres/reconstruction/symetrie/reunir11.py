"""Réunit les GLB des modules en un seul fichier. reunir11.py <dossier modules> <sortie sans extension> <base|tout>"""
import bpy,sys
R,S,k=sys.argv[1:4];OS=['crane','thorax_squelette','squelette_tronc_membres','ligaments','disques_menisques','larynx','capsules_labrums','capsules_petites_articulations'];MU=['muscles_tronc','muscles_membre_superieur','muscles_tronc_epaule','muscles_membre_inferieur','muscles_tete_cou']
bpy.ops.wm.read_factory_settings(use_empty=True)
for m in OS+(MU if k=='tout' else []):bpy.ops.import_scene.gltf(filepath=f'{R}/{m}/modele/{m}.glb')
bpy.ops.export_scene.gltf(filepath=S+'.glb',export_format='GLB',export_extras=True,export_copyright='Courtesy of the U.S. National Library of Medicine ; Dents ajoutées : STS-Tooth, Wang et al. 2025, doi:10.5281/zenodo.10597292, CC BY 4.0, modifiées')
if k=='base':bpy.ops.wm.save_as_mainfile(filepath=S+'.blend',compress=True)
print('OK',k,len([o for o in bpy.data.objects if o.type=='MESH']))
