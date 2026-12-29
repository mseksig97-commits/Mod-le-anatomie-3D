"""Étape 4 : assemble la scène Blender et exporte le modèle.

Usage : python exporter.py <dossier de travail> <structures.json> <dossier de sortie>
Demande le module bpy. Produit un .blend détaillé (mm, LPS), les exports détaillés
OBJ, FBX, STL (un fichier par pièce) et USD, et un GLB allégé.
"""
import json
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

ALLEGEMENT = 0.3
COULEURS = {"vertebra": (.78, .70, .55), "costa": (.86, .79, .65), "cartilago": (.45, .66, .78),
            "manubrium": (.85, .62, .45), "corpus": (.80, .52, .38), "processus": (.70, .42, .34)}

NLM = "Courtesy of the U.S. National Library of Medicine"
MENTIONS = {"sts_tooth": "Dents ajoutées : STS-Tooth, Wang et al. 2025, doi:10.5281/zenodo.10597292, CC BY 4.0, modifiées"}


def objet(nom, v, t, comble):
    m = bpy.data.meshes.new(nom)
    m.from_pydata(v.tolist(), [], t.tolist())
    m.polygons.foreach_set("use_smooth", np.ones(len(t), bool))
    m.materials.append(bpy.data.materials.get(nom) or bpy.data.materials[nom.split("_")[0]])
    # Traçabilité : sommets issus du comblement et du lissage local, visibles dans Blender.
    m.attributes.new("zone_comblee", "BOOLEAN", "POINT").data.foreach_set("value", comble)
    m.update()
    o = bpy.data.objects.new(nom, m)
    bpy.context.scene.collection.objects.link(o)
    return o


def sommets(m):
    a = np.empty(len(m.vertices) * 3, np.float32)
    m.vertices.foreach_get("co", a)
    return a.reshape(-1, 3)


def ecart(m, reference):
    """Distance des sommets et centres de faces de m à la surface de référence."""
    centres = np.empty(len(m.polygons) * 3, np.float32)
    m.polygons.foreach_get("center", centres)
    p = np.concatenate([sommets(m), centres.reshape(-1, 3)])[::7]
    return np.array([reference.find_nearest(Vector(q))[3] for q in p])


def main(travail, structures, sortie, nom="thorax_squelette", couleurs=COULEURS):
    travail, sortie = Path(travail), Path(sortie)
    sortie.mkdir(parents=True, exist_ok=True)
    arbre = {s["id"]: s for s in json.loads(Path(structures).read_text(encoding="utf-8"))}
    mz = np.load(travail / "maillages.npz")
    noms = sorted({k.split("/")[0] for k in mz.files})
    assert set(noms) <= set(arbre), set(noms) - set(arbre)

    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.unit_settings.system = "METRIC"
    scene.unit_settings.scale_length = 0.001
    scene.unit_settings.length_unit = "MILLIMETERS"
    for n, c in couleurs.items():
        mat = bpy.data.materials.new(n)
        mat.diffuse_color = (*c, 1)
        noeud = mat.node_tree.nodes["Principled BSDF"]
        noeud.inputs["Base Color"].default_value = (*c, 1)
        noeud.inputs["Roughness"].default_value = .6

    objets = {}
    for n in noms:
        t = mz[f"{n}/t"]
        a, b, c = (mz[f"{n}/v"][t[:, i]].astype(float) for i in range(3))
        if np.einsum("ij,ij->i", a, np.cross(b, c)).sum() < 0:
            t = t[:, ::-1]              # normales vers l'extérieur
        objets[n] = objet(n, mz[f"{n}/v"], t, mz[f"{n}/comble"])
    for i, s in arbre.items():
        if s.get("groupe"):
            objets[i] = bpy.data.objects.new(i, None)
            scene.collection.objects.link(objets[i])
    for i, o in objets.items():
        s = arbre[i]
        if s["parent"]:
            o.parent = objets[s["parent"]]
        o["terme_latin"], o["terme_francais"] = s["terme_latin"], s["terme_francais"]
        o["ta2_id"], o["validation"] = str(s["ta2_id"]), s.get("validation", "")
        o["mention"] = MENTIONS.get(s.get("geometrie", {}).get("source"), NLM)

    base = str(sortie / nom)
    bpy.context.preferences.filepaths.save_version = 0
    bpy.ops.wm.save_as_mainfile(filepath=base + ".blend", compress=True)
    bpy.ops.wm.obj_export(filepath=base + ".obj", forward_axis="Y", up_axis="Z", export_materials=True)
    bpy.ops.export_scene.fbx(filepath=base + ".fbx", use_custom_props=True)
    bpy.ops.wm.usd_export(filepath=base + ".usdc", convert_scene_units="MILLIMETERS")
    (sortie / "stl").mkdir(exist_ok=True)
    for n in noms:
        bpy.ops.object.select_all(action="DESELECT")
        objets[n].select_set(True)
        bpy.ops.wm.stl_export(filepath=str(sortie / "stl" / f"{n}.stl"), export_selected_objects=True)

    ecarts = {}
    for n in noms:
        o = objets[n]
        reference = BVHTree.FromPolygons(sommets(o.data).tolist(), [p.vertices[:] for p in o.data.polygons])
        mod = o.modifiers.new("allegement", "DECIMATE")
        mod.ratio = ALLEGEMENT
        m = bpy.data.meshes.new_from_object(o.evaluated_get(bpy.context.evaluated_depsgraph_get()))
        o.modifiers.remove(mod)
        d = ecart(m, reference)
        ecarts[n] = {"triangles": len(m.polygons), "p95_mm": round(float(np.percentile(d, 95)), 3),
                     "max_mm": round(float(d.max()), 3)}
        m.transform(__import__("mathutils").Matrix.Scale(0.001, 4))
        o.data = m
    bpy.ops.export_scene.gltf(filepath=base + ".glb", export_format="GLB", export_extras=True,
                              export_copyright=NLM + "".join(
                                  " ; " + m for k, m in MENTIONS.items()
                                  if any(s.get("geometrie", {}).get("source") == k for s in arbre.values())))
    (sortie / "allegement.json").write_text(json.dumps(ecarts, indent=1) + "\n")
    print("ecart p95 le plus grand", max(e["p95_mm"] for e in ecarts.values()),
          "max", max(e["max_mm"] for e in ecarts.values()),
          "triangles", sum(e["triangles"] for e in ecarts.values()))


if __name__ == "__main__":
    main(*sys.argv[1:4])
