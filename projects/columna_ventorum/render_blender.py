"""Physically based renders of the assembled Columna Ventorum.

    python parts.py --render-export
    "C:/Program Files/Blender Foundation/Blender 5.1/blender.exe" -b --python render_blender.py
    ... -b --python render_blender.py -- head foot      # only some views

Reads render/<material>.stl (assembly coordinates, mm) and writes render_<view>.png beside this file.
Cycles on CPU; each view takes one to three minutes.
"""
import math
import os
import sys

import bmesh
import bpy
from mathutils import Vector

HERE = os.path.dirname(os.path.abspath(__file__))
SAMPLES = 40
Z_BOT = -1.2192
Z_ROOF = 0.238

MATERIALS = {
    #          base colour            metal rough  transmission
    "alu":    ((0.62, 0.63, 0.65), 1.0, 0.38, 0.0),
    "petg":   ((0.012, 0.105, 0.17), 0.0, 0.30, 0.0),
    "steel":  ((0.55, 0.56, 0.58), 1.0, 0.28, 0.0),
    "string": ((0.03, 0.03, 0.035), 0.0, 0.25, 0.0),
    "line":   ((0.05, 0.05, 0.05), 0.0, 0.6, 0.0),
    "skin":   ((0.93, 0.89, 0.76), 0.0, 0.45, 0.25),
    "fin":    ((0.85, 0.93, 0.96), 0.0, 0.04, 0.92),
}

# name: (target, direction from target to camera, distance m, lens mm, width px, height px)
VIEWS = {
    "whole": ((0.0, 0.0, -0.40), (-0.62, 0.74, 0.16), 4.4, 85, 1000, 1900),
    "head": ((0.0, 0.0, 0.085), (-0.55, 0.78, 0.26), 1.15, 70, 1500, 1500),
    "bridge": ((-0.015, 0.060, 0.064), (-0.50, 0.84, 0.16), 0.52, 70, 1500, 1200),
    "foot": ((0.0, 0.0, Z_BOT + 0.20), (-0.55, 0.78, 0.30), 1.15, 70, 1500, 1500),
    "mouth": ((0.0, 0.0, Z_BOT + 0.02), (-0.30, 0.42, -0.86), 0.95, 60, 1400, 1400),
    "leeward": ((0.0, 0.0, -0.40), (0.80, -0.56, 0.20), 4.4, 85, 1000, 1900),
}


def material(name):
    col, metal, rough, trans = MATERIALS[name]
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*col, 1.0)
    b.inputs["Metallic"].default_value = metal
    b.inputs["Roughness"].default_value = rough
    for key in ("Transmission Weight", "Transmission"):
        if key in b.inputs:
            b.inputs[key].default_value = trans
            break
    if name == "petg" and "Coat Weight" in b.inputs:
        b.inputs["Coat Weight"].default_value = 0.25
    return m


def load(name):
    bpy.ops.wm.stl_import(filepath=os.path.join(HERE, "render", f"{name}.stl"), global_scale=0.001)
    ob = bpy.context.selected_objects[0]
    bm = bmesh.new()
    bm.from_mesh(ob.data)
    bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=1e-6)
    bm.to_mesh(ob.data)
    bm.free()
    ob.data.materials.append(material(name))
    bpy.context.view_layer.objects.active = ob
    try:
        bpy.ops.object.shade_auto_smooth(angle=math.radians(35))
    except Exception:
        for p in ob.data.polygons:
            p.use_smooth = False
    return ob


def world():
    w = bpy.data.worlds.new("sky")
    bpy.context.scene.world = w
    w.use_nodes = True
    nt = w.node_tree
    bg = nt.nodes["Background"]
    # a soft vertical gradient: pale at the horizon, bluer overhead
    tc = nt.nodes.new("ShaderNodeTexCoord")
    sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    ramp = nt.nodes.new("ShaderNodeValToRGB")
    mp = nt.nodes.new("ShaderNodeMapRange")
    mp.inputs["From Min"].default_value = -0.35
    mp.inputs["From Max"].default_value = 1.0
    ramp.color_ramp.elements[0].color = (0.62, 0.74, 0.86, 1)
    ramp.color_ramp.elements[1].color = (0.10, 0.27, 0.62, 1)
    nt.links.new(tc.outputs["Generated"], sep.inputs[0])
    nt.links.new(sep.outputs["Z"], mp.inputs["Value"])
    nt.links.new(mp.outputs["Result"], ramp.inputs["Fac"])
    nt.links.new(ramp.outputs["Color"], bg.inputs["Color"])
    bg.inputs["Strength"].default_value = 0.75
    sun = bpy.data.lights.new("sun", "SUN")
    sun.energy = 4.5
    sun.angle = math.radians(3)
    so = bpy.data.objects.new("sun", sun)
    bpy.context.scene.collection.objects.link(so)
    so.rotation_euler = (math.radians(52), 0.0, math.radians(-115))     # high, from the upwind-left


def camera(target, direction, dist, lens):
    cam = bpy.data.cameras.new("cam")
    cam.lens = lens
    cam.clip_start, cam.clip_end = 0.02, 50
    ob = bpy.data.objects.new("cam", cam)
    bpy.context.scene.collection.objects.link(ob)
    t = Vector(target)
    d = Vector(direction).normalized()
    ob.location = t + d * dist
    ob.rotation_euler = (t - ob.location).to_track_quat("-Z", "Y").to_euler()
    bpy.context.scene.camera = ob
    return ob


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    quick = "quick" in argv
    argv = [a for a in argv if a != "quick"]
    views = argv or ["whole", "head", "bridge", "foot", "mouth"]
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.render.engine = "CYCLES"
    sc.cycles.samples = SAMPLES
    sc.cycles.use_denoising = True
    sc.cycles.max_bounces = 8
    sc.cycles.use_adaptive_sampling = True
    sc.cycles.adaptive_threshold = 0.03
    sc.render.use_persistent_data = True
    sc.view_settings.exposure = -0.55
    for look in ("AgX - Medium High Contrast", "Medium High Contrast"):
        try:
            sc.view_settings.look = look
            break
        except TypeError:
            pass
    if quick:
        sc.cycles.samples = 8
    sc.render.image_settings.file_format = "PNG"
    for name in MATERIALS:
        load(name)
    world()
    for v in views:
        target, direction, dist, lens, w, h = VIEWS[v]
        cam = camera(target, direction, dist, lens)
        sc.render.resolution_x, sc.render.resolution_y, sc.render.resolution_percentage = w, h, (35 if quick else 100)
        sc.render.filepath = os.path.join(HERE, f"render_{v}{'_quick' if quick else ''}.png")
        bpy.ops.render.render(write_still=True)
        bpy.data.objects.remove(cam)
        print("wrote", sc.render.filepath)


main()
