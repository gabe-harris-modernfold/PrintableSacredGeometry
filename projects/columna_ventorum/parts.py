"""Printed parts for Columna Ventorum, sized for a 4 in OD x 1/8 in wall x 48 in aluminium tube.

    python parts.py            # writes stl/*.stl (print orientation) and parts_report.json
    python parts.py --preview  # also renders preview_*.png of the assembly
    python parts.py --render-export   # also writes render/*.stl for render_blender.py

Assembly coordinates, mm: z up, z = 0 at the tube's top rim, the wind blows toward +x (so "upwind" is
-x and the tail fin trails along +x).  The two flanks are +y and -y; every part is mirror-symmetric
about the xz plane.

This is the lean build (design_v4_lean.json): no roof, no turnbuckles, printed skins.

The stack, top to bottom:
  crown     closed end of the air column; the strings anchor in it; an M8 eye bolt hangs it
  lantern   printed chamber above the tube rim with a vesica skin window on each flank
  skin      0.5 mm printed sheet clamped over each window (drum film fits the same frame)
  skinframe clamps the skin to the lantern's flat pad
  bridge    one per flank; stands on the skin and carries that flank's three strings
  finclip   two split collars that grip the tail fin and the tube
  saddle    split collar with wings; the strings' speaking length ends in its holes
  boot      hooks under the tube's bottom rim; each string ties to a long M5 eye bolt through it,
            and the nut under the boot is the tuner
String tension (about 0.6 kN in all) squeezes crown, lantern, tube and boot together, so nothing is
drilled and nothing relies on glue.  A safety cord runs down the bore from an eye nut under the crown
to an eye bolt in a three-armed spider across the boot's mouth.
"""
import json
import math
import os
import sys

import numpy as np
import trimesh
from shapely.geometry import MultiPoint, Point, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "lib"))

N = 96                                   # facets round a circle

# ---- bought tube
R_T = 50.8                               # outer radius (4 in OD)
R_B = 47.625                             # bore radius (1/8 in wall)
L_T = 1219.2                             # 48 in
Z_BOT = -L_T

# ---- strings (wind-vaned layout from design_v4_lean.json)
THETA = (50.0, 70.0, 90.0)               # deg from the upwind line: courses A, B, C
GAP = (15.0, 27.0, 39.0)                 # string to tube wall
DIA = (3.3, 3.3, 0.8)                    # trimmer line .130 in, trimmer line .130 in, music wire 0.8
SPEAK = L_T - 300.0                      # speaking length (919 mm)
BREAK_TOP = (4.0, 8.0, 8.0)              # anchor sits this far toward the skin from the string line
BREAK_FOOT = (12.0, -12.0, -12.0)        # boot anchor radial offset: A outward, B and C inward

# ---- head
SOCK = 45.0                              # socket depth over the tube
R_SOCK = 51.1                            # socket bore radius (slip fit on 101.6)
R_LO = 55.0                              # lantern outer radius round the socket
R_LAN = 51.6                             # lantern outer radius round the chamber
H_CH = 128.0                             # chamber height: closed end sits this far above the tube rim
LIP = 3.0                                # lantern wall enters a groove in the crown by this much
D_PAD = 52.5                             # skin plane, distance from the axis
PAD_ANG = 70.0                           # skin faces this way, deg from the upwind line
Z_WIN = 64.0                             # window and bridge height
VES = 60.0                               # vesica circle radius: window 60 wide, 104 tall
FRAME_W = 9.0
FRAME_T = 3.0
SCREW_Z = (-42.0, -16.0, 16.0, 42.0)
CROWN_T = 12.0
R_CROWN = 92.0
SKIN_T = 0.5                             # printed skin sheet
BRIDGE_T = 6.0

# ---- foot
Z_SAD = Z_WIN - SPEAK                    # top face of the saddle wing: where the speaking length ends
COLLAR_H = 24.0
WING_T = 8.0
R_COLLAR_IN = 50.85
R_COLLAR_OUT = 56.0
FIN_T = 4.0                              # tail fin sheet thickness (corrugated plastic sign board)
SPLIT = 5.0                              # collar gap before clamping on the fin
BOOT_T = 14.0
R_BOOT = 88.0
R_MOUTH = 46.0
SPIDER_ARM_W = 5.0                       # three arms across the mouth carry the safety line's eye bolt
SPIDER_HUB_R = 9.0
FINCLIP_Z = (-200.0, -520.0)
FIN_W, FIN_LEN = 160.0, 700.0            # tail fin sheet, bought


# ---------------------------------------------------------------- mesh helpers
def _finish(v, f):
    m = trimesh.Trimesh(np.asarray(v, float), np.asarray(f, int), process=True)
    if m.volume < 0:
        m.invert()
    return m


def frustum(r0, r1, z0, z1, x=0.0, y=0.0, n=N):
    a = np.linspace(0, 2 * np.pi, n, endpoint=False)
    c, s = np.cos(a), np.sin(a)
    v = [[x + r0 * c[i], y + r0 * s[i], z0] for i in range(n)] + [[x + r1 * c[i], y + r1 * s[i], z1] for i in range(n)]
    v += [[x, y, z0], [x, y, z1]]
    f = []
    for i in range(n):
        j = (i + 1) % n
        f += [[i, j, n + j], [i, n + j, n + i], [2 * n, j, i], [2 * n + 1, n + i, n + j]]
    return _finish(v, f)


def cyl(r, z0, z1, x=0.0, y=0.0, n=N):
    return frustum(r, r, z0, z1, x, y, n)


def revolve(profile, n=N):
    """Solid of revolution of a closed (r, z) polygon that stays off the axis."""
    p = np.asarray(profile, float)
    k = len(p)
    a = np.linspace(0, 2 * np.pi, n, endpoint=False)
    v = np.array([[r * math.cos(t), r * math.sin(t), z] for t in a for r, z in p])
    f = []
    for j in range(n):
        j2 = (j + 1) % n
        for i in range(k):
            i2 = (i + 1) % k
            f += [[j * k + i, j2 * k + i, j2 * k + i2], [j * k + i, j2 * k + i2, j * k + i2]]
    return _finish(v, f)


def extrude(poly, h):
    return trimesh.creation.extrude_polygon(poly, h)


def placed(mesh, origin, X, Y, Z):
    T = np.eye(4)
    T[:3, 0], T[:3, 1], T[:3, 2], T[:3, 3] = X, Y, Z, origin
    m = mesh.copy()
    m.apply_transform(T)
    return m


def mirror_y(mesh):
    m = mesh.copy()
    m.apply_transform(np.diag([1.0, -1.0, 1.0, 1.0]))
    return m


def union(*ms):
    return trimesh.boolean.union(list(ms), engine="manifold")


def cut(a, *bs):
    return trimesh.boolean.difference([a, union(*bs) if len(bs) > 1 else bs[0]], engine="manifold")


def box(x0, x1, y0, y1, z0, z1):
    m = trimesh.creation.box(extents=(x1 - x0, y1 - y0, z1 - z0))
    m.apply_translation(((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2))
    return m


# ---------------------------------------------------------------- layout
EZ = np.array([0.0, 0.0, 1.0])
_pa = math.radians(PAD_ANG)
NV = np.array([-math.cos(_pa), math.sin(_pa), 0.0])          # skin normal, +y flank, pointing outward
TV = np.array([math.sin(_pa), math.cos(_pa), 0.0])           # along the skin, horizontal


def polar(theta_deg, r):
    """Point at angle theta from the upwind line on the +y flank."""
    t = math.radians(theta_deg)
    return np.array([-r * math.cos(t), r * math.sin(t), 0.0])


STR = [polar(THETA[i], R_T + GAP[i]) for i in range(3)]                       # string lines, +y flank
D_SKIN = D_PAD + SKIN_T                                                       # outer face of the skin
STR_UV = [(float(p @ TV), float(p @ NV) - D_SKIN) for p in STR]               # in skin coordinates
TOP_ANCHOR = [STR[i] - BREAK_TOP[i] * NV for i in range(3)]
FOOT_ANCHOR = [polar(THETA[i], R_T + GAP[i] + BREAK_FOOT[i]) for i in range(3)]


def theta_of(p):
    return math.degrees(math.atan2(p[1], -p[0]))


def vesica(grow=0.0):
    half = math.pi / 3                                       # each arc spans +-60 deg about its centre
    a = np.linspace(-half, half, 49)
    right = [(-VES / 2 + VES * math.cos(t), VES * math.sin(t)) for t in a]           # bulges toward +u
    left = [(VES / 2 - VES * math.cos(t), -VES * math.sin(t)) for t in a[1:-1]]      # back down the other side
    v = Polygon(right + left)
    return v.buffer(grow, 32) if grow else v


def screw_uv():
    """Clamp screws: 4.5 mm outside the window edge, clear of the thin wall on the centre line."""
    out = []
    for z in SCREW_Z:
        u = math.sqrt((VES + 4.5) ** 2 - z ** 2) - VES / 2
        out += [(u, z), (-u, z)]
    return out


def on_skin(mesh, depth_origin):
    """Place a mesh drawn in (u, z) with its local +Z pointing into the pipe."""
    return placed(mesh, depth_origin * NV + Z_WIN * EZ, TV, EZ, -NV)


# ---------------------------------------------------------------- parts (assembly coordinates)
def lantern():
    body = union(cyl(R_LO, -SOCK, 0), frustum(R_LO, R_LAN, 0, R_LO - R_LAN), cyl(R_LAN, 0, H_CH + LIP))
    pad = on_skin(extrude(vesica(FRAME_W), 26.0), D_PAD)
    body = union(body, pad, mirror_y(pad))
    win = on_skin(extrude(vesica(), 32.0), D_PAD + 1.0)
    holes = [on_skin(cyl(1.3, -1.0, 6.5, u, z, n=20), D_PAD) for u, z in screw_uv()]
    key = box(R_B - 1, R_LAN + 1, -3.2, 3.2, H_CH - 0.5, H_CH + LIP + 1)       # rear notch for the crown's key
    neg = [cyl(R_B, -1, H_CH + LIP + 1), cyl(R_SOCK, -SOCK - 1, 0), win, mirror_y(win), key]
    neg += holes + [mirror_y(h) for h in holes]
    return cut(body, *neg)


def crown():
    z0 = H_CH
    body = cyl(R_CROWN, z0, z0 + CROWN_T)
    groove = revolve([(R_B - 0.3, z0 - 1), (R_LAN + 0.3, z0 - 1), (R_LAN + 0.3, z0 + LIP + 0.3), (R_B - 0.3, z0 + LIP + 0.3)])
    key = box(R_B - 2, R_LAN + 2, -2.9, 2.9, z0 - 2, z0 + LIP + 2)              # leaves the groove filled at the rear
    neg = [cut(groove, key), cyl(4.3, z0 - 1, z0 + 60)]
    ribs = []
    for th in (38.0, 60.0, 80.0, 103.0):
        t = math.radians(th)
        rad = np.array([-math.cos(t), math.sin(t), 0.0])
        rib = extrude(Polygon([(12, -0.5), (88, -0.5), (88, 6), (12, 24)]), 5.0)
        rib = placed(rib, (z0 + CROWN_T) * EZ - 2.5 * np.cross(rad, EZ), rad, EZ, np.cross(rad, EZ))
        ribs += [rib, mirror_y(rib)]
    body = union(body, *ribs)
    for i in range(3):
        a = TOP_ANCHOR[i]
        h = cyl(DIA[i] / 2 + 0.75, z0 - 1, z0 + 40, a[0], a[1], n=24)
        neg += [h, mirror_y(h)]
    return cut(body, *neg)


def bridge_profile():
    (uA, vA), (uB, vB), (uC, vC) = STR_UV
    top = 1.3
    outline = [(uA - 3.5, 0), (-14, 0), (-12, 2.2), (12, 2.2), (14, 0), (26, 0), (uC + 3.8, vC - 6),
               (uC + 3.8, vC + top), (uC - 3.2, vC + top), (uB + 3, vB + top), (uB - 3, vB + top),
               (uA + 3, vA + top), (uA - 3.5, vA + top)]
    p = Polygon(outline)
    p = p.difference(Polygon([(8, 6), (22, 6), (28, vC - 9), (9, vB - 5)]))     # lightening
    p = p.difference(Polygon([(-8, 6), (4, 6), (4, vB - 6), (-6, vB - 10)]))
    for (u, v), d in zip(STR_UV, DIA):
        a = 1.414 * d / 2
        w = a + 3.0
        p = p.difference(Polygon([(u, v - a), (u + w, v - a + w), (u - w, v - a + w)]))   # V saddle
    return p


def bridge():
    return placed(extrude(bridge_profile(), BRIDGE_T), D_SKIN * NV + (Z_WIN - BRIDGE_T / 2) * EZ, TV, NV, EZ)


def skinframe_local():
    """Outer face at local z = 0 (countersinks), skin side at z = FRAME_T."""
    ring = vesica(FRAME_W).difference(vesica())
    m = extrude(ring, FRAME_T)
    neg = []
    for u, z in screw_uv():
        neg += [cyl(1.7, -1, FRAME_T + 1, u, z, n=20), frustum(3.3, 1.7, -0.01, 1.6, u, z, n=20)]
    return cut(m, *neg)


def skinframe():
    return on_skin(skinframe_local(), D_SKIN + FRAME_T)


def skin_local():
    """A flat sheet the shape of the frame, with the screw holes.  Drum film cut to this outline also fits."""
    m = extrude(vesica(FRAME_W), SKIN_T)
    return cut(m, *[cyl(1.7, -1, SKIN_T + 1, u, z, n=20) for u, z in screw_uv()])


def skin():
    return on_skin(skin_local(), D_SKIN)


def collar(z0):
    m = revolve([(R_COLLAR_IN, z0), (R_COLLAR_OUT, z0), (R_COLLAR_OUT, z0 + COLLAR_H), (R_COLLAR_IN, z0 + COLLAR_H)])
    ear_a = box(54.0, 86.0, SPLIT / 2, SPLIT / 2 + 5.0, z0, z0 + COLLAR_H)
    m = union(m, ear_a, mirror_y(ear_a))
    slot = box(40.0, 90.0, -SPLIT / 2, SPLIT / 2, z0 - 1, z0 + COLLAR_H + 1)
    bolts = []
    for x in (66.0, 78.0):
        b = cyl(2.2, -12, 12, n=20)
        b.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [1, 0, 0]))
        b.apply_translation((x, 0, z0 + COLLAR_H / 2))
        bolts.append(b)
    return cut(m, slot, *bolts)


def finclip(z0):
    return collar(z0)


def saddle():
    z0 = Z_SAD - WING_T
    pts = [tuple(p[:2]) for p in STR] + [tuple(polar(a, 53.0)[:2]) for a in (32.0, 108.0)]
    wing2d = MultiPoint(pts).convex_hull.buffer(7.0, 24).difference(Point(0, 0).buffer(R_COLLAR_IN + 1.0, 96))
    wing = extrude(wing2d, WING_T)
    wing.apply_translation((0, 0, z0))
    m = union(collar(z0), wing, mirror_y(wing))
    neg = []
    for p, d in zip(STR, DIA):
        h = cyl(max(d / 2 + 0.2, 1.0), z0 - 1, z0 + WING_T + 1, p[0], p[1], n=24)   # 2 mm is the smallest clean hole
        neg += [h, mirror_y(h)]
    return cut(m, *neg)


def boot():
    zt = Z_BOT                                                                  # the tube's bottom rim rests here
    plate = revolve([(R_MOUTH, zt - BOOT_T), (R_BOOT, zt - BOOT_T), (R_BOOT, zt), (R_MOUTH, zt)])
    sleeve = revolve([(R_SOCK, zt - 0.5), (R_LO, zt - 0.5), (R_LO, zt + 40), (R_SOCK, zt + 40)])
    ribs = []
    for th in (38.0, 60.0, 80.0, 102.0):
        t = math.radians(th)
        rad = np.array([-math.cos(t), math.sin(t), 0.0])
        rib = extrude(Polygon([(R_LO - 0.5, -0.5), (86, -0.5), (86, 4), (R_LO - 0.5, 34)]), 5.0)
        rib = placed(rib, zt * EZ - 2.5 * np.cross(rad, EZ), rad, EZ, np.cross(rad, EZ))
        ribs += [rib, mirror_y(rib)]
    spider = [cyl(SPIDER_HUB_R, zt - BOOT_T, zt)]
    for ang in (60.0, 180.0, 300.0):                                            # clear of the flanks' ribs
        arm = box(SPIDER_HUB_R - 2, R_MOUTH + 2, -SPIDER_ARM_W / 2, SPIDER_ARM_W / 2, zt - BOOT_T, zt)
        arm.apply_transform(trimesh.transformations.rotation_matrix(math.radians(ang), [0, 0, 1]))
        spider.append(arm)
    m = union(plate, sleeve, *ribs, *spider)
    neg = [cyl(2.75, zt - BOOT_T - 1, zt + 1, n=24)]                            # M5 eye bolt for the safety line
    for a in FOOT_ANCHOR:
        h = cyl(2.75, zt - BOOT_T - 1, zt + 1, a[0], a[1], n=24)                # M5 eye bolt
        neg += [h, mirror_y(h)]
    return cut(m, *neg)


# ---------------------------------------------------------------- build, check, export
def flip(m):
    m = m.copy()
    m.apply_transform(trimesh.transformations.rotation_matrix(math.pi, [1, 0, 0]))
    return m


def to_bed(m):
    m = m.copy()
    b = m.bounds
    m.apply_translation((-(b[0][0] + b[1][0]) / 2, -(b[0][1] + b[1][1]) / 2, -b[0][2]))
    return m


def build():
    asm = dict(lantern=lantern(), crown=crown(), bridge_left=bridge(), skinframe=skinframe(), skin=skin(),
               saddle=saddle(), boot=boot(), finclip=finclip(FINCLIP_Z[0]))
    asm["bridge_right"] = mirror_y(asm["bridge_left"])
    # print orientation: (mesh, copies)
    lay_flat = lambda m: placed(m, np.zeros(3), TV, NV, EZ)                    # identity for the bridge's frame
    inv = np.eye(4)
    inv[:3, 0], inv[:3, 1], inv[:3, 2] = TV, NV, EZ
    b_local = asm["bridge_left"].copy()
    b_local.apply_transform(np.linalg.inv(inv))
    prints = dict(
        lantern=(to_bed(flip(asm["lantern"])), 1),         # closed end down: socket step and windows need no support
        crown=(to_bed(asm["crown"]), 1),                   # underside down, ribs up
        bridge_left=(to_bed(b_local), 1),
        bridge_right=(to_bed(mirror_y(b_local)), 1),
        skinframe=(to_bed(skinframe_local()), 2),          # countersunk face down
        skin=(to_bed(skin_local()), 2),                    # flat; two layers at 0.25 mm
        saddle=(to_bed(asm["saddle"]), 1),                 # wings down
        finclip=(to_bed(asm["finclip"]), 2),
        boot=(to_bed(asm["boot"]), 1),                     # plate down
    )
    return asm, prints


def report(prints):
    os.makedirs(os.path.join(HERE, "stl"), exist_ok=True)
    rows, ok = [], True
    for name, (m, copies) in prints.items():
        path = os.path.join(HERE, "stl", f"{name}.stl")
        m.export(path)
        back = trimesh.load(path)
        ext = back.extents
        good = bool(back.is_watertight and back.is_volume and ext.max() <= 320.0 and len(back.split(only_watertight=False)) == 1)
        ok &= good
        rows.append(dict(part=name, copies=copies, watertight=bool(back.is_watertight), one_body=len(back.split(only_watertight=False)) == 1,
                         extents_mm=[round(float(e), 1) for e in ext], volume_cm3=round(float(back.volume) / 1000, 1),
                         fits_bed=bool(ext.max() <= 320.0), ok=good))
        print(f"{name:13s} x{copies}  {ext[0]:6.1f} x {ext[1]:6.1f} x {ext[2]:6.1f} mm  {back.volume / 1000:6.1f} cm3  "
              f"watertight {back.is_watertight}  one body {rows[-1]['one_body']}  {'OK' if good else 'FAIL'}")
    solid = sum(r["volume_cm3"] * r["copies"] for r in rows)
    print(f"solid volume {solid:.0f} cm3; about {solid * 1.27 * 0.55 / 1000:.2f} kg of PETG at 55 % average fill")
    json.dump(dict(parts=rows, solid_cm3=solid, all_ok=bool(ok)), open(os.path.join(HERE, "parts_report.json"), "w"), indent=1)
    return ok


def geometry_notes():
    print("string lines (+y flank), mm from axis and height above the skin:")
    for n_, p, (u, v), d in zip("ABC", STR, STR_UV, DIA):
        print(f"  {n_}: radius {np.linalg.norm(p):5.1f}, along skin {u:6.1f}, above skin {v:5.1f}, diameter {d}")
    print(f"speaking length {SPEAK:.0f}: bridge at z = {Z_WIN:.0f}, saddle at z = {Z_SAD:.0f} "
          f"({Z_SAD - Z_BOT:.0f} above the tube's bottom rim)")
    print(f"air column {L_T + H_CH:.0f} mm (tube {L_T:.0f} + chamber {H_CH:.0f})")


def rod_between(p0, p1, r, sections=12):
    return trimesh.creation.cylinder(radius=r, segment=[p0, p1], sections=sections)


def coil(p0, p1, r_coil=4.2, r_wire=0.7, turns=14, per_turn=14):
    """An extension spring drawn as a helix of short rods, with a straight tail at each end."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    ax = p1 - p0
    length = np.linalg.norm(ax)
    ax /= length
    a = np.cross(ax, [1.0, 0.0, 0.0])
    a /= np.linalg.norm(a)
    b = np.cross(ax, a)
    t = np.linspace(0, 1, turns * per_turn + 1)
    body = 0.12 + 0.76 * t
    pts = [p0 + ax * length * s_ + r_coil * (math.cos(2 * math.pi * turns * u) * a + math.sin(2 * math.pi * turns * u) * b)
           for s_, u in zip(body, t)]
    pts = [p0] + pts + [p1]
    return trimesh.util.concatenate([rod_between(pts[k], pts[k + 1], r_wire, 6) for k in range(len(pts) - 1)])


def scene(asm, fine=False):
    """Everything in the assembled instrument as (mesh, material) pairs, in assembly coordinates."""
    items = [(cut(cyl(R_T, Z_BOT, 0, n=N), cyl(R_B, Z_BOT - 1, 1, n=N)), "alu")]
    items += [(m, "skin" if k == "skin" else "petg") for k, m in asm.items()]
    items += [(mirror_y(asm["skinframe"]), "petg"), (mirror_y(asm["skin"]), "skin"), (finclip(FINCLIP_Z[1]), "petg")]
    items.append((box(R_COLLAR_OUT, R_COLLAR_OUT + FIN_W, -FIN_T / 2, FIN_T / 2, Z_SAD - WING_T, Z_SAD - WING_T + FIN_LEN), "fin"))
    ztop = H_CH + CROWN_T
    eye = revolve([(7, 0), (11, 0), (11, 5), (7, 5)], n=32)
    eye.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [0, 1, 0]))
    put = lambda m, v: m.copy().apply_translation(v)
    small = eye.copy()
    small.apply_scale(0.6)
    # M8 eye bolt down through the crown, an eye nut under it for the safety cord
    items += [(cyl(4.0, H_CH - 20, ztop + 12), "steel"), (put(eye, (2.5, 0, ztop + 22)), "steel"),
              (cyl(12.0, ztop, ztop + 1.6, n=32), "steel"), (cyl(12.0, H_CH - 1.6, H_CH, n=32), "steel"),
              (put(eye, (2.5, 0, H_CH - 30)), "steel")]
    items += [(rod_between([0, 0, H_CH - 40], [0, 0, Z_BOT + 26], 1.5, 8), "line"),
              (put(small, (1.5, 0, Z_BOT + 24)), "steel"), (cyl(2.5, Z_BOT - BOOT_T - 8, Z_BOT + 18), "steel"),
              (cyl(4.6, Z_BOT - BOOT_T - 5, Z_BOT - BOOT_T, n=6), "steel")]
    if fine:                                               # cord and swivel up toward the hook
        items += [(rod_between([0, 0, ztop + 33], [0, 0, ztop + 460], 1.5, 8), "line"),
                  (cyl(6.0, ztop + 70, ztop + 94, n=24), "steel")]
    eye_z = 48.0                                           # the eye stands this far above the boot plate
    for i in range(3):
        mat = "steel" if DIA[i] < 1.5 else "string"
        for sgn in (1, -1):
            f = np.array([1.0, sgn, 1.0])
            top, sad, foot = TOP_ANCHOR[i] * f + ztop * EZ, STR[i] * f + Z_SAD * EZ, FOOT_ANCHOR[i] * f + Z_BOT * EZ
            run = foot + eye_z * EZ - sad
            at = lambda q: sad + q * run
            items += [(rod_between(top + 3 * EZ, STR[i] * f + Z_WIN * EZ, DIA[i] / 2), mat),
                      (rod_between(STR[i] * f + Z_WIN * EZ, sad, DIA[i] / 2), mat),
                      (cyl(DIA[i] / 2 + 2.0, ztop, ztop + 6, top[0], top[1], n=16), "steel"),          # crimp on the crown
                      (put(small, foot + np.array([1.5, 0, eye_z])), "steel"),                         # tuner: eye bolt
                      (cyl(2.5, Z_BOT - BOOT_T - 22, Z_BOT + eye_z - 5, foot[0], foot[1]), "steel"),
                      (cyl(4.6, Z_BOT - BOOT_T - 5, Z_BOT - BOOT_T, foot[0], foot[1], n=6), "steel")]  # and its nut
            if DIA[i] < 1.5:                               # the steel pair keeps a spring so its nut tunes gently
                items += [(rod_between(sad, at(0.45), DIA[i] / 2), mat),
                          (coil(at(0.45), at(0.85), turns=16) if fine else rod_between(at(0.45), at(0.85), 4.0), "steel"),
                          (rod_between(at(0.85), at(1.0), 0.8), "steel")]
            else:
                items.append((rod_between(sad, at(1.0), DIA[i] / 2), mat))
    return items


def export_scene(asm):
    """One STL per material, in assembly coordinates, for render_blender.py."""
    d = os.path.join(HERE, "render")
    os.makedirs(d, exist_ok=True)
    groups = {}
    for m, mat in scene(asm, fine=True):
        groups.setdefault(mat, []).append(m)
    for mat, ms in groups.items():
        trimesh.util.concatenate(ms).export(os.path.join(d, f"{mat}.stl"))
    print("wrote render/" + ", render/".join(f"{k}.stl" for k in groups))


def preview(asm):
    import render_mesh as rm
    rm.MAT.update(petg={"col": (58, 122, 150), "amb": 0.34, "spec": 0.25, "shin": 22.0},
                  alu={"col": (196, 201, 207), "amb": 0.36, "spec": 0.55, "shin": 40.0},
                  string={"col": (196, 92, 52), "amb": 0.5, "spec": 0.2, "shin": 16.0},
                  line={"col": (196, 92, 52), "amb": 0.5, "spec": 0.2, "shin": 16.0},
                  steel={"col": (120, 124, 130), "amb": 0.32, "spec": 0.5, "shin": 36.0},
                  skin={"col": (232, 220, 182), "amb": 0.5, "spec": 0.1, "shin": 10.0},
                  fin={"col": (158, 186, 200), "amb": 0.4, "spec": 0.3, "shin": 20.0})
    layers = [(np.asarray(m.vertices), np.asarray(m.faces), mat) for m, mat in scene(asm)]
    out = lambda n_: os.path.join(HERE, n_)
    rm.render(layers, az=205, el=12, w=620, h=1500, out=out("preview_whole.png"))
    rm.render(layers, az=215, el=18, w=1100, h=1100, target=(0, 0, 70), span=400, out=out("preview_head.png"))
    rm.render(layers, az=270, el=4, w=1100, h=1100, target=(0, 0, 70), span=330, out=out("preview_head_flank.png"))
    rm.render(layers, az=215, el=20, w=1100, h=1100, target=(0, 0, Z_BOT + 170), span=520, out=out("preview_foot.png"))
    rm.render(layers, az=200, el=-58, w=1000, h=1000, target=(0, 0, Z_BOT), span=300, out=out("preview_mouth.png"))
    print("wrote preview_whole.png, preview_head.png, preview_head_flank.png, preview_foot.png, preview_mouth.png")


def main():
    geometry_notes()
    asm, prints = build()
    ok = report(prints)
    if "--preview" in sys.argv:
        preview(asm)
    if "--render-export" in sys.argv:
        export_scene(asm)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
