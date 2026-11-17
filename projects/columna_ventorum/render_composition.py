"""Draw the composition of an evolved Columna Ventorum design.

    python render_composition.py v1      # reads design_v1.json, writes composition_v1.png
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Polygon, Rectangle

import columna as c

INK, ALU, PRINT, SKIN, STR, AIR, WARM = "#22262b", "#b9c0c8", "#3d6f8e", "#e7d9b0", "#b5552f", "#eef3f6", "#c8862a"
COURSE = ["#b5552f", "#2f7d6b", "#6a4c93"]


def scene(ax, D, Y):
    """Whole instrument hanging from the hook, true scale."""
    L, od = D["L"], D["od"]
    top = c.HOOK_H - c.rig(L)
    ax.add_patch(Rectangle((-3, -0.12), 6, 0.12, color="#8a7f6d"))
    ax.plot([-0.45, 0.0], [c.HOOK_H, c.HOOK_H], color=INK, lw=3)
    ax.plot([-0.45, -0.45], [c.HOOK_H, c.HOOK_H + 0.25], color=INK, lw=3)
    ax.plot([0, 0], [top + 0.05, c.HOOK_H], color=INK, lw=1.2)
    ax.add_patch(Polygon([[-0.16, top], [0.16, top], [0, top + 0.09]], color=PRINT))
    ax.add_patch(Rectangle((-od / 2, top - L), od, L, fc=ALU, ec=INK, lw=0.8))
    ax.add_patch(Rectangle((-od / 2 - 0.02, top - 0.16), od + 0.04, 0.16, fc=PRINT, ec=INK, lw=0.6))
    ax.add_patch(Rectangle((-od / 2 - 0.03, top - L + 0.16), od + 0.06, 0.05, fc=PRINT, ec=INK, lw=0.6))
    if c.LAYOUT == "vane":
        ax.add_patch(Rectangle((od / 2, top - L + 0.35), 0.14, L - 0.6, fc="#9fb7c4", ec=INK, lw=0.5, alpha=0.6))
        ax.text(0.30, top - L * 0.72, "tail fin: turns the\nstrings to the wind", fontsize=8, va="center", color=INK)
    for s in ((-1,) if c.LAYOUT == "vane" else (-1, 1)):
        for g in (0.015, 0.03):
            ax.plot([s * (od / 2 + g)] * 2, [top - c.X_BRIDGE, top - L + 0.20], color=STR, lw=0.7)
    # a person, 1.7 m, for scale
    px = 0.95
    ax.add_patch(Circle((px, 1.58), 0.11, color="#5b6570"))
    ax.add_patch(Ellipse((px, 1.08), 0.34, 0.74, color="#5b6570"))
    ax.add_patch(Rectangle((px - 0.13, 0), 0.26, 0.78, color="#5b6570"))
    def dim(x, y0, y1, txt):
        ax.annotate("", (x, y0), (x, y1), arrowprops=dict(arrowstyle="<->", color=INK, lw=0.8))
        ax.text(x - 0.06, (y0 + y1) / 2, txt, rotation=90, va="center", ha="right", fontsize=8.5, color=INK)
    dim(-0.75, 0, c.HOOK_H, f"hook {c.HOOK_H:.2f} m (15 ft)")
    dim(-0.38, top - L, top, f"tube {L:.2f} m")
    dim(0.40, 0, top - L, f"mouth {top - L:.2f} m")
    ax.text(0.22, top - 0.08, "head: closed end,\nskins and bridges", fontsize=8, va="center", color=INK)
    ax.text(0.22, top - L + 0.19, "tuner ring", fontsize=8, va="center", color=INK)
    ax.text(0.22, top - L * 0.5, ("three double\ncourses, 120\N{DEGREE SIGN} apart" if c.LAYOUT == "tri"
                                   else "six strings, three\non each flank"), fontsize=8, va="center", color=INK)
    ax.set_xlim(-1.2, 1.45)
    ax.set_ylim(-0.15, c.HOOK_H + 0.35)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Hanging, true scale", fontsize=11, color=INK)


def section_gaps(Y):
    """String-to-wall gaps (mm) seen in a section through one course."""
    g = (Y["r"] - Y["R"]) * 1000
    return [g[0], g[1]] if c.LAYOUT == "tri" else [g[2]]


def head(ax, D, Y):
    """Section through the head: how a string's shake reaches the air column."""
    R = D["od"] / 2 * 1000
    w = D["wall"] * 1000
    ax.add_patch(Rectangle((-R + w, -260), 2 * (R - w), 380, color=AIR))
    for s in (-1, 1):                                        # aluminium tube, socketed into the head
        ax.add_patch(Rectangle((s * R - (w if s > 0 else 0), -260), w, 200, fc=ALU, ec=INK, lw=0.6))
        ax.add_patch(Rectangle((s * (R + 5) - (5 if s > 0 else 0), -110), 5, 50, fc=PRINT, ec=INK, lw=0.5))
        ax.add_patch(Rectangle((s * (R + 5) - (5 if s > 0 else 0), 70), 5, 50, fc=PRINT, ec=INK, lw=0.5))
    ax.add_patch(Rectangle((-R - 5, 120), 2 * R + 10, 14, fc=PRINT, ec=INK, lw=0.6))          # closed end
    ax.add_patch(Polygon([[-R - 60, 134], [R + 60, 134], [0, 190]], fc=PRINT, ec=INK, lw=0.6, alpha=0.85))
    ax.plot([0, 0], [127, 250], color=INK, lw=2)
    ax.add_patch(Circle((0, 262), 12, fc="none", ec=INK, lw=2))
    gaps = section_gaps(Y)
    g_out = gaps[-1]
    for s in (-1, 1):
        x0 = s * (R + 2.5)
        ax.plot([x0, x0], [-60, 70], color=SKIN, lw=5, solid_capstyle="butt")               # skin window
        ax.add_patch(Polygon([[x0, 0], [x0, 22], [s * (R + g_out + 4), 14], [s * (R + g_out + 4), 8]],
                             fc=WARM, ec=INK, lw=0.5))                                       # fin bridge
        for g in gaps:
            ax.plot([s * (R + g), s * (R + g)], [-260, 11], color=STR, lw=1.3)
            ax.plot([s * (R + g), s * (R + 8)], [11, 126], color=STR, lw=1.3)
    ax.annotate("", (R - 22, 11), (R + 2, 11), arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
    ax.annotate("", (R + g_out + 30, 11), (R + g_out + 6, 11), arrowprops=dict(arrowstyle="<->", color=STR, lw=1.2))
    lab = dict(fontsize=8, color=INK, va="center")
    ax.text(R + 78, 180, "rain roof and\nhanging eye", **lab)
    ax.text(R + 78, 95, "strings anchor on the cap,\nbend inward over the fin", **lab)
    ax.text(R + 78, 11, "fin bridge: both strings\nof a course on one skin" if len(gaps) > 1
            else "bridge: one per string,\neach on its own skin", **lab)
    ax.text(R + 78, -50, "skin window in the\nprinted head wall", **lab)
    ax.text(R + 78, -170, "aluminium tube,\nsocketed and bonded", **lab)
    ax.text(0, -185, "air column:\npressure is greatest\nat the closed end\nfor every mode", ha="center",
            fontsize=8, color="#4a6a80", va="center")
    ax.text(0, 100, "closed end", ha="center", fontsize=8, color="#4a6a80")
    ax.set_xlim(-R - 80, R + 250)
    ax.set_ylim(-265, 285)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Head, in section (mm)", fontsize=11, color=INK)


def foot(ax, D, Y):
    R = D["od"] / 2 * 1000
    w = D["wall"] * 1000
    ax.add_patch(Rectangle((-R + w, -40), 2 * (R - w), 420, color=AIR))
    for s in (-1, 1):
        ax.add_patch(Rectangle((s * R - (w if s > 0 else 0), 0), w, 380, fc=ALU, ec=INK, lw=0.6))
        ax.add_patch(Rectangle((s * (R + 6) - (6 if s > 0 else 0), -40), 6, 110, fc=PRINT, ec=INK, lw=0.5, alpha=0.8))
    gaps = section_gaps(Y)
    g_out = gaps[-1]
    for s in (-1, 1):
        ax.add_patch(Rectangle((s * R if s > 0 else -R - g_out - 10, 262), g_out + 10, 16, fc=PRINT, ec=INK, lw=0.5))
        ax.add_patch(Rectangle((s * R if s > 0 else -R - g_out - 10, 96), g_out + 10, 14, fc=PRINT, ec=INK, lw=0.5))
        for g in gaps:
            x = s * (R + g)
            ax.plot([x, x], [278, 380], color=STR, lw=1.3)
            zz = np.linspace(262, 190, 25)
            ax.plot(x + 3 * np.sin(np.arange(25) * np.pi / 2) * (np.arange(25) % 2), zz, color=INK, lw=0.8)
            ax.plot([x, x], [190, 110], color=INK, lw=1.0)
            ax.add_patch(Rectangle((x - 3, 135), 6, 34, fc="#8d949c", ec=INK, lw=0.4))
    lab = dict(fontsize=8, color=INK, va="center")
    ax.text(R + 70, 270, "saddle ring: the string's\nspeaking length ends here", **lab)
    ax.text(R + 70, 225, "spring: holds tension steady\nthrough heat and creep", **lab)
    ax.text(R + 70, 152, "turnbuckle: tuning", **lab)
    ax.text(R + 70, 103, "anchor ring", **lab)
    ax.text(R + 70, 10, "tuning slide: trims the\npipe to the strings", **lab)
    ax.text(0, 180, "open mouth\nbelow", ha="center", fontsize=8, color="#4a6a80")
    ax.set_xlim(-R - 80, R + 250)
    ax.set_ylim(-50, 385)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Foot (mm)", fontsize=11, color=INK)


def plan(ax, D, Y):
    R = D["od"] / 2
    x = np.linspace(-2.6, 2.6, 400) * R
    X, Z = np.meshgrid(x, x)
    rr = np.hypot(X, Z) / R
    theta = np.arctan2(Z, -X)                              # wind blows toward +x; theta 0 faces the wind
    a, wake, _ = c.local_flow(theta, np.maximum(rr, 1.0))
    near = (rr >= 1) & (rr <= 2.45)                        # the model only speaks for the air near the wall
    a = np.where(near, a * np.where(wake < 1, np.nan, 1), np.nan)
    cs = ax.contourf(X * 1000, Z * 1000, a, levels=np.linspace(0, 1.5, 16), cmap="YlGnBu")
    ax.contourf(X * 1000, Z * 1000, np.where((wake < 1) & near, 1.0, np.nan), levels=[0.5, 1.5],
                colors=["#d9d9d9"], hatches=["////"])
    ax.add_patch(Circle((0, 0), R * 1000, fc=ALU, ec=INK, lw=1))
    ax.add_patch(Circle((0, 0), (R - D["wall"]) * 1000, fc=AIR, ec=INK, lw=0.6))
    phi = np.deg2rad(40) if c.LAYOUT == "tri" else 0.0      # tri: an arbitrary wind direction for the picture
    if c.LAYOUT == "vane":
        ax.add_patch(Rectangle((R * 1000, -2), 140, 4, fc="#5f7f90", ec=INK, lw=0.5, zorder=4))
        ax.text((R + 0.07) * 1000, -16, "tail fin", ha="center", fontsize=8, color=INK, zorder=6)
    for i in range(6):
        th = Y["ang"][i] - phi
        px, pz = -Y["r"][i] * np.cos(th) * 1000, Y["r"][i] * np.sin(th) * 1000
        ax.add_patch(Circle((px, pz), 3.2, fc=COURSE[i // 2], ec="white", lw=0.5, zorder=5))
        if i % 2:
            ax.text(px * (1.33 if c.LAYOUT == "tri" else 1.22), pz * (1.33 if c.LAYOUT == "tri" else 1.22), "ABC"[i // 2], ha="center", va="center", fontsize=10,
                    color=COURSE[i // 2], weight="bold")
    ax.add_patch(FancyArrowPatch((-2.5 * R * 1000, 2.2 * R * 1000), (-1.5 * R * 1000, 2.2 * R * 1000),
                                 arrowstyle="-|>", mutation_scale=14, color=INK))
    ax.text(-2.0 * R * 1000, 2.38 * R * 1000, "wind", ha="center", fontsize=9, color=INK)
    ax.text(1.75 * R * 1000, 0.9 * R * 1000 if c.LAYOUT == "vane" else 0, "wake:\nsilent", ha="center",
            va="center", fontsize=8, color=INK)
    ax.set_aspect("equal")
    ax.axis("off")
    cb = plt.colorbar(cs, ax=ax, fraction=0.04, pad=0.02, ticks=[0, 0.5, 1.0, 1.5])
    cb.set_label("local air speed / wind speed", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax.set_title("Plan: the tube speeds the air past its flanks", fontsize=11, color=INK)


def response(ax, M):
    R = M["R"]
    la, P, f = M["la"], R["P"], R["f"]
    mph = c.U_GRID / c.MPH
    mean = 10 * np.log10(np.mean(10 ** (la / 10), axis=(0, 2)))
    lo, hi = np.percentile(la, 15, axis=(0, 2)), np.percentile(la, 85, axis=(0, 2))
    ax.fill_between(mph, np.maximum(lo, 0), hi, color="#9cc3d5", alpha=0.6, lw=0, label="15th-85th percentile")
    ax.plot(mph, mean, color="#1f5673", lw=2, label="level, dBA at 1 m")
    ax.axhline(c.SOUND_DBA, color="#1f5673", lw=0.8, ls=":")
    ax.text(21.8, c.SOUND_DBA + 1, "counted as a tone", fontsize=7.5, color="#1f5673", ha="right")
    ax.axvline(3, color=STR, lw=1.2, ls="--")
    ax.text(3.2, 76, "3 mph", color=STR, fontsize=9, va="top")
    ax.set_xlim(1, 22)
    ax.set_ylim(0, 78)
    ax.set_xlabel("wind speed, mph")
    ax.set_ylabel("level, dBA at 1 m (order of magnitude)", color="#1f5673")
    ax2 = ax.twinx()
    ptot = np.maximum(P.sum(-1), 1e-30)
    cen = np.exp(((P * np.log(f)).sum(-1) / ptot * ptot).sum((0, 2)) / ptot.sum((0, 2)))
    ax2.plot(mph, cen, color=WARM, lw=2)
    ax2.set_ylabel("centre of the sound, Hz", color=WARM)
    ax2.set_ylim(0, 900)
    ax2.axhline(c.DEEP_HZ, color=WARM, lw=0.8, ls=":")
    ax2.text(21.8, c.DEEP_HZ + 10, "middle C", fontsize=7.5, color=WARM, ha="right")
    # share of weather/direction states carrying a theta beat, as a strip along the bottom
    Pc, fc, nc, lc = (v.reshape(v.shape[:3] + (3, 2)) for v in (P, f, R["n"], R["lock"]))
    beat = np.abs(fc[..., 1] - fc[..., 0])
    pair = (nc[..., 0] == nc[..., 1]) & (lc.min(-1) > 0.5) & (beat >= c.THETA[0]) & (beat <= c.THETA[1])
    pair &= Pc.min(-1) >= 0.1 * Pc.max(-1)
    th = (((Pc.sum(-1) * pair).sum(-1) / ptot >= 0.3) & (la >= c.SOUND_DBA)).mean((0, 2))
    ax.bar(mph, th * 78, width=0.5, bottom=0, color="#6a4c93", alpha=0.35,
           label="share of the time with a 4-8 Hz beat (full height = 100 %)")
    ax.legend(loc="upper left", fontsize=7.5, frameon=False, bbox_to_anchor=(0.12, 1.0))
    ax.set_title("Voice against wind speed", fontsize=11, color=INK)
    for a_ in (ax, ax2):
        a_.tick_params(labelsize=8)
        for sp in ("top",):
            a_.spines[sp].set_visible(False)


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "v1"
    d = json.load(open(f"design_{tag}.json"))
    c.LAYOUT = d.get("layout", "tri")
    c.SPRING_MODE = d.get("spring_mode", "all")
    if "tube" in d and abs(d["tube"]["length_m"] - 1.2192) < 1e-3:
        c.FIXED_TUBE = int(round(d["x"][1]))
    D = c.decode(d["x"])
    M = c.metrics(D)
    Y = M["R"]["layout"]
    fig = plt.figure(figsize=(17, 11), facecolor="white")
    gs = fig.add_gridspec(2, 4, width_ratios=[0.9, 1.15, 1.15, 0.05], height_ratios=[1, 1], wspace=0.12, hspace=0.2,
                          left=0.02, right=0.96, top=0.9, bottom=0.07)
    scene(fig.add_subplot(gs[:, 0]), D, Y)
    head(fig.add_subplot(gs[0, 1]), D, Y)
    foot(fig.add_subplot(gs[1, 1]), D, Y)
    plan(fig.add_subplot(gs[0, 2]), D, Y)
    response(fig.add_subplot(gs[1, 2]), M)
    t = d["tube"]
    names = sorted({r["string"] for r in d["strings"]})
    fig.suptitle("Columna Ventorum: initial composition", fontsize=16, color=INK, x=0.02, ha="left", y=0.975)
    fig.text(0.02, 0.925, f"{t['length_m']:.2f} m x {t['od_mm']:.0f} mm aluminium pipe, closed at the top "
             f"(lowest mode {d['pipe_f0_hz']:.0f} Hz); six strings {d['string_length_m']:.2f} m long in three "
             f"detuned pairs ({'radial pairs 120 deg apart' if c.LAYOUT == 'tri' else 'left/right mirror pairs, wind-vaned'}): "
             + "; ".join(names), fontsize=9.5, color=INK)
    fig.savefig(f"composition_{tag}.png", dpi=110)
    print(f"wrote composition_{tag}.png")


if __name__ == "__main__":
    main()
