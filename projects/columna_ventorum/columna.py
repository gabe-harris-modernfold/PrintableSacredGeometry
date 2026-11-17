"""Columna Ventorum: a hanging aluminium pipe strung as a wind harp.

One aluminium tube hangs from a hook, closed at the top and open at the bottom (a quarter-wave pipe).
Six strings in three detuned pairs run its length outside the wall.  Each string's upper bridge stands on
a thin skin in the printed head at the closed end, so the string's radial shake pumps the air column where
every pipe mode has its pressure maximum.

Two layouts are modelled (--layout): "tri", three radial pairs 120 degrees apart, which takes wind from
any side; and "vane", where a tail fin turns the pipe so all six strings ride the fast air on its flanks.

This script holds the physics model, an evolutionary search over the free parameters, and the report.

    python columna.py --check            # evaluate the hand-drawn baseline
    python columna.py --evolve --tag v1_vane --layout vane     # search, write design_v1_vane.json
    python columna.py --evolve --tag v1_tri --layout tri --popsize 20 --maxiter 100

Model limits (see README): the string-to-pipe coupling efficiency KAPPA0 is a guess, so absolute
levels are order-of-magnitude (about +-10 dB); comparisons between candidates are more trustworthy.
"""
import argparse
import json
import math
import sys

import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import gamma

RHO_AIR = 1.2
NU_AIR = 1.5e-5
ALPHA_AL = 23.6e-6
RHO_AL = 2700.0
T_SET = 15.0                       # deg C, the day the harp is tuned
MPH = 0.44704
U_ONSET = 3.0 * MPH                # the user's target: a tone from 3 mph
HOOK_H = 15 * 0.3048               # hook height above ground
RIG_MIN = 0.35                     # hook to tube top at the least: swivel, bail, rain cap
MOUTH_H = 1.4                      # a short tube hangs on a longer line, so its mouth stays at chest height
MOUTH_MIN_H = 1.2                  # keep the open mouth at least this high
STOCK_6FT = 72 * 0.0254            # a 6 ft stock length, bought ready cut


def rig(length):
    """Hook to tube top."""
    return max(RIG_MIN, HOOK_H - MOUTH_H - length)

# Things the model cannot know yet and assumes.
KAPPA0 = 0.15                      # share of a string's lost power that enters the pipe, on resonance
KAPPA_DIRECT = 0.003               # share radiated by the skin itself, off resonance
Q_OTHER = 80.0                     # pipe losses besides wall and mouth (skins, leaks)
LOCK_SIGMA = 0.06                  # lock-in width, natural-log units (as in liber_ventorum)
AMP_DERATE = 0.3                   # natural wind is gusty and poorly correlated along 2 m of string
SPEED_CAP = 1.45                   # flank speed-up at the wall: the separated shear-layer speed, not 2.0
SOUND_DBA = 20.0                   # "a tone" = at least this level, A-weighted, 1 m from the mouth
THETA = (4.0, 8.0)                 # Hz
DEEP_HZ = 262.0                    # "deep" = below middle C

X_BRIDGE = 0.064                   # upper bridges sit this far below the closed end (as built, parts.py)
HEAD_AIR = 0.128                   # the printed lantern adds this much air column above the tube rim
FIXED_TUBE = None                  # set to an index into TUBES to pin the diameter
ALLOWED = None                     # restrict the search to these indices into STRINGS
SPRING_MODE = "all"                # springs on: "all" strings, "polymer" only, "steel" only, or "none"
END_ALLOW = 0.30                   # tube length not strung (head + tuner ring)
GAP_MIN = 0.015                    # string to wall, minimum
GAP_MAX_R = 0.80                   # string to wall, maximum, in tube radii
PAIR_PITCH = 5.0                   # the two strings of a course stand this many diameters apart, radially:
                                   # side by side across the flow, so neither sits in the other's wake
T_HARD = 400.0                     # N, what the tuning hardware is rated for

# Tube stock: (outer diameter, wall), metres.  6061-T6 round tube, 1/8 in wall.
TUBES = [(0.0762, 0.003175), (0.0889, 0.003175), (0.1016, 0.003175), (0.1270, 0.003175),
         (0.1524, 0.003175)]

# String stock.  d: outer diameter the wind sees.  mu: kg/m.  EA: axial stiffness, N.  EI: bending
# stiffness, N m^2.  alpha: thermal expansion.  zeta: damping ratio on rigid supports.
# T_allow: long-term working tension.  drift: residual pitch wander in cents (creep, moisture).
def _solid(name, d_mm, rho, E, alpha, zeta, sigma_allow, drift):
    d = d_mm / 1000
    a = math.pi / 4 * d * d
    return dict(name=name, d=d, mu=rho * a, EA=E * a, EI=E * math.pi * d ** 4 / 64, alpha=alpha,
                zeta=zeta, T_allow=sigma_allow * a, drift=drift)


STRINGS = [
    _solid("PET monofilament 2.2 mm", 2.2, 1380, 10e9, 25e-6, 0.0010, 110e6, 5),
    _solid("PET monofilament 2.6 mm", 2.6, 1380, 10e9, 25e-6, 0.0010, 110e6, 5),
    _solid("PET monofilament 3.0 mm", 3.0, 1380, 10e9, 25e-6, 0.0010, 110e6, 5),
    _solid("nylon trimmer line 2.4 mm", 2.4, 1140, 3e9, 80e-6, 0.0015, 60e6, 20),
    _solid("nylon trimmer line 3.0 mm", 3.0, 1140, 3e9, 80e-6, 0.0015, 60e6, 20),
    _solid("fluorocarbon leader 1.5 mm", 1.5, 1780, 2.5e9, 120e-6, 0.0012, 60e6, 6),
    _solid("fluorocarbon leader 1.8 mm", 1.8, 1780, 2.5e9, 120e-6, 0.0012, 60e6, 6),
    dict(name="nylon-coated stainless cable 1.6 mm", d=0.0016, mu=0.0073, EA=42e3, EI=2.0e-4,
         alpha=16e-6, zeta=0.0020, T_allow=250.0, drift=3),
    dict(name="nylon-coated stainless cable 2.4 mm", d=0.0024, mu=0.0140, EA=72e3, EI=6.0e-4,
         alpha=16e-6, zeta=0.0020, T_allow=400.0, drift=3),
    _solid("music wire 0.8 mm", 0.8, 7850, 200e9, 11.5e-6, 0.0003, 800e6, 1),
    _solid("music wire 1.0 mm", 1.0, 7850, 200e9, 11.5e-6, 0.0003, 800e6, 1),
    # the lean catalogue: things a hardware shop sells in small quantities (appended, so old indices hold)
    _solid("nylon trimmer line 1.65 mm (.065 in)", 1.65, 1140, 2.5e9, 80e-6, 0.0015, 30e6, 20),
    _solid("nylon trimmer line 2.0 mm (.080 in)", 2.03, 1140, 2.5e9, 80e-6, 0.0015, 30e6, 20),
    _solid("nylon trimmer line 2.4 mm (.095 in)", 2.41, 1140, 2.5e9, 80e-6, 0.0015, 30e6, 20),
    _solid("nylon trimmer line 2.7 mm (.105 in)", 2.67, 1140, 2.5e9, 80e-6, 0.0015, 30e6, 20),
    _solid("nylon trimmer line 3.3 mm (.130 in)", 3.30, 1140, 2.5e9, 80e-6, 0.0015, 30e6, 20),
    _solid("steel wire 0.8 mm", 0.8, 7850, 200e9, 11.5e-6, 0.0005, 300e6, 2),
    _solid("steel wire 1.0 mm", 1.0, 7850, 200e9, 11.5e-6, 0.0005, 300e6, 2),
    _solid("steel wire 1.2 mm", 1.2, 7850, 200e9, 11.5e-6, 0.0005, 300e6, 2),
]
SK = {k: np.array([s[k] for s in STRINGS]) for k in ("d", "mu", "EA", "EI", "alpha", "zeta", "T_allow", "drift")}

U_GRID = np.arange(0.5, 10.01, 0.25)
LAYOUT = "tri"                     # "tri": three radial pairs 120 deg apart, any wind direction
                                   # "vane": a tail fin turns the pipe so all six strings ride the flanks
VANE_ANGLES = (50.0, 70.0, 90.0)   # deg from the upwind line; each course is a left/right mirror pair
VANE_STAGGER = 0.012               # each course stands this much further out, clear of the next one's wake


def wind_directions():
    if LAYOUT == "vane":
        return np.deg2rad([-10.0, 0.0, 10.0])               # the vane hunts a little
    return np.deg2rad(np.arange(0, 360, 15))                # unequal courses: sweep the whole compass
STATES = [(t, z) for t in (5.0, 15.0, 25.0) for z in (-1.0, 1.0)]   # air temperature, drift sign
N_PIPE = 14

# x = [tube length, tube index, type A, type B, type C, detune A, B, C (Hz at the fundamental),
#      log10 spring rate A, B, C (N/mm), pipe slide (cents)]
BOUNDS = [(1.8, 3.0), (0, len(TUBES) - 1)] + [(0, len(STRINGS) - 1)] * 3 + [(0.3, 3.0)] * 3 \
    + [(-0.3, 2.0)] * 3 + [(-40.0, 40.0)]
INTEGRALITY = [False, True, True, True, True] + [False] * 7
BASELINE = [2.44, 2, 1, 1, 1, 1.0, 1.0, 1.0, 0.3, 0.3, 0.3, 0.0]


def c_air(t):
    return 331.3 * np.sqrt(1 + t / 273.15)


def weibull_weights(mean):
    c = mean / gamma(1.5)
    pdf = (2 / c) * (U_GRID / c) * np.exp(-(U_GRID / c) ** 2)
    return pdf / pdf.sum()


def strouhal(re):
    """Williamson's low-Reynolds fit, as used for liber_ventorum."""
    return np.where(re < 178, -3.3265 / np.maximum(re, 1) + 0.1816 + 1.6e-4 * re, 0.19)


def a_weight(f):
    f2 = np.maximum(f, 1.0) ** 2
    ra = (12194 ** 2 * f2 ** 2) / ((f2 + 20.6 ** 2) * np.sqrt((f2 + 107.7 ** 2) * (f2 + 737.9 ** 2))
                                  * (f2 + 12194 ** 2))
    return 20 * np.log10(ra) + 2.0


def local_flow(theta, rr):
    """Speed-up and radial-lift share for a string at angle theta from the upwind stagnation line,
    at radius rr = r / R.  Potential flow up to separation, capped, then a silent wake."""
    q = 1 / rr ** 2
    ur = (1 - q) * np.cos(theta)
    ut = (1 + q) * np.sin(theta)
    mag = np.sqrt(ur ** 2 + ut ** 2)
    a = np.where(mag > 1, 1 + (mag - 1) * (SPEED_CAP - 1), mag)   # potential flow overstates the flank
    th = np.abs(np.rad2deg(np.arctan2(np.sin(theta), np.cos(theta))))
    wake = np.clip((115 - th) / 20, 0, 1)                  # 1 up to 95 deg, 0 beyond 115 deg
    radial = (ut / np.maximum(mag, 1e-9)) ** 2             # lift is across the local flow
    return a, wake, radial


def decode(x):
    L = float(x[0])
    od, wall = TUBES[int(round(x[1])) if FIXED_TUBE is None else FIXED_TUBE]
    types = [int(round(v)) for v in x[2:5]]
    if ALLOWED is not None:
        types = [ALLOWED[t] for t in types]
    k_spring = 10 ** np.array(x[8:11], float) * 1000.0
    rigid = {"all": np.zeros(3, bool), "none": np.ones(3, bool),
             "polymer": SK["alpha"][types] < 20e-6, "steel": SK["alpha"][types] >= 20e-6}[SPRING_MODE]
    k_spring = np.where(rigid, 1e12, k_spring)
    return dict(L=L, od=od, wall=wall, types=types, detune=np.array(x[5:8], float),
                k_spring=k_spring, slide=float(x[11]))


def pipe_modes(D, t):
    """Quarter-wave modes: frequency, total Q, radiation efficiency, pressure at the bridges."""
    ri = D["od"] / 2 - D["wall"]
    m = np.arange(1, N_PIPE + 1)
    c = c_air(t)
    f = (2 * m - 1) * c / (4 * (D["L"] + HEAD_AIR + 0.61 * ri)) * 2 ** (D["slide"] / 1200)
    w = 2 * np.pi * f
    q_wall = ri / (1.476 * np.sqrt(2 * NU_AIR / w))
    q_rad = (2 * m - 1) * np.pi / (w / c * ri) ** 2
    q = 1 / (1 / q_wall + 1 / q_rad + 1 / Q_OTHER)
    eta = np.minimum(q / q_rad, 1.0)
    shape = np.cos(w / c * X_BRIDGE) ** 2
    return f, q, eta, shape


def layout(D):
    """Six strings in three courses.  Tension, radius (moment balance), angles."""
    R = D["od"] / 2
    ls = D["L"] - END_ALLOW
    ty = np.repeat(D["types"], 2)                                        # (6,)
    f0 = pipe_modes(dict(D, slide=0.0), T_SET)[0][0]                     # strings in unison on the pipe
    sign = np.tile([-0.5, 0.5], 3)
    f1 = f0 + sign * np.repeat(D["detune"], 2)
    T0 = SK["mu"][ty] * (2 * ls * f1) ** 2
    # Unequal courses put a small bending moment on the tube, but a 3-5 in tube bows only tens of
    # microns under it, so every course sits as close to the wall as allowed, where the air is fastest.
    if LAYOUT == "vane":
        r = R + GAP_MIN + np.repeat(np.arange(3), 2) * VANE_STAGGER
        ang = np.repeat(np.deg2rad(VANE_ANGLES), 2) * np.tile([-1, 1], 3)
    else:
        r = R + GAP_MIN + np.tile([0, 1], 3) * PAIR_PITCH * SK["d"][ty]  # inner string, outer string
        ang = np.repeat(np.deg2rad([0.0, 120.0, 240.0]), 2)
    spread = r.max() - (R + GAP_MAX_R * R)
    k_eff = 1 / (1 / np.repeat(D["k_spring"], 2) + ls / SK["EA"][ty])
    return dict(phi=wind_directions(), R=R, ls=ls, ty=ty, f1=f1, T0=T0, r=r, ang=ang, k_eff=k_eff, f0=f0,
                unbalance=max(0.0, spread))


def simulate(D, wind_mean=3.0):
    """Sound power per string over wind speed, wind direction and weather.

    Returns arrays shaped (state, U, phi, string)."""
    Y = layout(D)
    ty = Y["ty"]
    d, mu, zeta = SK["d"][ty], SK["mu"][ty], SK["zeta"][ty]
    out = dict(f=[], P=[], lock=[], n=[])
    for t, z in STATES:
        T = np.maximum(Y["T0"] + Y["k_eff"] * (ALPHA_AL - SK["alpha"][ty]) * Y["ls"] * (t - T_SET), 1.0)
        f1 = np.sqrt(T / mu) / (2 * Y["ls"]) * 2 ** (z * SK["drift"][ty] / 1200)
        B = np.pi ** 2 * SK["EI"][ty] / (T * Y["ls"] ** 2)
        theta = Y["ang"][None, None, :] - Y["phi"][None, :, None]        # (1, phi, s)
        a, wake, radial = local_flow(theta, (Y["r"] / Y["R"])[None, None, :])
        u = U_GRID[:, None, None] * a                                    # (U, phi, s)
        re = u * d / NU_AIR
        st = np.maximum(strouhal(re), 0.01)
        fs = st * u / d
        n0 = np.maximum(1, np.round(fs / f1))
        best_n, best_e = n0, np.full(n0.shape, np.inf)
        for dn in (-1, 0, 1):
            cand = np.maximum(1, n0 + dn)
            e = np.abs(np.log(fs / (cand * f1 * np.sqrt(1 + B * cand ** 2))))
            better = e < best_e
            best_n, best_e = np.where(better, cand, best_n), np.where(better, e, best_e)
        lock = np.exp(-best_e ** 2 / (2 * LOCK_SIGMA ** 2)) * (re >= 47) * wake
        fn = best_n * f1 * np.sqrt(1 + B * best_n ** 2)
        # Skop-Griffin: response amplitude of a lightly damped cylinder locked to its wake
        sg = 2 * np.pi ** 3 * st ** 2 * mu * zeta / (RHO_AIR * d ** 2)
        amp = AMP_DERATE * d * 1.29 / (1 + 0.43 * sg) ** 3.35 * lock
        w = 2 * np.pi * fn
        p_lost = 2 * zeta * w * (0.25 * mu * Y["ls"] * w ** 2 * amp ** 2)
        pf, pq, peta, pshape = pipe_modes(D, t)
        g = 1 / (1 + (2 * pq * (fn[..., None] / pf - 1)) ** 2)           # (U, phi, s, mode)
        gain = (g * peta * pshape).sum(-1)
        P = p_lost * radial * (KAPPA0 * gain + KAPPA_DIRECT)
        for k, v in (("f", fn), ("P", P), ("lock", lock), ("n", best_n)):
            out[k].append(v)
    R = {k: np.array(v) for k, v in out.items()}
    R["layout"] = Y
    R["pU"] = weibull_weights(wind_mean)
    return R


def metrics(D, wind_mean=3.0):
    R = simulate(D, wind_mean)
    P, f, n, lock = R["P"], R["f"], R["n"], R["lock"]
    pa = P * 10 ** (a_weight(f) / 10)
    la = 10 * np.log10(np.maximum(pa.sum(-1), 1e-30) / 1e-12) - 11        # dBA at 1 m, (state, U, phi)
    lz = 10 * np.log10(np.maximum(P.sum(-1), 1e-30) / 1e-12) - 11
    sounding = la >= SOUND_DBA
    wt = np.broadcast_to(R["pU"][None, :, None], la.shape) / (la.shape[0] * la.shape[2])
    sound_frac = (wt * sounding).sum()
    ws = wt * sounding
    norm = max(ws.sum(), 1e-12)
    ptot = np.maximum(P.sum(-1), 1e-30)
    deep = ((P * (f < DEEP_HZ)).sum(-1) / ptot * ws).sum() / norm
    centroid = math.exp((((P * np.log(f)).sum(-1) / ptot) * ws).sum() / norm)
    # theta: both strings of a course on the same harmonic, beating at 4-8 Hz, and carrying the sound
    Pc, fc, nc, lc = (v.reshape(v.shape[:3] + (3, 2)) for v in (P, f, n, lock))
    beat = np.abs(fc[..., 1] - fc[..., 0])
    pair = (nc[..., 0] == nc[..., 1]) & (lc.min(-1) > 0.5) & (beat >= THETA[0]) & (beat <= THETA[1])
    pair &= Pc.min(-1) >= 0.1 * Pc.max(-1)
    carry = (Pc.sum(-1) * pair).sum(-1) / ptot
    theta_frac = ((carry >= 0.3) * ws).sum() / norm
    iu = int(np.argmin(np.abs(U_GRID - U_ONSET)))
    onset_p = sounding[:, iu - 1:iu + 2, :].mean()
    onset_db = 10 * np.log10(np.mean(10 ** (la[:, iu - 1:iu + 2, :] / 10)))
    la_mean = (la * ws).sum() / norm
    Y = R["layout"]
    ty = Y["ty"]
    od, wall = D["od"], D["wall"]
    m_tube = RHO_AL * math.pi * (od - wall) * wall * D["L"]
    mass = m_tube + 1.6 + 0.4 + (0.6 if LAYOUT == "vane" else 0.0) + (SK["mu"][ty] * Y["ls"]).sum()            # + printed head, ring, hardware
    return dict(sound_frac=float(sound_frac), theta_frac=float(theta_frac), deep_frac=float(deep),
                centroid_hz=float(centroid), onset_p=float(onset_p), onset_dba=float(onset_db),
                la_mean=float(la_mean), mass=float(mass), tension=Y["T0"].tolist(),
                tension_use=float((Y["T0"] / np.minimum(SK["T_allow"][ty], T_HARD)).max()),
                unbalance_mm=float(Y["unbalance"] * 1000), f0=float(Y["f0"]),
                mouth_h=float(HOOK_H - rig(D["L"]) - D["L"]), la=la, lz=lz, R=R)


W = dict(onset=40.0, sound=30.0, theta=40.0, deep=40.0)


def fitness(x):
    D = decode(x)
    M = metrics(D)
    score = (W["onset"] * M["onset_p"] + W["sound"] * M["sound_frac"] + W["theta"] * M["theta_frac"]
             + W["deep"] * M["deep_frac"] + 0.5 * min(M["la_mean"], 50))
    pen = 200 * max(0, M["tension_use"] - 1) + 2 * M["unbalance_mm"] + 5 * max(0, M["mass"] - 20) \
        + 100 * max(0, MOUTH_MIN_H - M["mouth_h"])
    return -score + pen


def describe(x, M):
    D = decode(x)
    Y = M["R"]["layout"]
    ty = Y["ty"]
    rows = []
    for i in range(6):
        rows.append(dict(course="ABC"[i // 2], string=STRINGS[ty[i]]["name"], f1_hz=round(float(Y["f1"][i]), 2),
                         tension_n=round(float(Y["T0"][i]), 1), radius_mm=round(float(Y["r"][i]) * 1000, 1),
                         gap_mm=round(float(Y["r"][i] - Y["R"]) * 1000, 1),
                         angle_deg=round(float(np.rad2deg(Y["ang"][i])), 1),
                         spring_n_per_mm=round(float(D["k_spring"][i // 2]) / 1000, 2)))
    keep = {k: v for k, v in M.items() if k not in ("la", "lz", "R")}
    return dict(x=[float(v) for v in x], tube=dict(length_m=D["L"], od_mm=D["od"] * 1000, wall_mm=D["wall"] * 1000),
                string_length_m=Y["ls"], pipe_f0_hz=Y["f0"], slide_cents=D["slide"],
                detune_hz=D["detune"].tolist(), strings=rows, metrics=keep,
                pipe_modes_hz=[round(float(v), 1) for v in pipe_modes(D, T_SET)[0][:8]])


def show(x, label):
    M = metrics(decode(x))
    d = describe(x, M)
    print(f"--- {label}: fitness {fitness(x):.1f}")
    t = d["tube"]
    print(f"tube {t['length_m']:.2f} m x {t['od_mm']:.0f} mm, pipe f0 {d['pipe_f0_hz']:.1f} Hz, "
          f"strings {d['string_length_m']:.2f} m, mouth {M['mouth_h']:.2f} m up, hangs {M['mass']:.1f} kg")
    for r in d["strings"]:
        print(f"  {r['course']}  {r['string']:36s} f1 {r['f1_hz']:6.2f} Hz  T {r['tension_n']:6.1f} N  "
              f"gap {r['gap_mm']:5.1f} mm  spring {r['spring_n_per_mm']:.2f} N/mm")
    print(f"  sounding {M['sound_frac']:.0%} of the time | at 3 mph: sounds {M['onset_p']:.0%}, "
          f"{M['onset_dba']:.0f} dBA | mean {M['la_mean']:.0f} dBA | theta {M['theta_frac']:.0%} | "
          f"deep {M['deep_frac']:.0%} | centroid {M['centroid_hz']:.0f} Hz | tension use {M['tension_use']:.2f}")
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--evolve", action="store_true")
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--popsize", type=int, default=24)
    ap.add_argument("--maxiter", type=int, default=120)
    ap.add_argument("--seed", type=int, default=5)
    ap.add_argument("--w-deep", type=float, default=W["deep"])
    ap.add_argument("--w-onset", type=float, default=W["onset"])
    ap.add_argument("--w-theta", type=float, default=W["theta"])
    ap.add_argument("--layout", choices=("tri", "vane"), default="tri")
    ap.add_argument("--tube", type=int, default=None, help="pin the tube: index into TUBES (2 = 4 in)")
    ap.add_argument("--lean", action="store_true", help="search only trimmer line and music wire")
    ap.add_argument("--springs", choices=("all", "polymer", "steel", "none"), default="all")
    ap.add_argument("--length", type=float, default=None,
                    help="fix the tube length in metres (e.g. 1.8288 for a 6 ft stock piece)")
    a = ap.parse_args()
    W.update(deep=a.w_deep, onset=a.w_onset, theta=a.w_theta)
    global LAYOUT
    global FIXED_TUBE
    global ALLOWED, SPRING_MODE
    LAYOUT, FIXED_TUBE, SPRING_MODE = a.layout, a.tube, a.springs
    if a.lean:
        ALLOWED = [i for i, t in enumerate(STRINGS) if "(." in t["name"] or t["name"].startswith("music wire")]
        BOUNDS[2:5] = [(0, len(ALLOWED) - 1)] * 3
        BASELINE[2:5] = [2, 2, 2]
    if a.length:
        BOUNDS[0] = (a.length - 1e-6, a.length)
        BASELINE[0] = a.length
    if a.check or not a.evolve:
        show(BASELINE, "baseline")
    if a.evolve:
        hist = []
        res = differential_evolution(fitness, BOUNDS, integrality=INTEGRALITY, popsize=a.popsize,
                                     maxiter=a.maxiter, seed=a.seed, tol=1e-6, mutation=(0.4, 1.0),
                                     recombination=0.8, polish=False, x0=BASELINE,
                                     callback=lambda xk, convergence=None: hist.append(float(fitness(xk))))
        xb = [float(v) for v in res.x]
        if ALLOWED is not None:                    # store indices into the full catalogue
            xb[2:5] = [float(ALLOWED[int(round(v))]) for v in xb[2:5]]
            base = list(BASELINE)
            base[2:5] = [ALLOWED[int(v)] for v in base[2:5]]
            BASELINE[:] = base
            ALLOWED = None
        d = show(xb, f"evolved {a.tag}")
        d["baseline"] = describe(BASELINE, metrics(decode(BASELINE)))
        d["history"] = hist
        d["weights"] = dict(W)
        d["layout"] = LAYOUT
        d["spring_mode"] = SPRING_MODE
        if FIXED_TUBE is not None:
            d["x"][1] = float(FIXED_TUBE)
        with open(f"design_{a.tag}.json", "w") as fh:
            json.dump(d, fh, indent=1)
        print(f"wrote design_{a.tag}.json after {res.nfev} evaluations")


if __name__ == "__main__":
    sys.exit(main())
