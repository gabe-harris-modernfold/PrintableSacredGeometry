# Columna Ventorum: a strung aluminium pipe wind harp

One aluminium tube hangs from a hook 15 ft up. Six strings run its length outside the wall, and their
vibration is fed into the air inside the pipe. Sibling of [Liber Ventorum](../liber_ventorum/README.md)
(its Concept D, one strung tube instead of twelve). Started 2026-11-16.

**Status: revision 4, the lean build.** A 4 in × 4 ft tube, hardware-shop strings, ten printed parts
modelled as STLs. Nothing has been printed, bought or bench-tested. Acoustic numbers come from a model,
not a measurement.

| | |
| --- | --- |
| ![Whole instrument](render_whole.png) | ![Head](render_head.png) |
| ![Bridge on its skin](render_bridge.png) | ![Foot](render_foot.png) |

## The brief (user, 2026-11-16)

- An aluminium tube with 4–6 strings running vertically along it, sending their vibration into the pipe.
- Deep resonance, and theta-range (4–8 Hz) rhythms.
- A tone should start at a 3 mph wind.
- Hangs from a hook about 15 ft up.
- The tube must be a common stock size, easy and reasonable to buy: **4 in diameter × 4 ft**.
- **Simple, and under $150 to build** (added after revision 3 was costed at about $275).
- Purchased hardware and 3D-printed parts are both allowed; evolutionary search may refine parameters.

## How it works

Marks: ● established, ◐ inferred, ○ speculative.

1. **The pipe is closed at the top and open at the bottom.** ● A closed pipe sounds an octave lower than
   an open one of the same length. With the printed chamber on top the air column is 1.35 m long: its
   lowest mode is 62 Hz, then 185, 309, 432 Hz (odd multiples). The closed top also keeps rain out.
2. **The strings are tuned in unison with the pipe's lowest mode.** ● The wind never sounds a string's
   fundamental; it picks a harmonic. Every odd harmonic of the string then lands on a pipe mode.
3. **The upper bridges stand on skins at the closed end.** ◐ At a closed end the air pressure swings
   hardest for every mode, so a skin there drives all of them. The skins are windows in a printed
   chamber (the lantern) above the tube rim, so the aluminium needs no machining at all.
4. **The tube speeds the air past its own flanks.** ◐ A string 15 mm off the wall sees roughly 1.2–1.3
   times the wind speed. There the air runs along the wall, so the string shakes toward and away from
   the wall: the direction that pushes a bridge into a skin.
5. **A tail fin turns the pipe to the wind.** ◐ All six strings then sit on the flanks, three a side, as
   left/right mirror pairs that see the same air.
6. **Theta comes from detuned pairs.** ● The two strings of a mirror pair are tuned 0.6–1.4 Hz apart and
   beat against each other. On harmonic *n* the beat is *n* times the detune.
7. **Pitch follows the wind.** ● Frequency ≈ 0.19 × air speed ÷ string diameter, so thick strings give
   the low voice and a thin pair speaks first in light air.
8. **String tension holds the stack together.** The strings pull the crown down and the boot up, clamping
   lantern, tube and boot between them (about 0.6 kN). Nothing is drilled or glued. A safety cord down
   the bore holds it all if the strings go slack.

## The design (`design_v4_lean.json`)

Tube: 6061 round tube, 4 in OD × 1/8 in wall × 48 in, used as bought. It hangs on about 1.95 m of cord,
which puts the open mouth 1.4 m off the ground.

| Pair | Angle from the upwind line | Gap to wall | String | Detune within the pair | Tension |
| --- | --- | --- | --- | --- | --- |
| A | ±50° | 15 mm | nylon trimmer line, .130 in (3.3 mm) | 1.4 Hz | 123 / 129 N |
| B | ±70° | 27 mm | nylon trimmer line, .130 in (3.3 mm) | 1.4 Hz | 123 / 129 N |
| C | ±90° | 39 mm | music wire, 0.8 mm | 0.6 Hz | 50 / 51 N |

Speaking length 919 mm. All six are tuned near 62 Hz. One spool of trimmer line does all four thick
strings.

**Tuning.** Each string ties to a long M5 eye bolt through the boot; the nut under the boot is the tuner.
One turn moves a nylon string about 90 cents. The steel pair is far stiffer, so each steel string has a
small spring (about 8 N/mm) in line; without it one turn would more than double its tension.

Model results (site wind averaging 6.7 mph):

| | Lean build (this) | Revision 3 (PET strings, springs, turnbuckles) |
| --- | --- | --- |
| Sounding time | 89 % | 95 % |
| Around 3 mph | 61 % of modelled states, about 22 dBA | every state, about 26 dBA |
| Time with a 4–8 Hz beat | 46 % | 45 % |
| Sound below middle C | 49 % | 44 % |
| Mean level at 1 m | 42 dBA | 43 dBA |
| Estimated build cost | $148–183 delivered | $210–340 |

Voice against wind speed:

| Wind | Level at 1 m | Centre of the sound |
| --- | --- | --- |
| 2.2 mph | 22 dBA | 102 Hz |
| 3.4 mph | 24 dBA | 312 Hz |
| 4.5 mph | 33 dBA | 160 Hz |
| 6.7 mph | 43 dBA | 217 Hz |
| 8.9 mph | 46 dBA | 287 Hz |
| 11 mph | 53 dBA | 320 Hz |
| 18 mph | 65 dBA | 540 Hz |

![Composition and wind response](composition_v4_lean.png)

### What the model says plainly

- **The 3 mph start is the weak point of the lean build.** It sounds in 61 % of modelled states near
  3 mph, and steadily from about 4.5 mph. In the model there is a dead spot at 2.8 mph between two pipe
  modes. If gusty wind excites the strings half as well as assumed, the 3 mph start falls to 4 % of
  states; if the lock-in band is half as wide, to none.
- **Leaving springs off the nylon strings costs little in the model.** Sounding time is 88–90 % at 5, 15
  and 25 °C alike. Nylon does creep and take up moisture, so expect to retune often in the first weeks.
- **The voice climbs with the wind** (item 7). No tuning changes that.
- **Absolute levels are order-of-magnitude, about ±10 dB.** The share of string power that reaches the
  pipe (`KAPPA0`, 15 %) and the derating for gusty wind (`AMP_DERATE`, 0.3) are assumptions.
- **Printed skins are untested.** A 0.5 mm PETG sheet is stiffer than drum film, which may weaken the low
  notes; the model does not distinguish them. Drum film cut to the same outline fits the same frame.
- **The fin must hold the pipe within about 10° of the wind**, or the theta beat mostly disappears.

### Model limits

- Flow round the tube is potential flow scaled to a 1.45× flank peak, with a silent wake beyond 95–115°.
  No turbulence, no string-to-string wake interference, no effect of the fin on the flank flow.
- Lock-in is a 6 % band (as in Liber Ventorum); string amplitude is the Skop–Griffin fit, derated.
- The skins and bridges are not modelled as structures; coupling is one number.
- String data (damping, expansion, creep) are handbook estimates, not measured on the actual stock.

## Printed parts (`parts.py` → `stl/`)

All parts are watertight single bodies and fit the 320 mm bed (checked by reloading each STL). About
0.8 kg of PETG in total. STLs are saved in print orientation; none needs support.

| Part | Copies | Size (mm) | What it does | Print as saved |
| --- | --- | --- | --- | --- |
| `lantern` | 1 | 110 × 125 × 176 | Slips 45 mm over the tube top. Its chamber carries a vesica-shaped skin window (60 × 104 mm) on a flat pad on each flank. | Closed end down |
| `crown` | 1 | 184 × 184 × 36 | The closed end of the air column. Six string anchor holes, a centre hole for the M8 eye bolt, a groove that takes the lantern wall, a key at the rear. | Underside down, ribs up |
| `skin` | 2 | 78 × 122 × 0.5 | The diaphragm over each window. | Flat, two layers |
| `skinframe` | 2 | 78 × 122 × 3 | Clamps the skin to the pad with eight countersunk M3 screws. | Countersinks down |
| `bridge_left`, `bridge_right` | 1 each | 61 × 33 × 6 | Stands on the skin on two feet and carries that flank's three strings in V notches. | Flat |
| `saddle` | 1 | 142 × 194 × 24 | Split collar with two wings. The strings pass through its holes; the speaking length ends there. Its ears also grip the fin. | Wings down |
| `finclip` | 2 | 142 × 112 × 24 | Split collar whose two ears clamp the fin sheet; tightening them grips the tube. | Either way |
| `boot` | 1 | 176 × 176 × 54 | Hooks under the tube's bottom rim (mouth opening 92 mm). Six holes for the M5 eye-bolt tuners; a three-armed spider across the mouth takes the safety cord. | Plate down |

### Safety cord

![Mouth, from below](render_mouth.png)

- The M8 eye bolt passes down through the crown and is held by an M8 eye nut inside the pipe, so the
  crown hangs on the bolt.
- A cord runs down the middle of the bore, about 1.3 m, from that eye nut to an M5 eye bolt in the hub of
  the spider across the boot's mouth. The boot hangs on the cord, the tube sits in the boot's 40 mm
  sleeve, and the lantern sits on the tube in its 45 mm socket.
- Fit the cord hand-snug, with no more than about 10 mm of slack.
- The spider blocks about 12 % of the mouth; the strings are tuned to the pipe after assembly.
- Hand calculation: about 3 MPa of bending in the spider arms at rest and about 15 MPa under a
  five-times shock load, against roughly 45 MPa for PETG.

### Not yet verified

- No part has been printed; fits are nominal (0.3 mm radial clearance on the tube).
- Strength is by hand calculation only (peak bending stress about 4 MPa in the crown and boot).
- The safety cord has not been load-tested. Test it on the ground with the strings off before hanging.

## Bill of materials and cost

Only the tube price is looked up (Speedy Metals, November 2026); the rest are estimates.

| Item | Qty | Estimate |
| --- | --- | --- |
| 6061 round tube, 4 in OD × 1/8 in wall × 48 in | 1 | $60 |
| Shipping for the tube | | $20–40 |
| Ball-bearing fishing swivel, rated at least 50 kg | 1 | $5 |
| Paracord, about 4 m (hanging cord and safety cord) | 1 | $3 |
| M8 eye bolt about 40 mm, M8 eye nut, two large washers | 1 set | $7 |
| Nylon trimmer line, .130 in round, smallest spool | 1 | $8–12 |
| Music wire 0.8 mm, about 3 m | 1 | $6–8 |
| Crimp sleeves for the string ends | 12 | $5 |
| M5 eye bolt, 80 mm or longer, with nut and washer | 7 | $10 |
| Small extension spring, about 8 N/mm, rated 80 N | 2 | $4 |
| M3 × 8 countersunk self-tapping screw | 16 | $3 |
| M4 × 20 bolt with nut | 6 | $3 |
| Corrugated plastic sign board, 4 mm, 160 × 700 mm | 1 | $0–5 |
| PETG, about 0.8 kg | | $14–18 |
| **Total** | | **$148–183** |

With filament and common screws already on the shelf, take off about $20. Collecting the tube locally
takes off the shipping.

**A cheaper tube was considered and not adopted:** two 4 in × 24 in rigid aluminium duct sections from a
hardware store (about $12 the pair). The printed parts would accept a 4 in duct, but its wall is about a
tenth as thick, it has a snap seam and a slip joint that must be fixed and sealed, and a wall that thin
flexes at the pitches the pipe plays, which damps the resonance. Semi-rigid and flexible duct will not
work at all: they cannot carry the 0.6 kN of string tension.

## Open items

- [ ] Bench test one string on one skin beside a tube and a fan: does it start near 3 mph, and how loud?
- [ ] Compare a printed skin with drum film on that bench test.
- [ ] Print the lantern and one bridge first and check the fit on the tube and the skin clamping.
- [ ] Load-test the safety cord on the ground (strings off, lift by the top eye) before hanging.
- [ ] Check the swivel turns freely under about 5.5 kg at 3 mph with a 160 × 700 mm fin.

## Files

| What | Where |
| --- | --- |
| Model and evolutionary search | `columna.py` |
| Composition drawing | `render_composition.py` → `composition_<tag>.png` |
| Printed parts, checks, previews | `parts.py` → `stl/`, `parts_report.json`, `preview_*.png` |
| Blender renders (whole, head, bridge, foot, mouth) | `parts.py --render-export` → `render/*.stl`, then `render_blender.py` → `render_*.png` |
| Current design | `design_v4_lean.json` |
| Superseded: revision 3 (PET strings), revision 2 (6 ft), revision 1 (2.7–2.95 m) | `design_v3_vane.json`, `design_v2_*.json`, `design_v1_*.json` and their drawings |

## How to rerun

Run from this folder.

```bash
python columna.py --evolve --tag v4_lean --layout vane --length 1.2192 --tube 2 --lean --springs none
python render_composition.py v4_lean
python parts.py --preview --render-export
```

`--tube 2` pins the 4 in tube; `--lean` restricts the search to trimmer line and music wire. The saved
`design_v4_lean.json` then had an 8 N/mm spring added to the steel pair by hand (`spring_mode: steel`).
