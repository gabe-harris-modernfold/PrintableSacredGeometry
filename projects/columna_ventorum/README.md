# Columna Ventorum: a strung aluminium pipe wind harp

One aluminium tube hangs from a hook 15 ft up. Six strings run its length outside the wall, and their
vibration is fed into the air inside the pipe. Sibling of [Liber Ventorum](../liber_ventorum/README.md)
(its Concept D, one strung tube instead of twelve). Started 2026-11-16.

**Status: revision 3. The tube is 4 in × 4 ft, and the printed parts are modelled as STLs.** Nothing has
been printed, bought or bench-tested. Acoustic numbers come from a model, not a measurement.

| | |
| --- | --- |
| ![Whole instrument](preview_whole.png) | ![Head](preview_head.png) |
| ![Head from the flank](preview_head_flank.png) | ![Foot](preview_foot.png) |

## The brief (user, 2026-11-16)

- An aluminium tube with 4–6 strings running vertically along it, sending their vibration into the pipe.
- Deep resonance, and theta-range (4–8 Hz) rhythms.
- A tone should start at a 3 mph wind.
- Hangs from a hook about 15 ft up.
- The tube must be a common stock size, easy and reasonable to buy. The user chose **4 in diameter**,
  first at 6 ft, then **4 ft** (final).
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
   times the wind speed, which is what makes a 3 mph start possible. There the air runs along the wall,
   so the string shakes toward and away from the wall: the direction that pushes a bridge into a skin.
5. **A tail fin turns the pipe to the wind.** ◐ All six strings then sit on the flanks, three a side, as
   left/right mirror pairs that see the same air.
6. **Theta comes from detuned pairs.** ● The two strings of a mirror pair are tuned 0.5–2 Hz apart and
   beat against each other. On harmonic *n* the beat is *n* times the detune.
7. **Pitch follows the wind.** ● Frequency ≈ 0.19 × air speed ÷ string diameter, so thick strings give
   the low voice and a thin pair speaks first in light air.
8. **String tension holds the stack together.** The strings pull the crown down and the boot up, clamping
   lantern, tube and boot between them (about 0.55 kN). Nothing is drilled or glued.

## The design: 4 in × 4 ft, wind-vaned (`design_v3_vane.json`)

Tube: 6061 round tube, 4 in OD × 1/8 in wall × 48 in, used as bought. It hangs on about 1.95 m of line,
which puts the open mouth 1.4 m off the ground.

| Pair | Angle from the upwind line | Gap to wall | String | Detune within the pair | Tension |
| --- | --- | --- | --- | --- | --- |
| A | ±50° | 15 mm | PET monofilament 3.0 mm | 2.0 Hz | 122 / 130 N |
| B | ±70° | 27 mm | music wire 1.0 mm | 0.5 Hz | 79 / 80 N |
| C | ±90° | 39 mm | PET monofilament 2.2 mm | 0.8 Hz | 67 / 69 N |

Speaking length 919 mm. All six are tuned near 62 Hz.

Model results (site wind averaging 6.7 mph):

| | 4 ft (this design) | 6 ft (revision 2) |
| --- | --- | --- |
| Lowest pipe mode | 62 Hz | 45 Hz |
| Pipe modes are spaced | 124 Hz apart | 91 Hz apart |
| Sounding time | 95 % | 93 % |
| At 3 mph | every modelled state, about 26 dBA | 83 % of states, 26 dBA |
| Time with a 4–8 Hz beat | 45 % | 53 % |
| Sound below middle C | 44 % | 53 % |
| Mean level at 1 m | 43 dBA | 45 dBA |
| Hanging mass | about 6 kg | 7.5 kg |

Voice against wind speed:

| Wind | Level at 1 m | Centre of the sound |
| --- | --- | --- |
| 2.8 mph | 23 dBA | 135 Hz |
| 4.5 mph | 36 dBA | 197 Hz |
| 6.7 mph | 46 dBA | 311 Hz |
| 8.9 mph | 50 dBA | 373 Hz |
| 11 mph | 53 dBA | 403 Hz |
| 18 mph | 66 dBA | 595 Hz |

![Composition and wind response](composition_v3_vane.png)

### What the model says plainly

- **The shorter pipe is less deep.** Its lowest mode is 62 Hz, not 45, and less of the sound falls below
  middle C (44 % against 53 %). The 6 ft row is from before the printed chamber was added to the model,
  so the comparison is approximate.
- **The voice climbs with the wind** (item 7). No tuning changes that.
- **At 3 mph the tone is faint**: about 26 dBA at 1 m, audible beside the mouth on a quiet day.
- **Absolute levels are order-of-magnitude, about ±10 dB.** The share of string power that reaches the
  pipe (`KAPPA0`, 15 %) and the derating for gusty wind (`AMP_DERATE`, 0.3) are assumptions.
- **Sensitivity:**
  - Halve the derating: sounding at 3 mph falls from 100 % to 33 % of states.
  - Halve the lock-in width: theta falls from 45 % to 27 %.
  - Vane error of ±20°: theta falls to 1 %. The fin and swivel must hold the pipe within about 10°.
- **Tension balance is not needed.** The strings' pull is centred 20 mm upwind of the axis; the tube bows
  by tens of microns under it. (An earlier note in the conversation said balance mattered; it was wrong.)

### Model limits

- Flow round the tube is potential flow scaled to a 1.45× flank peak, with a silent wake beyond 95–115°.
  No turbulence, no string-to-string wake interference, no effect of the fin on the flank flow.
- Lock-in is a 6 % band (as in Liber Ventorum); string amplitude is the Skop–Griffin fit, derated.
- The skins and bridges are not modelled as structures; coupling is one number.
- String data (damping, expansion, creep) are handbook estimates, not measured on the actual stock.

## Printed parts (`parts.py` → `stl/`)

All parts are watertight single bodies and fit the 320 mm bed (checked by reloading each STL). About
0.9 kg of PETG in total. STLs are saved in print orientation; none needs support.

| Part | Copies | Size (mm) | What it does | Print as saved |
| --- | --- | --- | --- | --- |
| `lantern` | 1 | 110 × 125 × 176 | Slips 45 mm over the tube top. Its chamber carries a vesica-shaped skin window (60 × 104 mm) on a flat pad on each flank. | Closed end down |
| `crown` | 1 | 184 × 184 × 36 | The closed end of the air column. Six string anchor holes, a groove that takes the lantern wall, a key at the rear. | Underside down, ribs up |
| `roof` | 1 | 200 × 200 × 98 | Rain roof over the anchors; a 48° cone clamped by the hanging rod. | Rim down |
| `bridge_left`, `bridge_right` | 1 each | 61 × 33 × 6 | Stands on the skin on two feet and carries that flank's three strings in V notches. | Flat |
| `skinframe` | 2 | 78 × 122 × 3 | Clamps the skin film to the pad with eight countersunk M3 screws. | Countersinks down |
| `saddle` | 1 | 142 × 194 × 24 | Split collar with two wings. The strings pass through its holes; the speaking length ends there. Its ears also grip the fin. | Wings down |
| `finclip` | 2 | 142 × 112 × 24 | Split collar whose two ears clamp the fin sheet; tightening them grips the tube. | Either way |
| `boot` | 1 | 176 × 176 × 54 | Hooks under the tube's bottom rim (mouth opening 92 mm). Six M5 eye bolts take the turnbuckles; a three-armed spider across the mouth takes the safety line. | Plate down |

Design choices worth knowing:

- **Skin windows are vesicas** so the lantern prints either way up with no bridging, and the flat pad
  lets a film be clamped flat.
- **Each flank has one skin and one bridge for its three strings**, like a banjo. The two strings of a
  beating pair are on opposite flanks, so they never share a bridge.
- **The strings bend toward the skin above the bridge** (4–8 mm over 78 mm), which presses the bridge on
  with about 5–10 % of each string's tension.
- **At the foot, string A bends outward and B and C inward** below the saddle, so every string bears on
  its hole and the eye bolts clear the boot's sleeve.

### Safety line

![Mouth, from below](preview_mouth.png)

String tension is what clamps the stack, so a second load path holds it if every string goes slack:

- The M8 hanging rod passes through the roof and crown and ends in a second eye nut inside the pipe, so
  the crown and roof hang on the rod.
- A line runs down the middle of the bore, about 1.3 m, from that eye nut to an M5 eye bolt in the hub of
  a three-armed spider across the boot's mouth. The boot hangs on the line, the tube sits in the boot's
  40 mm sleeve, and the lantern sits on the tube in its 45 mm socket.
- Fit the line hand-snug, with no more than about 10 mm of slack, so nothing can lift out of its socket.
- The spider blocks about 12 % of the mouth. That lowers the pipe's pitch slightly; the strings are tuned
  to the pipe after assembly, so it needs no correction.
- Hand calculation: the parts below the crown weigh about 4 kg. That puts about 3 MPa of bending in the
  spider arms at rest and about 15 MPa under a five-times shock load, against roughly 45 MPa for PETG.

### Not yet verified

- No part has been printed; fits are nominal (0.3 mm radial clearance on the tube).
- Strength is by hand calculation only (peak bending stress about 4 MPa in the crown and boot).
- The safety line has not been load-tested. Test it on the ground with the strings off before hanging.

## Hardware to buy

- 6061 round tube, 4 in OD × 1/8 in wall × 48 in
- Ball-bearing swivel rated ≥ 50 kg; about 2 m of line or chain; shackle
- M8 threaded rod about 160 mm, two M8 eye nuts (one above the roof, one inside the pipe), two large
  washers
- Safety line: about 1.5 m of 2 mm stainless wire rope with crimps, or 2–3 mm UHMWPE cord
- PET monofilament 3.0 mm and 2.2 mm (trellis wire), music wire 1.0 mm; crimp sleeves or ferrules
- Seven M5 eye bolts with nuts and washers (six for the strings, one for the safety line); six small turnbuckles; six extension springs (about 5 N/mm for
  the PET strings, about 20 N/mm for the steel pair)
- Sixteen M3 × 8 countersunk self-tapping screws; six M4 × 20 bolts with nuts
- Skin: drum-head polyester film, two pieces 80 × 125 mm
- Tail fin: 3 mm rigid sheet, 160 × 700 mm

## Open items

- [ ] Bench test one string on one skin beside a tube and a fan: does it start near 3 mph, and how loud?
      This replaces the two assumed numbers.
- [ ] Print the lantern and one bridge first and check the fit on the tube and the skin clamping.
- [ ] Load-test the safety line on the ground (strings off, lift by the top eye) before hanging.
- [ ] Check the swivel turns freely under about 6 kg at 3 mph with a 160 × 700 mm fin.
- [ ] Measure damping and thermal drift of the actual PET stock.
- [ ] Decide whether to accept the climbing pitch or try thicker strings.

## Files

| What | Where |
| --- | --- |
| Model and evolutionary search | `columna.py` |
| Composition drawing | `render_composition.py` → `composition_<tag>.png` |
| Printed parts, checks, previews | `parts.py` → `stl/`, `parts_report.json`, `preview_*.png` |
| Blender renders (whole, head, bridge, foot, mouth) | `parts.py --render-export` → `render/*.stl`, then `render_blender.py` → `render_*.png` |
| Current design | `design_v3_vane.json` |
| Diameter comparison at 6 ft | `tube_sizes.py` → `tube_sizes_6ft.json` |
| Superseded: revision 2 (6 ft) and revision 1 (2.7–2.95 m) | `design_v2_*.json`, `design_v1_*.json` and their drawings |

## How to rerun

Run from this folder.

```bash
python columna.py --check --layout vane --length 1.2192 --tube 2
python columna.py --evolve --tag v3_vane --layout vane --length 1.2192 --tube 2
python render_composition.py v3_vane
python parts.py --preview
```

`--tube 2` pins the 4 in tube. Since revision 3 the model includes the lantern's 128 mm of extra air
column, so re-running the revision 1 and 2 commands gives slightly different numbers from those recorded.
