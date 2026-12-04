# CycloidalDriveLab

CycloidalDriveLab is an offline-first parametric mechanical-math studio and
3D-printable CAD kit for a mathematically verified 10:1 cycloidal speed reducer.  It is built
as an educational bench model: the browser page explains the moving geometry,
while the Python generator emits watertight binary STL files and an audit JSON.

Nothing in this repository submits, deploys, registers, uploads, or enters any
contest.  The source snapshot is published on GitHub.  Any printed parts are
demonstration parts, not load-rated machine components.

## Verified reducer

- Stationary ring pins: N_pins = 11
- Cycloidal disk lobes: N_lobes = 10
- Exact signed reduction: output_angle = -input_angle / N_lobes = -input_angle / 10
- Pin pitch-circle radius: R = 36.0 mm
- Ring-pin radius: r_p = 3.0 mm
- Eccentricity: e = 2.0 mm
- Pin-to-lobe print clearance: 0.25 mm
- Output pins: 5 pins, diameter 6.0 mm, orbit radius 20.0 mm
- Output-pin bore diameter: D_out_pin + 2e + 0.30 mm = 10.30 mm

In the disk frame, the center locus of one fixed ring pin is the exact offset
epitrochoid seed curve:

```text
x(t) = R cos(t) - e cos(N_pins t)
y(t) = R sin(t) - e sin(N_pins t)
dx/dt = -R sin(t) + e N_pins sin(N_pins t)
dy/dt =  R cos(t) - e N_pins cos(N_pins t)
```

The printable disk boundary is `(x, y) + n_in * (r_p + 0.25 mm)`, where
`n_in = (-dy/dt, dx/dt) / hypot(dx/dt, dy/dt)` is the inward normal.  The
no-undercut guard is `e * N_pins < R`; here `2.0 * 11 = 22.0 mm < 36.0 mm`,
leaving a 14.0 mm margin.

## Files

```text
index.html                         offline interactive canvas studio
styles.css                         local studio styling
src/cycloidal-math.js              reducer equations, contact audit, SHA-256
src/app.js                         animation, controls, 30-second Judge Demo
cad/generate_cycloidal.py          pure-stdlib parametric STL generator
cad/cycloidal_ring_housing_11p.stl stationary 11-pin housing with flat base
cad/cycloidal_disk_10lobe.stl      10-lobe disk with compensated bores
cad/cycloidal_eccentric_cam.stl    exact 2.0 mm eccentric cam and thumb dial
cad/cycloidal_output_carrier.stl   5-pin output carrier with axial spacer ring
cad/dimensions.json                machine-readable design and collision audit
tests/test_suite.py                stdlib verification suite
INSTRUCTABLES_WORKSHEET.md         student worksheet with real-photo placeholders
```

## Run locally

No package manager, CDN, account, server framework, or network service is
required.  Open `index.html` in a browser, or serve the folder with any local
static-file server.  The page's content security policy sets `connect-src` to
`none`.

Regenerate the CAD kit:

```bash
python3 cad/generate_cycloidal.py
```

Run the complete verification suite:

```bash
python3 -m unittest discover -s tests -v
```

The suite checks exact binary STL lengths, degenerate triangles, watertight
manifold edges, single-shell connectivity, zero z minimum, real bed contact,
zero over-45-degree overhang area, oriented normals, positive signed volumes,
the exact 10:1 signed ratio, the no-undercut inequality, cam eccentricity,
output-bore inscribed-radius compensation, zero overlaps across 360 poses, the
defined axial assembly stack, offline hygiene, privacy hygiene, and neutral git
metadata.  Browser smoke tests are opt-in and do not run by default.

Current generated-audit values are:

- Minimum ring-pin-to-lobe clearance across 360 poses: 0.247848 mm
- Minimum output-pin-to-bore clearance across 360 poses: 0.150000 mm
- Ring housing: 6400 triangles, 320084 bytes
- Cycloidal disk: 7508 triangles, 375484 bytes
- Eccentric cam: 2300 triangles, 115084 bytes
- Output carrier: 3264 triangles, 163284 bytes

The ring-pin clearance is slightly below the ideal 0.25 mm offset because the
smooth curve is represented by a finite printable polygon.  It remains positive
with zero overlap in every audited pose.

## Printing notes

- Material: PLA or PETG
- Layer height: 0.20 mm
- First layer: 0.24 mm
- Nozzle: 0.40 mm
- Perimeters: 4
- Top solid layers: 5
- Bottom solid layers: 4
- Infill: 35 percent
- Brim: 3 mm if bed adhesion is uncertain
- Orientation: use the exported flat orientation; no support material is intended
- Eccentric cam print orientation: dial flat on the build plate, with the part inverted relative to assembly
- Output carrier print orientation: pins and spacer ring upward, then flipped during assembly

Do not rescale the STL files.  The central bore and five output-pin bores use
inscribed-bore compensation: each regular polygon's flats remain tangent to the
specified ideal circle instead of cutting inside it.  The output bores are sized
by diameter as `D_out_pin + 2e + 0.30 mm`, giving 0.15 mm theoretical radial
clearance after the eccentric wobble is included.

## Defined assembly stack

The CAD frame places the housing floor top at z = 2 mm and the housing top deck
at z = 9 mm.  The disk occupies z = 2 to 7 mm.  The eccentric cam shoulder seats
on the housing floor at z = 2 mm and the cam cylinder occupies z = 2 to 8 mm.

The output carrier is flipped after printing.  Its 1.5 mm outer spacer ring
seats on the housing top deck, placing the carrier plate underside at z = 10.5
mm and the pin tips at z = 2.5 mm.  The pins therefore engage 4.5 mm of the
disk thickness and retain 0.5 mm end clearance above the housing floor.  Gravity
seats the carrier.  Once the input part is installed, the thumb dial captures
the carrier center hole with 1.5 mm lift clearance, and the pins still keep
3.0 mm engagement at that full lift.  The input shaft ends 0.4 mm inside the
housing floor bore rather than protruding below the housing.  These datums and
all radial clearances are machine-audited in `cad/dimensions.json`.

Assembly order:

1. Place the ring housing flat on a bench.  Lower the cycloidal disk into the
   pin ring until its underside seats on the housing floor.
2. Flip the output carrier so its pins and spacer ring point downward.  Align
   the five pins with the five disk bores and lower the carrier vertically
   until the spacer ring seats on the housing top deck.
3. Insert the input shaft tip first through the carrier center hole.  Rotate
   the input part and disk gently until the eccentric cam follows the disk
   center bore, then lower the cam shoulder onto the housing floor.
4. Turn the scalloped thumb dial by hand.  The carrier should rotate in the
   opposite direction at one tenth of the input rate.  If anything rubs, stop
   and inspect print fit rather than forcing the parts.

The regression suite rebuilds this assembly from the shipped STL meshes,
places the moving parts at representative kinematic poses, and checks the
non-horizontal triangle surfaces for zero unintended 3D intersections.  It
also checks the mesh-derived axial datums, carrier center hole, dial capture
overlap, pin-tip clearance, and recessed shaft end.  `dimensions.json` is
canonically rounded before serialization so the audited artifacts reproduce
byte-for-byte across current Python versions.

## Safety and scope

This is a mathematics and mechanism demonstrator.  Printed plastic cycloidal
parts can pinch fingers, wear quickly, crack under torque, or loosen small
pieces.  Use eye protection and adult supervision for printing, assembly, and
any motorized motion.  These files are not load-rated machine components and
must not be used in a robot joint, vehicle, lifting device, or power train
without independent engineering review.
