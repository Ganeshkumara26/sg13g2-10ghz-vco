#!/usr/bin/env python3
"""
tail_spiral_em_sym.py: 2-port OpenEMS FDTD extraction of the Class-F2 tail spiral inductor
in the IHP SG13G2 layer stack with hollow perimeter ground ring (NO solid PEC sheet under coil).
"""

import sys, os, numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
_scripts_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts')
if os.path.isdir(_scripts_dir) and _scripts_dir not in sys.path:
    sys.path.insert(0, _scripts_dir)
try:
    from vco_layout import spiral_shapes, SPIRAL, LEAD_W
except ImportError:
    LEAD_W = 10.0
    SPIRAL = dict(cx=165.0, cy=-150.0, h0=41.0, w=8.0, p=12.0, nlegs=11)

    def _spiral_path(cx, cy, h0, p, nlegs, **_):
        pts = [(cx - h0, cy), (cx - h0, cy - h0)]
        dirs = ['E', 'N', 'W', 'S']
        xl, xr, yb, yt = cx - h0, cx + h0, cy - h0, cy + h0
        x, y = cx - h0, cy - h0
        for n in range(nlegs - 1):
            d = dirs[n % 4]
            if d == 'E':
                x = xr
            elif d == 'N':
                y = yt
            elif d == 'W':
                xl += p
                x = xl
            else:
                yb += p
                y = yb
                xr -= p
                yt -= p
            pts.append((x, y))
        return pts

    def spiral_shapes(sp=SPIRAL):
        w = sp['w']
        pts = _spiral_path(**sp)
        rects = []
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            x0, x1 = sorted((xa, xb))
            y0, y1 = sorted((ya, yb))
            rects.append((x0 - w / 2, y0 - w / 2, x1 + w / 2, y1 + w / 2))
        return pts, rects

tag = sys.argv[1] if len(sys.argv) > 1 else 'tail_spiral_sym'
port = int(sys.argv[2]) if len(sys.argv) > 2 else 0
res_xy = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
res_z = float(sys.argv[4]) if len(sys.argv) > 4 else 1.5

unit = 1e-6
z_si0, z_epi0, z_ox0, z_ox1 = -753.75, -3.75, 0.0, 17.73
tm1 = (6.43, 8.43)
tm2 = (11.23, 14.23)
zg = 1.5
air = 80.0

CSX = ContinuousStructure()
FDTD = openEMS(EndCriteria=1e-3, NrTS=2000000)
FDTD.SetGaussExcite(30e9, 30e9)
FDTD.SetCSX(CSX)
FDTD.SetBoundaryCond(['PML_8']*4 + ['PEC', 'PML_8'])
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(unit)

sp = SPIRAL
cx, cy, h0 = sp['cx'], sp['cy'], sp['h0']
MARG = 80.0
dom = [cx - h0 - MARG, cx + h0 + MARG, cy - h0 - MARG - 40.0, cy + h0 + MARG]

sub = CSX.AddMaterial('Si', epsilon=11.9, kappa=2.0)
sub.AddBox([dom[0], dom[2], z_si0], [dom[1], dom[3], z_epi0], priority=1)
epi = CSX.AddMaterial('Epi', epsilon=11.9, kappa=5.0)
epi.AddBox([dom[0], dom[2], z_epi0], [dom[1], dom[3], z_ox0], priority=1)
ox = CSX.AddMaterial('SiO2', epsilon=4.1)
ox.AddBox([dom[0], dom[2], z_ox0], [dom[1], dom[3], z_ox1], priority=1)

m2 = CSX.AddMaterial('TM2', kappa=3.03e7)
m1 = CSX.AddMaterial('TM1', kappa=2.78e7)
via = CSX.AddMaterial('VIA2', kappa=1.7e6)
gnd = CSX.AddMetal('GND')

xs = set([dom[0], dom[1]])
ys = set([dom[2], dom[3]])

def edges(x0, y0, x1, y1):
    xs.update([x0, x1])
    ys.update([y0, y1])

pts, rects = spiral_shapes(sp)
for r in rects:
    m2.AddBox([r[0], r[1], tm2[0]], [r[2], r[3], tm2[1]], priority=10)
    edges(*r)

hw = LEAD_W / 2.0
bx, by = pts[-1]

# Lead from outer edge to port 1 (TAIL)
p1_box = [cx - h0 - 30.0 - hw, cy - hw, cx - h0, cy + hw]
m2.AddBox([p1_box[0], p1_box[1], tm2[0]], [p1_box[2], p1_box[3], tm2[1]], priority=10)
edges(*p1_box)

# Underpass from inner turn (TM1) to port 2 (TSRC)
p2_y_end = cy - h0 - 25.0
m1.AddBox([bx - hw, p2_y_end, tm1[0]], [bx + hw, by + hw, tm1[1]], priority=10)
via.AddBox([bx - hw, by - hw, tm1[1]], [bx + hw, by + hw, tm2[0]], priority=10)
edges(bx - hw, p2_y_end, bx + hw, by + hw)

# Hollow Perimeter Ground Ring at z=zg (NO metal beneath the spiral itself)
gx0, gx1 = dom[0] + 15.0, dom[1] - 15.0
gy0, gy1 = dom[2] + 15.0, dom[3] - 15.0
ring_w = 15.0
for r in [
    (gx0, gy0, gx1, gy0 + ring_w),              # bottom strip
    (gx0, gy1 - ring_w, gx1, gy1),              # top strip
    (gx0, gy0, gx0 + ring_w, gy1),              # left strip
    (gx1 - ring_w, gy0, gx1, gy1),              # right strip
    (gx0, cy - hw, p1_box[0] + LEAD_W, cy + hw),# P1 ground return finger
    (bx - hw, gy0, bx + hw, p2_y_end + LEAD_W), # P2 ground return finger
]:
    gnd.AddBox([r[0], r[1], zg], [r[2], r[3], zg], priority=5)
    edges(*r)

ports = {
    1: ('TAIL', (p1_box[0], p1_box[1], p1_box[0] + LEAD_W, p1_box[3]), tm2[0]),
    2: ('TSRC', (bx - hw, p2_y_end, bx + hw, p2_y_end + LEAD_W), tm1[0])
}

P = {}
for n, (nm, r, ztop) in ports.items():
    P[n] = FDTD.AddLumpedPort(n, 50.0, [r[0], r[1], zg], [r[2], r[3], ztop], 'z', 1.0 if n == port else 0.0, priority=20)
    edges(*r)

def merge(lines, keep, tol):
    lines = sorted(set(np.round(lines, 6)))
    out = []
    keep = set(np.round(keep, 6))
    for v in lines:
        if out and v - out[-1] < tol and not (v in keep and out[-1] in keep):
            if v in keep:
                out[-1] = v
            continue
        out.append(v)
    return np.array(out)

def axis_lines(req, lo, hi):
    req = np.array(sorted(req))
    fine = np.arange(req.min()-10, req.max()+10+1e-9, res_xy)
    return merge(np.concatenate([req, fine, [lo, hi]]), req, 0.45*res_xy)

xl = axis_lines(xs, dom[0], dom[1])
yl = axis_lines(ys, dom[2], dom[3])
mesh.AddLine('x', xl)
mesh.AddLine('y', yl)
mesh.SmoothMeshLines('x', 40, 1.4)
mesh.SmoothMeshLines('y', 40, 1.4)

core_z = [0, zg, tm1[0], tm1[1], tm2[0], tm2[1], z_ox1]
def grow(z0, zend, d0, r, sign):
    out = []; z = z0; d = d0
    while (z - zend) * sign < 0:
        z += sign * d; d *= r
        out.append(min(z, zend) if sign > 0 else max(z, zend))
    return out

below = grow(z_ox0, z_epi0, res_z, 1.0, -1) + grow(z_epi0, z_si0, 4.0, 1.45, -1)
above = grow(z_ox1, z_ox1 + air, res_z, 1.35, +1)
zl = sorted(set(core_z + below + above + [z_epi0, z_si0, z_ox1 + air]))
mesh.AddLine('z', zl)

nc = len(mesh.GetLines('x')) * len(mesh.GetLines('y')) * len(mesh.GetLines('z'))
print(f"[TAIL_SPIRAL_SYM] Cells: {nc} ({len(mesh.GetLines('x'))}x{len(mesh.GetLines('y'))}x{len(mesh.GetLines('z'))})", flush=True)

if port == 0:
    print("[TAIL_SPIRAL_SYM] Preview mode finished.")
    sys.exit(0)

sim_dir = os.path.abspath(f'sim_{tag}_p{port}')
FDTD.Run(sim_dir, cleanup=True, verbose=1)

f = np.linspace(0.5e9, 40e9, 201)
for n in P:
    P[n].CalcPort(sim_dir, f)

inc = P[port].uf_inc
S = np.array([P[n].uf_ref / inc for n in sorted(P)])
np.savez(f'{sim_dir}/Scol_{tag}_p{port}.npz', f=f, S=S, port=port)
print('done', tag, port)
