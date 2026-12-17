"""
xfmr6_sym.py: 6-terminal centre-tapped stacked-ring transformer, IHP SG13G2 stack, openEMS.
Fixes the one-sided left ground frame asymmetry in xfmr6.py by enforcing a closed symmetric
halo guard ring (-x <-> +x symmetry) around the transformer.
usage: DOUT=185 python3 xfmr6_sym.py TAG PORT [res_xy res_z]
   PORT = 1..5 (P+,P-,VDD,S+,S-) ; 0 = geometry/mesh preview only
"""
import sys, os, numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS

tag = sys.argv[1]; port = int(sys.argv[2])
res_xy = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
res_z = float(sys.argv[4]) if len(sys.argv) > 4 else 1.5
Dout = float(os.environ.get('DOUT', 185)); W = float(os.environ.get('WID', 20)); GAP = 10.
EC = float(os.environ.get('ENDC', 1e-3))
o, g, i_ = Dout/2, GAP/2, Dout/2 - W
LEAD_W, LEAD_X, LL = 10.0, 15.0, 40.0
hw = LEAD_W/2
unit = 1e-6
z_si0, z_epi0, z_ox0, z_ox1 = -753.75, -3.75, 0.0, 17.73
tm1 = (6.43, 8.43); tm2 = (11.23, 14.23); zg = 1.5; air = 100.

def cring(s):
    pts = [(g, s*o), (o, s*o), (o, -s*o), (-o, -s*o), (-o, s*o), (-g, s*o), (-g, s*i_),
           (-i_, s*i_), (-i_, -s*i_), (i_, -s*i_), (i_, s*i_), (g, s*i_)]
    return np.array(pts).T

CSX = ContinuousStructure(); FDTD = openEMS(EndCriteria=EC, NrTS=3000000)
FDTD.SetGaussExcite(17.5e9, 17.5e9); FDTD.SetCSX(CSX)
FDTD.SetBoundaryCond(['PML_8']*4 + ['PEC', 'PML_8'])
mesh = CSX.GetGrid(); mesh.SetDeltaUnit(unit)

XMIN, XMAX = -(o+45), +(o+45)
YMIN, YMAX = -(o+85), +(o+75)
MARG = 110.
dom = [XMIN-MARG, XMAX+MARG, YMIN-MARG, YMAX+MARG]
sub = CSX.AddMaterial('Si', epsilon=11.9, kappa=2);  sub.AddBox([dom[0], dom[2], z_si0], [dom[1], dom[3], z_epi0], priority=1)
epi = CSX.AddMaterial('Epi', epsilon=11.9, kappa=5); epi.AddBox([dom[0], dom[2], z_epi0], [dom[1], dom[3], z_ox0], priority=1)
ox = CSX.AddMaterial('SiO2', epsilon=4.1);           ox.AddBox([dom[0], dom[2], z_ox0], [dom[1], dom[3], z_ox1], priority=1)
m2 = CSX.AddMaterial('TM2', kappa=3.03e7); m1 = CSX.AddMaterial('TM1', kappa=2.78e7)
via = CSX.AddMaterial('VIA', kappa=1.7e6)
gnd = CSX.AddMetal('GND')
xs = set([dom[0], dom[1]]); ys = set([dom[2], dom[3]])
def edges(x0, y0, x1, y1):
    xs.update([x0, x1]); ys.update([y0, y1])

m2.AddLinPoly(cring(-1), 2, tm2[0], tm2[1]-tm2[0], priority=10)
m1.AddLinPoly(cring(+1), 2, tm1[0], tm1[1]-tm1[0], priority=10)
for v in (o, i_, g): xs.update([v, -v]); ys.update([v, -v])
yb, yt = -(o+LL), o+LL
def box(mat, x0, y0, x1, y1, z0, z1, pr=10):
    mat.AddBox([x0, y0, z0], [x1, y1, z1], priority=pr); edges(x0, y0, x1, y1)

# primary leads (TM2) at bottom
box(m2, LEAD_X-hw, yb, LEAD_X+hw, -o, *tm2)          # P+
box(m2, -LEAD_X-hw, yb, -LEAD_X+hw, -o, *tm2)        # P-
# primary centre tap (TM2) at top
box(m2, -hw, o, hw, yt, *tm2)
# secondary leads (TM1) at top
box(m1, LEAD_X-hw, o, LEAD_X+hw, yt, *tm1)           # S+
box(m1, -LEAD_X-hw, o, -LEAD_X+hw, yt, *tm1)         # S-
# secondary centre tap (TM1) at bottom -> via column to ground sheet
box(m1, -hw, yb, hw, -o, *tm1)
box(via, -hw, yb, hw, yb+LEAD_W, zg, tm1[0])

# Closed symmetric halo guard ring + symmetric port islands at z=zg
for (x0, y0, x1, y1) in [
    (-35, -(o+85), 35, -(o+25)),           # symmetric bottom island
    (-35, o+25, 35, o+75),                 # symmetric top island
    (-(o+45), -(o+85), -(o+35), o+75),     # left strip
    (o+35, -(o+85), o+45, o+75),           # symmetric right strip
    (-(o+45), o+65, o+45, o+75),           # full symmetric top strip
    (-(o+45), -(o+85), o+45, -(o+75)),     # full symmetric bottom strip
]:
    gnd.AddBox([x0, y0, zg], [x1, y1, zg], priority=5); edges(x0, y0, x1, y1)

ports = {1: ('P+',  (LEAD_X-hw, yb, LEAD_X+hw, yb+LEAD_W), tm2[0]),
         2: ('P-',  (-LEAD_X-hw, yb, -LEAD_X+hw, yb+LEAD_W), tm2[0]),
         3: ('VDD', (-hw, yt-LEAD_W, hw, yt), tm2[0]),
         4: ('S+',  (LEAD_X-hw, yt-LEAD_W, LEAD_X+hw, yt), tm1[0]),
         5: ('S-',  (-LEAD_X-hw, yt-LEAD_W, -LEAD_X+hw, yt), tm1[0])}
P = {}
for n, (nm, r, ztop) in ports.items():
    P[n] = FDTD.AddLumpedPort(n, 50, [r[0], r[1], zg], [r[2], r[3], ztop], 'z', 1.0 if n == port else 0.0, priority=20)
    edges(*r)

def merge(lines, keep, tol):
    lines = sorted(set(np.round(lines, 6))); out = []
    keep = set(np.round(keep, 6))
    for v in lines:
        if out and v-out[-1] < tol and not (v in keep and out[-1] in keep):
            if v in keep: out[-1] = v
            continue
        out.append(v)
    return np.array(out)

def axis_lines(req, lo, hi):
    req = np.array(sorted(req))
    fine = np.arange(req.min()-10, req.max()+10+1e-9, res_xy)
    return merge(np.concatenate([req, fine, [lo, hi]]), req, 0.45*res_xy)

xl = axis_lines(xs, dom[0], dom[1]); yl = axis_lines(ys, dom[2], dom[3])
mesh.AddLine('x', xl); mesh.AddLine('y', yl)
mesh.SmoothMeshLines('x', 40, 1.4); mesh.SmoothMeshLines('y', 40, 1.4)
core = [0, zg, 3.1, 4.8, tm1[0], 7.43, tm1[1], 9.83, tm2[0], 12.73, tm2[1], 16.0, z_ox1]
def grow(z0, zend, d0, r, sign):
    out = []; z = z0; d = d0
    while (z-zend)*sign < 0:
        z += sign*d; d *= r; out.append(min(z, zend) if sign > 0 else max(z, zend))
    return out
below = grow(z_ox0, z_epi0, res_z, 1.0, -1) + grow(z_epi0, z_si0, 3.0, 1.45, -1)
above = grow(z_ox1, z_ox1+air, res_z, 1.35, +1)
zl = sorted(set(core+below+above+[z_epi0, z_si0, z_ox1+air]))
mesh.AddLine('z', zl)
nc = len(mesh.GetLines('x'))*len(mesh.GetLines('y'))*len(mesh.GetLines('z'))
print('cells:', nc, 'nx,ny,nz', len(mesh.GetLines('x')), len(mesh.GetLines('y')), len(mesh.GetLines('z')), flush=True)
if port == 0: sys.exit()
Path = os.path.abspath(f'sim_{tag}_p{port}')
FDTD.Run(Path, cleanup=True, verbose=1)
f = np.linspace(0.5e9, 60e9, 296)
for n in P: P[n].CalcPort(Path, f)
inc = P[port].uf_inc
S = np.array([P[n].uf_ref/inc for n in sorted(P)])
np.savez(f'{Path}/Scol_{tag}_p{port}.npz', f=f, S=S, port=port)
print('done', tag, port)
