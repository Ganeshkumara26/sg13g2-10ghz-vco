import itertools, os, sys
import numpy as np

_scripts_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts')
if os.path.isdir(_scripts_dir) and _scripts_dir not in sys.path:
    sys.path.insert(0, _scripts_dir)

try:
    from vco_layout import spiral_path
except ImportError:
    def spiral_path(cx, cy, h0, p, nlegs, **_):
        """Centre-line vertices of a square spiral, clockwise inward."""
        pts = [(cx - h0, cy)]
        x, y = cx - h0, cy - h0
        pts.append((x, y))
        dirs = ['E', 'N', 'W', 'S']
        xl, xr, yb, yt = cx - h0, cx + h0, cy - h0, cy + h0
        for n in range(nlegs - 1):
            d = dirs[n % 4]
            if d == 'E':
                x = xr
            elif d == 'N':
                y = yt
            elif d == 'W':
                xl += p; x = xl
            else:
                yb += p; y = yb
                xr -= p; yt -= p
            pts.append((x, y))
        return pts
mu0=4e-7*np.pi
def F(z,d): return z*np.arcsinh(z/d)-np.sqrt(z*z+d*d)
def Mpar(a1,a2,b1,b2,d):
    # mutual of two parallel filaments along same axis, intervals [a1,a2],[b1,b2], separation d (m)
    return mu0/(4*np.pi)*(F(a2-b1,d)+F(a1-b2,d)-F(a2-b2,d)-F(a1-b1,d))
def Lself(l,w,t): return mu0/(2*np.pi)*l*(np.log(2*l/(w+t))+0.5+0.2235*(w+t)/l)
def spiralL(sp,t=3e-6):
    pts=np.array(spiral_path(**sp))*1e-6; w=sp['w']*1e-6
    segs=[]
    for a,b in zip(pts[:-1],pts[1:]):
        d=b-a; ax=0 if abs(d[0])>0 else 1; sgn=np.sign(d[ax]); segs.append((a,b,ax,sgn))
    L=0
    for i,(a,b,ax,s) in enumerate(segs):
        L+=Lself(abs(b[ax]-a[ax]),w,t)
    for i,j in itertools.combinations(range(len(segs)),2):
        a1,b1,ax1,s1=segs[i]; a2,b2,ax2,s2=segs[j]
        if ax1!=ax2: continue
        o=1-ax1; d=abs(a1[o]-a2[o]); 
        if d==0: continue
        m=Mpar(min(a1[ax1],b1[ax1]),max(a1[ax1],b1[ax1]),min(a2[ax1],b2[ax1]),max(a2[ax1],b2[ax1]),d)
        L+=2*s1*s2*m
    return L, sum(np.abs(b-a).sum() for a,b,_,_ in segs)
if __name__=='__main__':
    for h0 in (41,46,51):
        for nl in (9,11,13,15):
            sp=dict(cx=0,cy=0,h0=h0,w=8,p=12,nlegs=nl)
            L,l=spiralL(sp); print(h0,nl,"L=%.0f pH len=%.0f um  R(dc)=%.2f"%(L*1e12,l*1e6,l/(3.03e7*8e-6*3e-6)))
