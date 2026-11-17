"""T3A flat plate: x in [0, 1.6], upstream symmetry x in [-0.3, 0], height 0.5, 110 cells along the plate (gx = 6),
first cell 4e-5 (y+ < 1 at Re = 3.6e5 per m).  Usage: python t3a_mesh.py simulations/GEOM/mesh"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "flowpro-mesh", "scripts"))  # geo2d.py
from geo2d import Geometry
out = sys.argv[1]; ny = 50; y1 = 4e-5; H = 0.5
os.makedirs(out, exist_ok=True)
def first_cell(g, n, H):
    r = g ** (1.0 / (n - 1)); return H * (r - 1) / (r**n - 1) if r != 1 else H / n
lo, hi = 1.0, 1e8
for _ in range(200):
    mid = (lo * hi) ** 0.5
    lo, hi = (mid, hi) if first_cell(mid, ny, H) > y1 else (lo, mid)
gy = lo
print(f"ny = {ny}, gy = {gy:.4g}, first cell {first_cell(gy, ny, H):.3g}")
g = Geometry(block_triangles=False)
v = [g.vertex(-0.3, 0), g.vertex(0, 0), g.vertex(1.6, 0), g.vertex(1.6, H), g.vertex(0, H), g.vertex(-0.3, H)]
g.block([v[0], v[1], v[4], v[5]], 12, ny, 0.1, gy, types=(-4, 0, -4, -2), ale=(0, 0, 0, 0))
g.block([v[1], v[2], v[3], v[4]], 110, ny, 6, gy, types=(-1, -3, -4, 0), ale=(0, 0, 0, 0))
g.save(os.path.join(out, "geometry.geo2d"))
