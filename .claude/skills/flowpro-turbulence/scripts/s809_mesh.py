"""S809 airfoil (chord 1, leading edge at (0, 0)) - structured C-mesh of thin blocks for RANS.

MeshGenerator2D blocks have straight (or arc) faces only, so the mesh is built of one block per segment of the
"C" curve  outlet -> wake cut (lower side) -> trailing edge -> lower surface -> leading edge -> upper surface
-> trailing edge -> wake cut (upper side) -> outlet, in two layers:
  inner layer  base point B_i -> offset point O_i = B_i + delta_i * n_i (n_i smoothed outer normal; on the wake
               cut -/+ y), ny1 cells, first cell y1 at the airfoil (y+ ~ 1 for p = 1 at Re = 2e6); delta_i grows
               along the wake, so the cells at the wake cut are not needlessly thin far downstream,
  outer layer  O_i -> far-field point C_i, ny2 cells. Far field: semicircle of radius R around the trailing edge
               (airfoil points, uniform in their index) and the lines y = -/+R (wake points, same x).
The wake cut uses the same vertices for both sides, so the mesh is conforming across it.
Boundary types: airfoil -1 (ALE 2), semicircle and lines y = -/+R -2 (inlet, free stream direction attackAngle),
x = XOUT -3 (outlet); far field ALE 1.

Wall points: one spline through the upper and lower coordinates (smooth at the LE), segments growing from H_LE at
the LE to H_MAX and decreasing to H_TE at the TE. DG elements have straight faces, so the LE is kept fine (turn
<= 4 deg per vertex); the first version (two splines meeting at the LE, ds = 3e-3, turn up to 18 deg) gave
a similar c_l and the same excess pressure drag at 4 deg (its cause was the starting vortex, see SKILL.md); at
0 deg c_d = 0.0052 (old) vs 0.0060 (new), not yet converged.

The wake cut is a straight line from the TE inclined by WAKE_DEG. It must follow the real wake: at 4 deg the wake
rises by ~0.05 at x = 2.8 (slope ~1.5-2 deg, less than alpha because of the downwash); on a horizontal cut the
1e-5 thick cut cells were then left in the free stream, where the negative nu~ undershoots (SA-neg) blew up
repeatedly. Use WAKE_DEG ~ alpha / 2 for lifting cases.

Usage: python s809_mesh.py simulations/GEOM/mesh [H_LE [WAKE_DEG]]
Coordinates: Somers, Design and Experimental Results for the S809 Airfoil, NREL/SR-440-6918 (1997), table 2.
"""
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "flowpro-mesh", "scripts"))
from geo2d import Geometry  # noqa: E402

UPPER = [(0.0, 0.0), (0.00037, 0.00275), (0.00575, 0.01166), (0.01626, 0.02133), (0.03158, 0.03136),
         (0.05147, 0.04143), (0.07568, 0.05132), (0.10390, 0.06082), (0.13580, 0.06972), (0.17103, 0.07786),
         (0.20920, 0.08505), (0.24987, 0.09113), (0.29259, 0.09594), (0.33689, 0.09933), (0.38223, 0.10109),
         (0.42809, 0.10101), (0.47384, 0.09843), (0.52005, 0.09237), (0.56801, 0.08356), (0.61747, 0.07379),
         (0.66718, 0.06403), (0.71606, 0.05462), (0.76314, 0.04578), (0.80756, 0.03761), (0.84854, 0.03017),
         (0.88537, 0.02335), (0.91763, 0.01694), (0.94523, 0.01101), (0.96799, 0.00600), (0.98528, 0.00245),
         (0.99623, 0.00054), (1.0, 0.0)]
LOWER = [(0.0, 0.0), (0.00140, -0.00498), (0.00933, -0.01272), (0.02321, -0.02162), (0.04223, -0.03144),
         (0.06579, -0.04199), (0.09325, -0.05301), (0.12397, -0.06408), (0.15752, -0.07467), (0.19362, -0.08447),
         (0.23175, -0.09326), (0.27129, -0.10060), (0.31188, -0.10589), (0.35328, -0.10866), (0.39541, -0.10842),
         (0.43832, -0.10484), (0.48234, -0.09756), (0.52837, -0.08697), (0.57663, -0.07442), (0.62649, -0.06112),
         (0.67710, -0.04792), (0.72752, -0.03558), (0.77668, -0.02466), (0.82348, -0.01559), (0.86677, -0.00859),
         (0.90545, -0.00370), (0.93852, -0.00075), (0.96509, 0.00054), (0.98446, 0.00065), (0.99612, 0.00024),
         (1.0, 0.0)]

H_LE = float(sys.argv[2]) if len(sys.argv) > 2 else 5e-4  # wall segment at the LE (LE radius ~0.01: turn ~3 deg)
H_TE = 2e-3          # wall segment at the TE
H_MAX = 8e-3         # maximum wall segment
GROWTH = 1.08        # ratio of neighbouring wall segments
Y1 = 1e-5           # first cell height at the airfoil
DELTA = 0.04         # thickness of the inner layer at the airfoil
DELTA_OUT = 1.0      # thickness of the inner layer at the outlet (wake)
NY1, NY2 = 36, 28    # cells across the inner / outer layer
NW = 50              # wake segments
WAKE_DEG = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0  # inclination of the wake cut
TE_BLEND = 0.03      # arc length over which the normals near the TE turn to -/+ y
R = 25.0             # far field: semicircle around the trailing edge, outlet at x = 1 + R
XOUT = 1.0 + R


def grading(first, length, n):
    """ratio last/first cell of a geometric division of `length` into n cells with the first cell `first`"""
    def first_cell(g):
        r = g ** (1.0 / (n - 1))
        return length * (r - 1) / (r ** n - 1) if r != 1 else length / n
    lo, hi = 1.0, 1e9
    for _ in range(300):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if first_cell(mid) > first else (lo, mid)
    return lo


def geometric(first, length, n):
    """n + 1 points 0 .. length, geometric cells starting with `first`"""
    g = grading(first, length, n)
    r = g ** (1.0 / (n - 1))
    h = first * r ** np.arange(n)
    return np.concatenate([[0], np.cumsum(h)]) * length / h.sum()


def spacing(length):
    """points 0 .. length: segments growing by GROWTH from H_LE (at 0) up to H_MAX and decreasing to H_TE at the end"""
    s, h, pts = 0.0, H_LE, [0.0]
    while True:
        h = min(h * GROWTH, H_MAX, H_TE + (GROWTH - 1) * (length - s))
        if s + h >= length - 0.5 * h:
            break
        s += h
        pts.append(s)
    pts = np.array(pts + [length])
    # spread the residual of the last segment over the whole surface
    return pts * length / pts[-1]


def surfaces():
    """lower and upper surface points LE -> TE on ONE spline through the LE (no kink at the LE point)"""
    p = np.array(LOWER[::-1] + UPPER[1:])
    t = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
    sx, sy = CubicSpline(t, p[:, 0]), CubicSpline(t, p[:, 1])
    tt = np.linspace(0, t[-1], 200001)
    xy = np.column_stack([sx(tt), sy(tt)])
    arc = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
    a_le = np.interp(t[len(LOWER) - 1], tt, arc)  # arc length of the LE node (0, 0)
    res = []
    for sgn, length in ((-1, a_le), (1, arc[-1] - a_le)):
        ti = np.interp(a_le + sgn * spacing(length), arc, tt)
        res.append(np.column_stack([sx(ti), sy(ti)]))
    return res[1], res[0]


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    up, lo = surfaces()
    turn = []
    af = np.vstack([lo[::-1], up[1:]])
    d = np.diff(af, axis=0)
    a = np.arctan2(d[:, 1], d[:, 0])
    turn = np.degrees(np.abs(np.angle(np.exp(1j * np.diff(a)))))
    print(f"wall segments: lower {len(lo) - 1}, upper {len(up) - 1}, max turn angle {turn.max():.2f} deg")
    te_step = 0.5 * (np.hypot(*(up[-1] - up[-2])) + np.hypot(*(lo[-1] - lo[-2])))
    xw = 1.0 + geometric(te_step, XOUT - 1.0, NW)  # wake points x, from the TE (included) to the outlet
    wake = np.column_stack([xw, (xw - 1.0) * math.tan(math.radians(WAKE_DEG))])
    # C curve: outlet -> wake (lower side) -> TE -> lower surface -> LE -> upper surface -> TE -> wake -> outlet
    airfoil = np.vstack([lo[::-1], up[1:]])                       # TE ... LE ... TE
    B = np.vstack([wake[:0:-1], airfoil, wake[1:]])
    nb = len(B)
    na = len(airfoil)
    ia0 = NW                                                      # index of the TE (lower side) in B
    kind = np.array(["w"] * NW + ["a"] * na + ["w"] * NW)

    # normals: tangent rotated to the left (the curve goes clockwise around the airfoil)
    t = np.roll(B, -1, axis=0) - np.roll(B, 1, axis=0)
    t[0], t[-1] = B[1] - B[0], B[-1] - B[-2]
    n = np.column_stack([-t[:, 1], t[:, 0]])
    n /= np.linalg.norm(n, axis=1)[:, None]
    n[:ia0] = (0, -1)
    n[ia0 + na:] = (0, 1)
    for _ in range(3):  # smooth on the airfoil only, the TE points keep -/+ y
        sm = 0.5 * n + 0.25 * (np.roll(n, 1, axis=0) + np.roll(n, -1, axis=0))
        sel = np.arange(ia0 + 1, ia0 + na - 1)
        n[sel] = sm[sel] / np.linalg.norm(sm[sel], axis=1)[:, None]
    # near the TE the normals turn gradually to -/+ y (the direction of the wake cut normals), otherwise
    # the offset points of the upper surface (sloping to the TE) would overtake the TE offset point
    s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(airfoil, axis=0).T))])
    s_te = np.minimum(s, s[-1] - s)
    w = np.exp(-s_te / TE_BLEND)
    target = np.where((np.arange(na) < len(lo) - 1)[:, None], [0.0, -1.0], [0.0, 1.0])
    na_n = (1 - w)[:, None] * n[ia0:ia0 + na] + w[:, None] * target
    n[ia0:ia0 + na] = na_n / np.linalg.norm(na_n, axis=1)[:, None]
    xi = np.clip((B[:, 0] - 1) / (XOUT - 1), 0, 1)
    delta = np.where(kind == "w", DELTA + (DELTA_OUT - DELTA) * xi ** 1.5, DELTA)
    O = B + delta[:, None] * n

    # far field
    C = np.empty_like(B)
    C[:ia0] = np.column_stack([B[:ia0, 0], -R * np.ones(ia0)])
    C[ia0 + na:] = np.column_stack([B[ia0 + na:, 0], R * np.ones(nb - ia0 - na)])
    u = np.arange(na) / (na - 1)
    th = -0.5 * math.pi - math.pi * u
    C[ia0:ia0 + na] = np.column_stack([1.0 + R * np.cos(th), R * np.sin(th)])

    gy1 = grading(Y1, DELTA, NY1)
    r1 = gy1 ** (1 / (NY1 - 1))
    last1 = DELTA * (r1 - 1) / (r1 ** NY1 - 1) * gy1
    gy2 = grading(last1 * 1.1, R - DELTA, NY2)
    print(f"C-curve points {nb} (airfoil segments {na - 1}, wake {NW} per side), inner gy = {gy1:.4g} "
          f"(first {Y1}, last {last1:.3g}), outer gy = {gy2:.4g}")

    g = Geometry(block_triangles=False)
    # base vertices: the upper side of the wake cut and the upper TE reuse the vertices of the lower side
    # (no extra vertex for the upper TE: an unused vertex makes FlowPro's wall distance fail)
    vb = [None] * nb
    for i in range(ia0 + na - 1):
        vb[i] = g.vertex(*B[i])
    vb[ia0 + na - 1] = vb[ia0]
    for k in range(1, NW + 1):
        vb[ia0 + na - 1 + k] = vb[ia0 - k]
    vo = [g.vertex(*p) for p in O]
    vc = [g.vertex(*p) for p in C]
    for i in range(nb - 1):
        j = i + 1
        wall = kind[i] == "a" and kind[j] == "a"
        t_in, a_in = [-1 if wall else 0, 0, 0, 0], [2 if wall else 0, 0, 0, 0]
        t_out, a_out = [0, 0, -2, 0], [0, 0, 1, 0]
        if i == 0:  # outlet face x = XOUT (lower side)
            t_in[3] = t_out[3] = -3
            a_in[3] = a_out[3] = 1
        if j == nb - 1:  # outlet face x = XOUT (upper side)
            t_in[1] = t_out[1] = -3
            a_in[1] = a_out[1] = 1
        g.block([vb[i], vb[j], vo[j], vo[i]], 1, NY1, 1, gy1, types=tuple(t_in), ale=tuple(a_in))
        g.block([vo[i], vo[j], vc[j], vc[i]], 1, NY2, 1, gy2, types=tuple(t_out), ale=tuple(a_out))
    for i in range(ia0, ia0 + na - 1):  # semicircle faces as arcs
        tm = 0.5 * (th[i - ia0] + th[i - ia0 + 1])
        g.arc(vc[i], vc[i + 1], 1.0 + R * math.cos(tm), R * math.sin(tm))
    g.save(os.path.join(out, "geometry.geo2d"))
    print(f"{2 * (nb - 1)} blocks, {(nb - 1) * (NY1 + NY2)} quadrilaterals -> {os.path.join(out, 'geometry.geo2d')}")


if __name__ == "__main__":
    main()
