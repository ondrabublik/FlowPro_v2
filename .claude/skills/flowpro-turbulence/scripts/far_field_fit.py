"""Far-field check of a lifting airfoil computation (export: postprocessing velocity -ftxt -d1 -oout_m).
usage: far_field_fit.py OUT_DIR R1,R2,...   (radii around (0.25, 0))
A starting vortex still in the domain shows as c_l(KJ) falling with r and alpha_eff < alpha near the airfoil.
fit w = u - i v = A + B/(z-z0) + C/(z-z0)^2 + D/(z-z0)^3 on circles around the airfoil (z0 = 0.25c):
A = U e^{-i alpha_eff}, B = (m - i Gamma)/(2 pi)  -> c_l = 2 Gamma/(U c), source m = U c c_d / 2 (wake)"""
import sys, numpy as np
from scipy.spatial import cKDTree
d = sys.argv[1]
v = np.loadtxt(d + "/vertices.txt")[:, :2]; U = np.loadtxt(d + "/velocity.txt")[:, :2]
tree = cKDTree(v)
z0 = 0.25
for r in [float(a) for a in sys.argv[2].split(",")]:
    th = np.linspace(0, 2 * np.pi, 721)[:-1]
    P = np.column_stack([z0 + r * np.cos(th), r * np.sin(th)])
    dist, idx = tree.query(P, 8)
    wgt = 1 / (dist + 1e-12); u = (U[idx] * wgt[..., None]).sum(1) / wgt.sum(1)[:, None]
    z = (P[:, 0] - z0) + 1j * P[:, 1]
    w = u[:, 0] - 1j * u[:, 1]
    # exclude the wake (viscous, not potential): |theta| < 15 deg behind
    keep = ~((np.cos(th) > 0) & (np.abs(np.sin(th)) < np.sin(np.radians(15))))
    Amat = np.column_stack([np.ones_like(z), 1 / z, 1 / z**2, 1 / z**3])[keep]
    c, *_ = np.linalg.lstsq(Amat, w[keep], rcond=None)
    A, B = c[0], c[1]
    Uinf = abs(A); al = -np.degrees(np.angle(A))
    Gam = -2 * np.pi * B.imag; m = 2 * np.pi * B.real
    print(f"r={r:5.1f}: U={Uinf:.5f} alpha_eff={al:.3f} deg  c_l(KJ)={2*Gam/Uinf:.4f}  source c_d=2m/U={2*m/Uinf:.4f}  resid {np.std(w[keep]-Amat@c)/Uinf:.1e}")
