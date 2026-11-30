"""c_f of a flat plate from the von Karman momentum integral cf/2 = dtheta/dx + (2 + H) theta/Ue dUe/dx.

Usage: python plate_momentum_cf.py OUT_D1_DIR [Y_EDGE]   (velocity export -ftxt -d1, U_e taken at y = Y_EDGE, default 0.3;
Re per unit length 1e6 is assumed for the White correlation). Reliable also at y+ >> 1, where the wall gradient
(plate_cf.py) misses the shear carried by the interior penalty.
"""
import sys, numpy as np
d = sys.argv[1]; ye = float(sys.argv[2]) if len(sys.argv) > 2 else 0.3
X = np.loadtxt(d + '/vertices.txt'); V = np.loadtxt(d + '/velocity.txt')[:, 0]
xs = np.unique(np.round(X[X[:, 0] > 0, 0], 6))
R = []
for x in xs:
    s = np.abs(X[:, 0] - x) < 1e-6
    y = X[s, 1]; u = V[s]
    yu, inv = np.unique(y, return_inverse=True)
    uu = np.bincount(inv, u) / np.bincount(inv)
    if len(yu) < 5: continue
    k = yu <= ye
    Ue = np.interp(ye, yu, uu)
    r = uu[k] / Ue
    th = np.trapz(r * (1 - r), yu[k]); ds = np.trapz(1 - r, yu[k])
    R.append((x, Ue, th, ds, uu[0] / Ue))
R = np.array(R); x, Ue, th, ds, slip = R.T
for x0 in (0.25, 0.5, 1.0, 1.5):
    i = np.argmin(abs(x - x0)); j = slice(max(i - 3, 0), min(i + 4, len(x)))
    dth = np.polyfit(x[j], th[j], 1)[0]; dUe = np.polyfit(x[j], Ue[j], 1)[0]
    H = ds[i] / th[i]
    cf = 2 * (dth + (2 + H) * th[i] / Ue[i] * dUe)
    Rex = 1e6 * x[i] * Ue[i]; white = 0.455 / np.log(0.06 * Rex) ** 2
    print('x %.3f Ue %.4f theta %.3e H %.2f cf %.5f  White %.5f (%+.0f %%)  slip %.3f' % (x[i], Ue[i], th[i], H, cf, white, 100 * (cf / white - 1), slip[i]))
