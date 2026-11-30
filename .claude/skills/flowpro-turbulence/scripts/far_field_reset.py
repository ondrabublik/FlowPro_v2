"""Replace the far field of a saved FlowPro state (We.txt / W.txt) by the steady potential flow
U_inf(alpha) + bound vortex (c_l) at c/4, blended smoothly between r1 and r2 around (0.25, 0):
removes the starting vortex, which at U = 0.177 needs t ~ 140 to leave a 25c domain.
chi = rho nu~ / rho is kept. Nodal p1 quads: node s -> element vertex [0, 3, 1, 2].
usage: far_field_reset.py SIM_DIR MESH_DIR ALPHA_DEG CL [r1 r2 [nowake]]
The blend alone wipes the wake velocity deficit beyond r1 while chi is kept; the deficit then re-forms from x ~ r1
and its front, convecting through the wake-cut cells (1e-5 thick on the S809 C-mesh), made the run diverge twice:
r1 = 1.5 at x ~ 2.3, and r1 = 2 at x ~ 3.0 about 7 time units after the reset. Therefore the wake strip
|y| < 1 (blended to |y| = 1.5) downstream of the column at x = 0.15 + r1 is then filled with that column's
profile (needs vertical mesh columns along the wake cut, as in s809_mesh.py; "nowake" skips it). Keep r1 >= 2."""
import sys, numpy as np
sim, mesh, al, cl = sys.argv[1], sys.argv[2], np.radians(float(sys.argv[3])), float(sys.argv[4])
r1, r2 = (float(sys.argv[5]), float(sys.argv[6])) if len(sys.argv) > 6 else (2.0, 4.0)
g = 1.4
v = np.loadtxt(mesh + "/vertices.txt")[:, :2]; e = np.loadtxt(mesh + "/elements.txt", dtype=int)
We = np.loadtxt(sim + "/We.txt"); W = np.loadtxt(sim + "/W.txt")
nb = We.shape[1] // W.shape[1]; neq = W.shape[1]
P = v[e[:, [0, 3, 1, 2]]]                       # (nel, 4 nodes, 2)
pOut = 0.984408
M = np.sqrt(2 / (g - 1) * (pOut ** (-(g - 1) / g) - 1)); rho = (1 + 0.2 * M * M) ** (-1 / (g - 1))
U = M * np.sqrt(g * pOut / rho)
Gam = -0.5 * cl * U                              # CCW circulation, c = 1 (lift = -rho U Gamma)
z = (P[..., 0] - 0.25) + 1j * P[..., 1]
w = U * np.exp(-1j * al) - 1j * Gam / (2 * np.pi * z)
u, vv = w.real, -w.imag
V2 = u * u + vv * vv
T = 1 - (g - 1) / 2 * V2 / g                     # T/T0 with a0^2 = g p0/rho0 = g
ra, pa = T ** (1 / (g - 1)), T ** (g / (g - 1))
Ea = pa / (g - 1) + 0.5 * ra * V2
r = np.abs(z)
b = np.clip((r - r1) / (r2 - r1), 0, 1); b = b * b * (3 - 2 * b)   # smoothstep
old = [We[:, k * nb:(k + 1) * nb] for k in range(neq)]
chi = old[4] / old[0] if neq > 4 else None
new = [ra, ra * u, ra * vv, Ea]
for k in range(4):
    We[:, k * nb:(k + 1) * nb] = (1 - b) * old[k] + b * new[k]
if neq > 4:
    We[:, 4 * nb:5 * nb] = chi * We[:, 0:nb]
if len(sys.argv) < 8 or sys.argv[7] != "nowake":   # fill the wake strip with the profile of the column at xr
    Y1, Y2, xr = 1.0, 1.5, 0.15 + r1
    c = P.mean(1)
    ref = (P[..., 0].min(1) <= xr) & (P[..., 0].max(1) > xr) & (np.abs(c[:, 1]) < Y2 + 0.5) & (c[:, 0] > 1.0)
    xcut = P[ref][..., 0].max()
    y = P[ref][..., 1].ravel(); o = np.argsort(y, kind="stable")
    yu, inv = np.unique(np.round(y[o], 12), return_inverse=True)
    tgt = (c[:, 0] > xcut) & (np.abs(c[:, 1]) < Y2)
    bw = np.clip((Y2 - np.abs(P[tgt][..., 1])) / (Y2 - Y1), 0, 1); bw = bw * bw * (3 - 2 * bw)
    for k in range(neq):
        prof = np.bincount(inv, We[ref, k * nb:(k + 1) * nb].ravel()[o]) / np.bincount(inv)
        We[tgt, k * nb:(k + 1) * nb] = bw * np.interp(P[tgt][..., 1], yu, prof) + (1 - bw) * We[tgt, k * nb:(k + 1) * nb]
    print(f"wake strip x > {xcut:.3f}: {tgt.sum()} elements filled with the profile at x = {xr:.2f}")
for k in range(neq):
    W[:, k] = We[:, k * nb:(k + 1) * nb].mean(1)
np.savetxt(sim + "/We.txt", We, fmt="%.17g"); np.savetxt(sim + "/W.txt", W, fmt="%.17g")
print(f"U = {U:.5f}, Gamma = {Gam:.5f}; elements changed: {(b.max(1) > 0).sum()} (fully replaced {(b.min(1) >= 1).sum()})")
