"""Surface quantities of an airfoil from a FlowPro computation (compressible models): c_p, c_f, c_l, c_d and the
laminar-turbulent transition location from the skin friction.

Export the velocity and pressure in the vertices of every element (one sub-element per element):
    java -jar FlowPro.jar postprocessing velocity pressure -ftxt -d1 -g GEOM -s SIM -oout_d1
then
    python airfoil_surface.py simulations/GEOM/SIM/out_d1 simulations/GEOM/mesh --re 2e6 --mach 0.15 --alpha 4
        [--exp-tr XU XL] [--csv surface.txt] [--png surface.png] [--label TEXT --other OUT2 LABEL2 ...]

Wall = boundary edges of type -1 of the mesh (ordered into a loop, upper / lower surface split at the leading edge =
the point with minimal x). Wall shear tau = mu du_t/dn from the elements adjacent to the wall (difference of the
tangential velocity of the DG polynomial between the wall vertex and the vertex of the same element across the
wall layer), c_f = 2 / (Re U) du_t/dn with the sign of the flow direction LE -> TE (negative = separated flow).
Units: pRef = pIn0 = 1, rhoRef = rhoIn0 = 1, lRef = chord = 1; the free stream (static) state from the Mach number.
Forces: pressure -(p - p_inf) n and the wall shear, integrated over the wall segments (trapezoidal rule),
c_l, c_d in the free stream direction alpha.

Transition (per surface, from the leading edge): onset = the minimum of c_f followed by the largest rise of c_f,
end = the maximum after the rise; laminar separation and reattachment = sign changes of c_f before the end.
"""
import argparse
import math
import os

import numpy as np
from scipy.spatial import cKDTree


def wall_loop(mesh_dir):
    v = np.loadtxt(os.path.join(mesh_dir, "vertices.txt"))[:, :2]
    bt = np.loadtxt(os.path.join(mesh_dir, "boundaryType.txt"), dtype=int, ndmin=2)
    edges = bt[bt[:, 0] == -1][:, 1:]
    nxt = {}
    for a, b in edges:
        nxt.setdefault(a, []).append(b)
        nxt.setdefault(b, []).append(a)
    start = int(edges[0, 0])
    loop, prev, cur = [start], None, start
    while True:
        nb = [k for k in nxt[cur] if k != prev]
        prev, cur = cur, nb[0]
        if cur == start:
            break
        loop.append(cur)
    xy = v[loop]
    # counter-clockwise, starting at the trailing edge (max x)
    area = 0.5 * np.sum(xy[:, 0] * np.roll(xy[:, 1], -1) - np.roll(xy[:, 0], -1) * xy[:, 1])
    if area < 0:
        xy = xy[::-1]
    return np.roll(xy, -int(np.argmax(xy[:, 0])), axis=0)


def surface(out_dir, mesh_dir, re, mach, kappa=1.4):
    xy = wall_loop(mesh_dir)
    nw = len(xy)
    # outward (into the fluid) normals: the loop is counter-clockwise, so the tangent rotated to the right
    t = np.roll(xy, -1, axis=0) - np.roll(xy, 1, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    n = np.column_stack([t[:, 1], -t[:, 0]])

    pv = np.loadtxt(os.path.join(out_dir, "vertices.txt"))[:, :2]
    vel = np.loadtxt(os.path.join(out_dir, "velocity.txt"))[:, :2]
    pres = np.loadtxt(os.path.join(out_dir, "pressure.txt"))
    pres = pres[:, 0] if pres.ndim > 1 else pres
    elems = np.loadtxt(os.path.join(out_dir, "elements.txt"), dtype=int, ndmin=2)

    tree = cKDTree(xy)
    d, idx = tree.query(pv)
    tol = 1e-9 * (1 + np.abs(pv).max())
    on_wall = d < tol
    dudn = [[] for _ in range(nw)]
    pw = [[] for _ in range(nw)]
    for e in elems:
        w = [k for k in e if on_wall[k]]
        if len(w) != 2:
            continue
        others = [k for k in e if not on_wall[k]]
        for k in w:
            i = idx[k]
            j = min(others, key=lambda o: np.hypot(*(pv[o] - pv[k])))
            h = np.dot(pv[j] - pv[k], n[i])
            dudn[i].append((np.dot(vel[j], t[i]) - np.dot(vel[k], t[i])) / h)
            pw[i].append(pres[k])
    dudn = np.array([np.mean(a) if a else np.nan for a in dudn])
    pw = np.array([np.mean(a) if a else np.nan for a in pw])

    p_inf = (1 + (kappa - 1) / 2 * mach ** 2) ** (-kappa / (kappa - 1))
    rho_inf = (1 + (kappa - 1) / 2 * mach ** 2) ** (-1 / (kappa - 1))
    u_inf = mach * math.sqrt(kappa * p_inf / rho_inf)
    q_inf = 0.5 * rho_inf * u_inf ** 2
    mu = rho_inf * u_inf / re
    tau = mu * dudn  # along t (counter-clockwise: lower surface LE -> TE is +t, upper surface LE -> TE is -t)
    return dict(xy=xy, t=t, n=n, tau=tau, p=pw, p_inf=p_inf, q_inf=q_inf, u_inf=u_inf, re=re)


def forces(s, alpha):
    xy, t, n, tau, p = s["xy"], s["t"], s["n"], s["tau"], s["p"]
    nxt = np.roll(np.arange(len(xy)), -1)
    ds = np.linalg.norm(xy[nxt] - xy, axis=1)
    fp = -((p - s["p_inf"])[:, None] * n)            # pressure force per unit length on the body
    fv = tau[:, None] * t                             # shear stress on the body (in the direction of the flow)
    f = fp + fv
    F = np.sum(0.5 * (f + f[nxt]) * ds[:, None], axis=0)
    Fv = np.sum(0.5 * (fv + fv[nxt]) * ds[:, None], axis=0)
    a = math.radians(alpha)
    drag, lift = np.array([math.cos(a), math.sin(a)]), np.array([-math.sin(a), math.cos(a)])
    q = s["q_inf"]
    return F @ lift / q, F @ drag / q, Fv @ drag / q


def split(s):
    """upper and lower surface from the LE to the TE: x, c_p, c_f (positive = attached flow)"""
    xy = s["xy"]
    ile = int(np.argmin(xy[:, 0]))
    cp = (s["p"] - s["p_inf"]) / s["q_inf"]
    cf = s["tau"] / s["q_inf"]
    up = np.arange(ile, -1, -1)                       # LE -> TE going clockwise (upper surface)
    lo = np.r_[np.arange(ile, len(xy)), 0]            # LE -> TE going counter-clockwise (lower surface)
    return {"upper": (xy[up, 0], cp[up], -cf[up]), "lower": (xy[lo, 0], cp[lo], cf[lo])}


def transition(x, cf):
    """onset (c_f minimum before the largest rise), end (maximum after it), separation / reattachment points"""
    m = (x > 0.02) & (x < 0.98) & np.isfinite(cf)
    x, cf = x[m], cf[m]
    # largest rise of c_f over a window of 0.15 c, starting from a running minimum
    best, i0, i1 = 0, None, None
    for i in range(len(x)):
        w = (x >= x[i]) & (x <= x[i] + 0.15)
        j = np.where(w)[0][np.argmax(cf[w])]
        if cf[j] - cf[i] > best:
            best, i0, i1 = cf[j] - cf[i], i, j
    if i0 is None or best < 1e-3:
        return None
    sep = [x[k] for k in range(1, i1 + 1) if cf[k - 1] > 0 >= cf[k]]
    rea = [x[k] for k in range(1, i1 + 1) if cf[k - 1] < 0 <= cf[k]]
    return dict(onset=x[i0], end=x[i1], rise=best, sep=sep[0] if sep else None, reatt=rea[-1] if rea else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("mesh_dir")
    ap.add_argument("--re", type=float, required=True)
    ap.add_argument("--mach", type=float, required=True)
    ap.add_argument("--alpha", type=float, default=0.0, help="angle of attack in degrees")
    ap.add_argument("--kappa", type=float, default=1.4)
    ap.add_argument("--exp-tr", type=float, nargs=2, metavar=("XU", "XL"), help="measured transition x/c")
    ap.add_argument("--csv")
    ap.add_argument("--png")
    ap.add_argument("--label", default="FlowPro")
    ap.add_argument("--other", nargs=2, action="append", default=[], metavar=("OUT_DIR", "LABEL"))
    a = ap.parse_args()

    runs = [(a.out_dir, a.label)] + [tuple(o) for o in a.other]
    res = []
    for d, lab in runs:
        s = surface(d, a.mesh_dir, a.re, a.mach, a.kappa)
        cl, cd, cdv = forces(s, a.alpha)
        sp = split(s)
        print(f"{lab}: c_l = {cl:.4f}, c_d = {cd:.5f} (friction {cdv:.5f}, pressure {cd - cdv:.5f})")
        for side in ("upper", "lower"):
            tr = transition(sp[side][0], sp[side][2])
            if tr is None:
                print(f"  {side}: no transition found")
                continue
            extra = ""
            if tr["sep"] is not None:
                extra = f", laminar separation {tr['sep']:.3f}, reattachment {tr['reatt'] if tr['reatt'] is None else round(tr['reatt'], 3)}"
            print(f"  {side}: transition onset x/c = {tr['onset']:.3f}, end {tr['end']:.3f}{extra}")
        res.append((lab, sp))
        if a.csv and d == a.out_dir:
            with open(a.csv, "w") as f:
                f.write("# surface x/c c_p c_f\n")
                for side in ("upper", "lower"):
                    for x, cp, cf in zip(*sp[side]):
                        f.write(f"{side} {x:.6f} {cp:.6f} {cf:.7f}\n")
    if a.exp_tr:
        print(f"experiment: transition upper x/c = {a.exp_tr[0]}, lower x/c = {a.exp_tr[1]}")

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
        colors = ["b", "r", "g", "m"]
        for (lab, sp), c in zip(res, colors):
            for side, ls in (("upper", "-"), ("lower", "--")):
                x, cp, cf = sp[side]
                ax1.plot(x, -cp, c + ls, lw=1, label=f"{lab} {side}")
                ax2.plot(x, cf, c + ls, lw=1, label=f"{lab} {side}")
        if a.exp_tr:
            for xt, ls in zip(a.exp_tr, ("-", "--")):
                ax2.axvline(xt, color="k", ls=ls, lw=0.8)
            ax2.plot([], [], "k-", lw=0.8, label="experiment (transition, upper / lower)")
        ax1.set_xlabel("x/c"); ax1.set_ylabel("-c_p"); ax1.grid(alpha=0.3); ax1.legend(fontsize=7)
        ax2.set_xlabel("x/c"); ax2.set_ylabel("c_f"); ax2.grid(alpha=0.3); ax2.legend(fontsize=7)
        ax2.set_ylim(-0.002, 0.012)
        fig.suptitle(f"alpha = {a.alpha} deg, Re = {a.re:.3g}, M = {a.mach}")
        fig.tight_layout()
        fig.savefig(a.png, dpi=110)
        print(f"figure {a.png}")


if __name__ == "__main__":
    main()
