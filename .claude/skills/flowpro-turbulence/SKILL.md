---
name: flowpro-turbulence
description: Turbulent flow in FlowPro (RANS and URANS) – Spalart–Allmaras and k-ω (SST-2003, Wilcox 2006) models for compressible and incompressible flow, near-wall mesh (y+), wall distance, turbulent inlet conditions, steady and unsteady computations, laminar-turbulent transition (SA-BCM), verification on a turbulent flat plate (skin friction coefficient, SA and k-ω) and on the T3A bypass transition plate. Use for high Reynolds number flows – airfoils, flat plates, channels, wakes.
---

# Turbulent flow – RANS / URANS (FlowPro)

Prerequisites: a mesh refined towards the walls (skill `flowpro-mesh`, block mesh), basic setup of the flow model
(`flowpro-navier-stokes`, `flowpro-incompressible`), evaluation (`flowpro-postprocessing`).
Templates: `Tools/FlowProControl/src/main/resources/flowpro/control/templates/rans_sa.txt`, `rans_sa_bcm.txt`,
`rans_kw.txt`, `incompressible_sa.txt`, `incompressible_kw.txt`, legacy `rans_sst.txt` (the model constants – copy them from there).

## Choice of the model

| model | flow | unknowns | note |
|---|---|---|---|
| `SpalartAllmaras` | compressible | ρ, ρu, ρv, E, ρν̃ | most robust, recommended start |
| `NavierStokesKOmega` | compressible | ρ, ρu, ρv, E, ρk, ρω̃ (ω̃ = ln ω) | k-ω: `variant = SST` (Menter SST-2003, default) or `Wilcox2006`, verified on the flat plate |
| `IncompressibleNavierStokesKOmega` | incompressible | p, u, v, k, ω̃ | the same k-ω models, p = p + 2/3 k (k = 0 at walls), verified on the flat plate |
| `KOmegaSST` | compressible | ρ, ρu, ρv, E, ρk, ρ ln ω | legacy, **do not use**: the k and ω sources are clipped to ≥ 0 (k never decays) |
| `KOmega`, `KOmegaSutherland` | compressible | | older variants |
| `SpalartAllmarasTrans` | compressible | as SA | SA + algebraic BCM transition (Cakmakcioglu et al. 2018), verified on T3A, see below |
| `SpalartAllmarasTrans2` | compressible | as SA | prescribed transition location (`xt`, `lt`), experimental |
| `IncompressibleNavierStokesSpalartAllmaras` | incompressible | p, u, v, ν̃ | "negative SA" (Allmaras 2012), ν̃ may be negative |

Flow parameters (`reynolds`, `pIn0`, `pOut`, … or `VIn`, `viscosity`) as for the laminar models,
`isFlowViscous` is not given. Output quantities: `mut` (SA: ν_t/ν; k-ω: μ_t/μ with the unlimited ω), `k, omega`
(k-ω, dimensional), `turbulentviscosity` (legacy SST).

## Turbulence parameters

* SA: `vtIn` = ν̃/ν at the inlet (3 = fully turbulent free stream, 0.1 – laminar oncoming flow),
  constants `sigma cb1 cb2 ka cw2 cw3 cv1 ct1–ct4 Prt C_prod` from the template (required).
* SA-BCM (`SpalartAllmarasTrans`): in addition `tuInf` = free stream turbulence intensity in percent at the leading edge,
  `xi1 = 0.002`, `xi2 = 0.02`. **`vtIn` must be small (0.1)**: Term2 of the intermittency, ν_t/(ξ₂ν), with `vtIn = 3`
  already gives γ ≈ 1 in the boundary layer and the flow is turbulent from the leading edge (checked on T3A). Plain SA
  without the transition model is turbulent from the leading edge even with `vtIn = 0.1`.
* k-ω (`NavierStokesKOmega`, `IncompressibleNavierStokesKOmega`, templates `rans_kw.txt`, `incompressible_kw.txt`):
  free stream `tuIn` (Tu in %) and `mutRatioIn` (μ_t/μ), converted to k∞ = 1.5 (Tu U∞)², ω∞ = ρk∞/(μ∞ ratio);
  or `kIn`, `omIn` directly in solver units. The constants have the standard values (no need to give them; `a1 betaStar
  sk1 sw1 beta1 sk2 sw2 beta2` may override SST). `Prt` (0.9), `SuthConst` (Sutherland viscosity, compressible only;
  constant viscosity without it). The free stream k and ω decay towards the body (no sustaining terms).
  * Unknown ω̃ = ln ω (Bassi et al. 2005): ω stays positive and its 1/y² rise at the wall is a straight line in ω̃.
    The ω̃ equation has the extra source (μ + σ_ω μ_t)|∇ω̃|²; the sources use the realizable
    ω_r = max(ω, 3 λ_max(S*)) (the Reynolds stress stays positive semidefinite) and max(k, 0). Without ω_r the
    production γS²/ω of the ω̃ equation grows exponentially for an undershoot of ω̃ and the start blew up.
  * Wall: k = 0, ω_w = `omWallFactor` · 6ν/(β₁y₁²) (Menter, default 10), y₁ = height of the first cell
    (`ElementData.elemWallDistance` = largest wall distance of the element's vertices). Needs y⁺₁ ≲ 1.
* Legacy `KOmegaSST`: `kIn` = 1.5 (I·U∞)² and `omIn` = kIn/ν_t in solver units (stagnation state, lRef); constants
  `a1 sk1 som1 alpha1 beta1 betast sk2 som2 alpha2 beta2 Prt SuthConst` from the template `rans_sst.txt`.
* The wall distance is computed automatically from the walls −1 at the first start and saved to `mesh/wallDistance.txt`
  – **delete the file after changing the mesh (or the wall types)**. A slip wall −4 does not count as a wall.

## Near-wall mesh

* First cell: y⁺ ≈ 1 for p = 1, y⁺ ≲ 5 for p = 2 (the polynomial inside the element resolves the viscous sublayer).
  y₁ = y⁺ · L / (Re_L · √(c_f/2)), estimate c_f ≈ 0.0576·Re_x^(−1/5).
* Block mesh with geometric clustering (`gy` = ratio of the last to the first cell, 30–60 cells across the boundary layer
  and the domain), see `flowpro-mesh/scripts/example_plate_blocks.py`; C-/O-blocks with `arc` around an airfoil.
  The unstructured mesh (Ruppert) cannot make anisotropic cells – for RANS only as the outer part or for rough estimates.

## Solver

Steady RANS:
```
timeMethod = BDF
timeOrder = 1
CFL = 0              % adaptive (SER), or a fixed CFL = 5–50 as in the templates
maxCFL = 1000
residuum = 1e-6
linearSolver = gmres
preconditioner = ilu0          % incompressible SA: blockilu0 + iterativeSolverTol = 0.1
newtonIters = 1
order = 2
dampTol = 0
```
URANS (unsteady): `timeOrder = 2`, fixed `dt`, `newtonIters = 3`, `newtonIterTol = 1e-3`; start from a steady RANS
(`continueComputation = true`). Time and units as in `flowpro-navier-stokes` / `flowpro-incompressible`.

* The step at the wall is small (cells 1e−5–1e−4), time accuracy plays no role in a steady computation – adaptive CFL.
  The residual of the turbulence equation (last column of `residuum.txt`) is usually 1–2 orders above the others and controls
  the growth of the CFL; also watch physical quantities (c_f, forces), not just the residual.
* Negative ν̃ in the wake on a coarse mesh (incompressible SA) is admissible (negative SA), the remedy is a finer mesh.

## Verification – turbulent flat plate, Re = 10⁶/m, M = 0.2 (SA)

Mesh `flowpro-mesh/scripts/example_plate_blocks.py` (plate x ∈ [0, 2], leading region x ∈ [−0.5, 0] symmetry −4, upper
boundary −4, 2 blocks 12+50 × 40 quadrilaterals, first cell 5e−5 → y⁺ ≈ 2), model `SpalartAllmaras`, `vtIn = 3`.
Skin friction coefficient from the velocity gradient at the wall: c_f = 2/(Re·U∞) · ∂u/∂y|_w (solver units, lRef = 1),
script `scripts/plate_cf.py`. Parameters: `examples/plate_sa.txt`.

```
java -jar FlowPro.jar run -g skills/plate -s sa
java -jar FlowPro.jar postprocessing velocity mut -ftxt -d1 -g skills/plate -s sa -oout_d1
python <this skill>/scripts/plate_cf.py simulations/skills/plate/sa/out_d1 --re 1e6 --U 0.2357 --xmax 2 --png cf.png
```

Result (verified, SA source term in the NASA TMR compressible form with the S̃ limiter): steady RANS, BDF1, adaptive CFL
(`CFL = 0`, `maxCFL = 1000`), residual 3.8e−6 after 3000 steps (18 min, 6 threads). For the first ~2700 steps the residual of the
SA equation held the CFL around 40–50 with the residual stagnating around 1.5e−3, then the CFL rose to ~1000 and the residual dropped
by 3 orders within ~250 steps – a long plateau at the beginning is therefore no reason to intervene.

| x | Re_x | c_f FlowPro | 0.0576 Re_x^−0.2 | White | deviation from White |
|---|---|---|---|---|---|
| 0.26 | 2.6e5 | 0.00434 | 0.00477 | 0.00489 | −11 % |
| 0.48 | 4.8e5 | 0.00404 | 0.00420 | 0.00431 | −6 % |
| 0.97 | 9.7e5 | 0.00365 | 0.00365 | 0.00378 | −3.5 % |
| 1.55 | 1.5e6 | 0.00339 | 0.00333 | 0.00348 | −2.5 % |

y⁺ of the first cell ≈ 2.1. The flow is fully turbulent (laminar Blasius would give a 5× smaller c_f); from x ≈ 1 the deviation
from the power-law correlation is within 2 %. The larger deviation near the leading edge: the correlations assume turbulence from the leading
edge and the mesh is coarse there in the x direction (50 cells, `gx = 20`).

## Verification – turbulent flat plate, k-ω (SST-2003, Wilcox 2006)

The same plate (Re = 10⁶/m, M = 0.2 compressible, or incompressible `VIn = 1, 0`, `viscosity = 1e-6`), finer at the
wall: `python FlowPro/simulations/skills/make_plate.py <geom>/mesh 45 2e-5` (12+50 × 45 quadrilaterals, first cell
2e−5 → y⁺ ≈ 0.8, which the ω wall condition needs) and `MeshGenerator2D.jar --batch`. Free stream `tuIn = 1`,
`mutRatioIn = 10`, `omWallFactor = 10`. Parameters: `examples/plate_kw.txt` (compressible), `examples/plate_inc_kw.txt`
(incompressible).

* **Start with a fixed CFL.** The adaptive CFL from the first step (CFL 1 → 31 in 9 steps) blows up at step ~10: the
  boundary layer is only 2–3 cells thick, the shear S ~ 7000 makes the k and ω sources stiff (time scale ~5e−4 < dt) and
  one Newton iteration per step oscillates ω̃ by ±85 at the edge of the young layer. Compressible: `CFL = 5` for 100 steps,
  then `continueComputation = true`, `CFL = 0` (`maxCFL = 1000`); SST reached residual 3e−5 after ~1100 steps (t ≈ 12,
  ~20 min, 6 threads) and then stagnated at 1e−5–8e−5 with c_f unchanged. Incompressible: staged CFL 5 / 50 / 500
  (40 / 100 / 1500 steps, `umfpack`), residual 1e−7 after ~400 steps of the last stage.
* `omWallFactor = 100` instead of 10: incompressible SST c_f changed by less than 0.3 % (0.00339 at x = 0.97 in both),
  the wall value is not critical at y⁺ ≈ 0.8. The compressible run with 100 and the adaptive CFL stayed at CFL ≈ 4 with
  a growing residual (stopped after 1000 steps) – keep the default 10.

c_f (`scripts/plate_cf.py`, compressible `--U 0.2357`, incompressible `--U 1`), deviation from White:

| x | Re_x | SA (same mesh) | SST comp. | SST incomp. | Wilcox comp. | Wilcox incomp. |
|---|---|---|---|---|---|---|
| 0.26 | 2.6e5 | 0.00412 (−16 %) | 0.00414 (−15 %) | 0.00424 (−13 %) | 0.00460 (−6 %) | 0.00468 (−4 %) |
| 0.48 | 4.8e5 | 0.00377 (−13 %) | 0.00373 (−13 %) | 0.00381 (−12 %) | 0.00411 (−5 %) | 0.00418 (−3 %) |
| 0.97 | 9.7e5 | 0.00340 (−10 %) | 0.00333 (−12 %) | 0.00339 (−10 %) | 0.00364 (−4 %) | 0.00370 (−2 %) |
| 1.55 | 1.5e6 | 0.00318 (−9 %) | 0.00310 (−11 %) | 0.00316 (−9 %) | 0.00336 (−3 %) | 0.00342 (−2 %) |

SST is 0–2.5 % below SA on the same mesh, as on the NASA TMR plate 2DZP (SST ~3 % below SA), so the ~10 % deficit of
both against the correlations is the p = 1 discretisation, not the model. Wilcox 2006 gives 8–11 % more than SST (TMR:
~6 %; the rest is probably its known sensitivity to the free stream ω). Compressible and incompressible agree within
1.5–2 %. The peak μ_t/μ at x = 1 is 58 (Clauser estimate 0.0168 U δ*/ν ≈ 50).

## Verification – bypass transition, ERCOFTAC T3A (SA-BCM)

Flat plate, Tu = 3.3 %, U = 5.4 m/s → Re = 3.6e5 per m, M = 0.2. Mesh `scripts/t3a_mesh.py` (plate x ∈ [0, 1.6],
110 × 50 quadrilaterals, first cell 4e−5 → y⁺ ≈ 0.65), model `SpalartAllmarasTrans`, `vtIn = 0.1`, `tuInf = 3.3`.
Parameters: `examples/t3a_bcm.txt`; measured c_f (ERCOFTAC classic database, case 020, file `t3as.dat`):
`examples/t3a_cf_exp.txt` (columns x, U, Tu, Re_x, c_f).

```
python <this skill>/scripts/t3a_mesh.py simulations/skills/t3a/mesh
java -jar MeshGenerator2D.jar --batch simulations/skills/t3a/mesh/geometry.geo2d simulations/skills/t3a/mesh
java -jar FlowPro.jar run -g skills/t3a -s bcm
# continue with a fixed CFL (see below): continueComputation = true, CFL = 100
java -jar FlowPro.jar postprocessing velocity mut -ftxt -d1 -g skills/t3a -s bcm -oout_d1
python <this skill>/scripts/plate_cf.py simulations/skills/t3a/bcm/out_d1 --re 3.6e5 --U 0.2357 --xmax 1.6 \
    --exp <this skill>/examples/t3a_cf_exp.txt --exp-cols 3 4 --png cf.png
```

**Convergence:** with the adaptive CFL the laminar part converges quickly, but once the transition starts the residual
grows and the SER controller lowers the CFL to ~1.5 – after 4000 steps the physical time is only t ≈ 5 (barely one flow-through,
the turbulent part has not developed yet). Continuing from that state with a **fixed CFL = 100** converged to a residual 7e−6 in another
3000 steps (t ≈ 22, ~3 flow-throughs, 12 threads ~1 h 50 min together with a second run); CFL = 30 gives the same c_f, but reaches
only t ≈ 10 and residual 1e−3 in the same number of steps.

| | Re_x of the c_f minimum (onset) | end of transition (c_f maximum) | c_f at Re_x ≈ 3.5e5 | c_f at Re_x ≈ 5e5 |
|---|---|---|---|---|
| experiment | 1.35e5 | ≈ 3.1e5 | 0.00472 | 0.00421 |
| SA-BCM | ≈ 1.5e5 | ≈ 2.5e5 | 0.00411 | 0.00390 |

The laminar part follows Blasius and the experiment, the onset is predicted within ~10 % in Re_x; the transition region is shorter than
measured (the algebraic intermittency switches on abruptly) and the turbulent c_f just behind it is 7–13 % low (the same
underprediction of SA at low Re_x as on the turbulent plate). For comparison, plain SA and SA-BCM with `vtIn = 3` are turbulent
from the leading edge.
