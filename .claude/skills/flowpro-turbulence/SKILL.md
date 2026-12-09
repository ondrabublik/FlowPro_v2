---
name: flowpro-turbulence
description: Turbulent flow in FlowPro (RANS and URANS) – Spalart–Allmaras and k-ω (SST-2003, Wilcox 2006) models for compressible and incompressible flow, near-wall mesh (y+), wall distance, turbulent inlet conditions, steady and unsteady computations, laminar-turbulent transition (SA-BCM), verification on a turbulent flat plate (skin friction coefficient, SA and k-ω), on the T3A bypass transition plate and on natural transition on the S809 airfoil (laminar separation bubble, c_l, c_d). Use for high Reynolds number flows – airfoils, flat plates, channels, wakes.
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
| `IncompressibleNavierStokesSpalartAllmarasTrans` | incompressible | p, u, v, ν̃ | incompressible SA-BCM (same parameters `tuInf`, `xi1`, `xi2`), verified on T3A |

Flow parameters (`reynolds`, `pIn0`, `pOut`, … or `VIn`, `viscosity`) as for the laminar models,
`isFlowViscous` is not given. Output quantities: `mut` (SA: ν_t/ν; k-ω: μ_t/μ with the unlimited ω), `k, omega`
(k-ω, dimensional), `turbulentviscosity` (legacy SST).

## Turbulence parameters

* SA: `vtIn` = ν̃/ν at the inlet (3 = fully turbulent free stream, 0.1 – laminar oncoming flow),
  constants `sigma cb1 cb2 ka cw2 cw3 cv1 ct1–ct4 Prt C_prod` from the template (required).
* SA-BCM (`SpalartAllmarasTrans`): in addition `tuInf` = free stream turbulence intensity in percent at the leading edge,
  `xi1 = 0.002`, `xi2 = 0.02`. **`vtIn` must be small**: Term2 of the intermittency, ν_t/(ξ₂ν), with `vtIn = 3`
  already gives γ ≈ 1 in the boundary layer and the flow is turbulent from the leading edge (checked on T3A). `vtIn = 0.1`
  is enough for bypass transition at high Tu (T3A), but for natural transition at low Tu (airfoil, S809) use
  `vtIn = 0.01–0.025` (NASA TMR): with 0.1 the small γ ≈ χ²/2.7 from Term2 times the large vorticity at the leading edge
  lets ν̃ grow in the laminar boundary layer and the airfoil becomes turbulent from x/c ≈ 0.03. Plain SA
  without the transition model is turbulent from the leading edge even with `vtIn = 0.1`.
* The compressible SA models use the negative SA (Allmaras, Johnson, Spalart 2012) for ν̃ < 0 (DG undershoots):
  ν_t = 0, a restoring source and the diffusion coefficient ν + ν̃ f_n. Small negative values of ν̃ in `We.txt` are normal.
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
  Vertices that belong to no element (an unused vertex left by a mesh script) get the distance 0; before this fix they
  stopped the computation with "distance function could not be computed".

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
* **Lifting bodies: the starting vortex.** The time step is global, so the way to the steady state is a physical
  transient: the starting vortex (−Γ) is shed at the trailing edge and convects with U∞ (M = 0.15: U∞ = 0.177, one chord
  per 5.6 time units). At t ≈ 30 it is only ~5 c behind an airfoil, and its downwash lowers the effective angle there
  (S809 at 4°: by ~0.5°). The surface force is then tilted backwards: the pressure drag is too high by about c_l·Δα, and
  c_l creeps up for t ~ 100+. Symptoms: the pressure drag grows with c_l (S809: 0.0097 at 4° vs 0.0022 at 0°) while the
  wall shear and the trailing-edge boundary layer are the same; `scripts/far_field_fit.py` (fit of uniform flow + vortex
  + multipoles on circles) gives c_l(KJ) falling with the radius and α_eff < α. Remedy: `scripts/far_field_reset.py`
  replaces the field beyond r = 2–4 c by the steady potential flow with the current c_l (state saved, then
  `continueComputation = true`). Repeat with the new c_l when it has changed; keep r1 ≥ 2. The blend alone wipes the
  wake velocity deficit (ν̃ kept); the deficit re-forms from x ≈ r1 and its front blew up in the 1e−5 thick wake-cut
  cells twice (S809: 7 time units after the reset, at x ≈ 3). The script therefore fills the wake strip downstream of
  r1 with the profile of the wake column at x = 0.15 + r1 (the same fix repairs a state that crashed this way:
  forces were still sane, the bad cells sat on the wake cut). CFL 600 instead of 300 also halves the wall time per
  time unit.
* **C-mesh wake cut at an angle of attack.** The cut cells keep the wall spacing (1e−5) far downstream. The real wake
  follows the flow (S809 at 4°: y ≈ +0.05 at x = 2.8, slope ~1.5–2°), so a horizontal cut lies in the free stream
  behind x ≈ 2, where ν̃ undershoots to χ ≈ −2 (SA-neg) and blows up within 3–4 steps (residuum of the ν̃ equation
  1 → 500; the flow equations stay at 1e−3). Generate the mesh with the cut along the wake
  (`s809_mesh.py … H_LE WAKE_DEG`, WAKE_DEG ≈ α/2). Stopgap on an existing run (it blew up every ~200 steps): in the
  saved state set ν̃ = ν̃∞ in the cut band |y| < 0.003 behind x = 2.6 (clipping the negative ν̃ alone is not enough,
  the seed is an oscillation 0–60 of χ inside one cut cell) and continue. A guard script doing this on
  residuum > 5 carried the S809 4° run from t = 44 to 89 (c_l 0.63–0.65, c_d 0.0052–0.0067), but after ~20 such
  restarts the forces went into a global oscillation (c_l 0.43–0.71, c_d < 0) – not a substitute for the aligned cut.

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

Result (verified, SA source term in the NASA TMR compressible form with the S̃ limiter, source not clipped): steady RANS,
BDF1, adaptive CFL (`CFL = 0`, `maxCFL = 1000`), residual 9.5e−7 after 1870 steps (35 min). With the adaptive CFL the residual
of the SA equation can hold the CFL around 40–50 for a long time with the residual stagnating around 1e−3, then the CFL rises
to ~1000 and the residual drops by 3 orders within a few hundred steps – a long plateau at the beginning is no reason to intervene.

| x | Re_x | c_f FlowPro | 0.0576 Re_x^−0.2 | White | deviation from White |
|---|---|---|---|---|---|
| 0.26 | 2.6e5 | 0.00409 | 0.00477 | 0.00489 | −16 % |
| 0.48 | 4.8e5 | 0.00375 | 0.00420 | 0.00431 | −13 % |
| 0.97 | 9.7e5 | 0.00338 | 0.00365 | 0.00378 | −10.5 % |
| 1.55 | 1.5e6 | 0.00316 | 0.00333 | 0.00348 | −9 % |

y⁺ of the first cell ≈ 2.1. The flow is fully turbulent (laminar Blasius would give a 5× smaller c_f), but c_f is 9–16 %
below the correlations. The larger deviation near the leading edge: the correlations assume turbulence from the leading
edge and the mesh is coarse there in the x direction (50 cells, `gx = 20`); the systematic ~9 % downstream is a property of
this p = 1 discretisation (40 cells across the layer), not checked on a finer mesh yet. An older version clipped the SA
source at −100 (`limitDestruction`) and gave c_f only 2.5–11 % low, but only by chance: at higher Re the clip
cuts the near-wall destruction (≈ c_w1 κ² u_τ² Re in solver units) and inflated c_f on the S809 airfoil 3×.

## Verification – turbulent flat plate, k-ω (SST-2003, Wilcox 2006)

The same plate (Re = 10⁶/m, M = 0.2 compressible, or incompressible `VIn = 1, 0`, `viscosity = 1e-6`), finer at the
wall: `python FlowPro/simulations/skills/make_plate.py <geom>/mesh 45 2e-5` (12+50 × 45 quadrilaterals, first cell
2e−5 → y⁺ ≈ 0.8, which the ω wall condition needs) and `MeshGenerator2D.jar --batch`. Free stream `tuIn = 1`,
`mutRatioIn = 10`, `omWallFactor = 10`. Parameters: `examples/plate_kw.txt` (compressible), `examples/plate_inc_kw.txt`
(incompressible).

* **Start with a fixed CFL.** The adaptive CFL from the first step (CFL 1 → 31 in 9 steps) blows up at step ~10: the
  boundary layer is only 2–3 cells thick, the shear S ~ 7000 makes the k and ω sources stiff (time scale ~5e−4 < dt) and
  one Newton iteration per step oscillates ω̃ by ±85 at the edge of the young layer. Use staged fixed CFL in both cases:
  compressible 5 / 50 / 500 (100 / 200 / 2000 steps, residual 2e−6 at t ≈ 28, ~28 min with 4 threads); incompressible
  5 / 50 / 500 (40 / 100 / 1500 steps, `umfpack`), residual 1e−7 after ~400 steps of the last stage. The compressible
  start "CFL 5, then `continueComputation = true`, `CFL = 0`" stalls at CFL ≈ 5 with residual ~7e−3 (also without the
  bounds below), the adaptive CFL from the very first step reached 3e−5 and stagnated.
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
1.5–2 %. The peak μ_t/μ at x = 1 is 58 (Clauser estimate 0.0168 U δ*/ν ≈ 50). The table is the model of 4b0e79b;
the bound `gradOmegaLimit = 1` (below) raises c_f by 1.2–1.5 % (incompressible 0.00343, compressible 0.00337 at x = 0.97).

## k-ω on coarse walls, y⁺ ≈ 13 (plate13)

Plate of the k-ω verification with first cell 3e−4 (`make_plate.py <dir> 30 3e-4`, 1,860 quads), incompressible SST,
Re = 10⁶/m, staged CFL 5 / 50 / 500 (`FlowPro/simulations/skills/plate13`, cases `sst_g1`, `g_*`, `t_*`, `a6_*`).
The cascade (cascade13t) has this wall resolution. **The fixes below work on the plate, not on the cascade** (last bullet).
Full record: `ModuleProjects/Equations/IncompressibleFlow/KOmega_SST_findings.md`.

* **Without bounds** the ω̃ = ln ω equation diverges at t ≈ 0.04 (independent of CFL 5 / 1 / 0.5, i.e. not a time step
  problem): at the edge of the under-resolved layer the source (ν + σ_ω ν_t)|∇ω̃|² is ~100× the destruction βω (in the
  exact solution 2/3 in the viscous sublayer, 0.34 in the log layer). `gradOmegaLimit = 1` (default) bounds it smoothly,
  x/(1 + (x/L)⁸)^(1/8) with L = βω; a sharp min/max gave two-step residual cycles at CFL 500.
* With the bound plate13 converges to < 1e−6 in ~160 steps (7 min) for `tuIn` 1 and 5, `mutRatioIn` 1–100,
  `omWallFactor` 10 and 100, Wilcox 2006. c_f (momentum integral) 0.00369 at x = 0.97, +9 % vs. the y⁺ 0.8 plate;
  ν_t/ν at the first node 2.9, peak 65.
* **Low free stream turbulence (`tuIn` ≤ 0.5) still diverges** at t ≈ 0.05: k is produced at the leading edge (400 × k∞),
  undershoots to k < 0 at the layer edge and its spurious gradient makes the cross diffusion ∇k·∇ω̃/ω (small ω∞)
  drive ω̃ below the free stream value. Remedy: artificial viscosity on k and ω̃ only, `dampInnerTol = 1`,
  `dampInnerCoef = 0, 0, 0, ν, ν` (ν = 1/Re in solver units; the k-ω models keep their own sensors for k and ω̃):
  `tuIn = 0.5` converges, c_f −1 %. Coefficient 10 ν also stabilises `tuIn = 0.2` and `omWallFactor = 1` but lowers
  c_f by 7 % (100 ν: −30 %). `tuIn = 0.1` failed with every tested remedy. Not tested for the compressible model.
* Tried without success: bound of the cross diffusion (`crossDiffusionLimit`, default 0; symmetric 1 raised the
  compressible y⁺ 0.8 c_f by 5–11 %, 3 and 5 did not stabilise `tuIn = 0.1`, the negative side only cycled), Kato–Launder
  production, extra diffusion of k only where k < 0, limiting Δω̃ (the instability is not in the time step).
* **SA on this mesh is no reference:** SA on plate13 gives c_f 0.0104 at x = 0.97 (+176 % vs. White, momentum integral),
  ν_t/ν = 16 at the first node instead of ~1.5. `scripts/plate_cf.py` (ν ∂u/∂y in the first cell) is misleading at
  y⁺ ≫ 1: most of the wall shear goes through the interior penalty `c_IP (W_L − W_R)`, `c_IP = penalty`, which is not
  scaled by the viscosity (DGpureIncompressible). Use the momentum integral cf/2 = dθ/dx + (2 + H) θ/U_e dU_e/dx
  instead, `scripts/plate_momentum_cf.py OUT_D1` (it agrees with ∂u/∂y on the y⁺ 0.8 plate).
* **The cascade is not solved.** cascade13t with `tuIn = 0.5`, `gradOmegaLimit = 1` and the artificial viscosity ν on k
  and ω̃ (40 steps, CFL 5): at 14 m/s the residual jumps to 861 (step 19), falls to 0.63 and grows again to 1.07 at the
  end; at 30 m/s it blows up at step 34 (without the fixes at step 21). k-ω was not run on a cascade mesh with y⁺ ≈ 1.

## Near-wall resolution check of SA in a cascade (y⁺ 13 vs. 1.6)

Incompressible SA (`vtIn = 0.1`), cascade of NACA 0010 blades at Re = 1.3e5 (20 m/s), one blade pitching by 1°, p = 1. The
first cell was reduced from 2e−3 c (y⁺ 12.8) to 2e−4 c (mean y⁺ 1.6, maximum 4.2). The mean moment changed by only 2 %,
but the unsteady response changed more: the own-blade damping by −16 %, the damping at single interblade phase angles by
−26 to +3 %. Steady forces that hardly change are therefore no evidence that the mesh is fine enough for unsteady
coefficients. Only one model, one velocity and one refinement were tested, so it is not shown that y⁺ 1.6 is converged.
* **Experimental options, all off by default** (incompressible model, `KOmega_SST_findings.md` has the full table; none
  meets all the criteria): `omegaForm = regularized` with `limitGradK = true` converges on plate13 without artificial
  viscosity down to `tuIn = 0.2` (0.1 cycles), but c_f on the y⁺ 0.8 plate is 2.4 % low and the start-up fails on a finer
  plate (y⁺ 0.4). `gradKWidth = 10` fixes `tuIn = 0.1` and that start-up, but fails for `mutRatioIn = 100`.
  `penaltyCoef` (penalty per equation, also in the core for other models): 0.01 for k and ω̃ in the log form makes
  `tuIn = 0.5` converge, but `mutRatioIn = 1` and Wilcox 2006 fail. A P0 start (`order = 1`, `p0Gradient = true`,
  `convectiveFluxType = upwind`, then P1 from the P0 cell averages in `initW.txt`) makes `regularized`, alone or with
  `limitGradK = true` and `gradKWidth = 10`, converge in all 11 plate cases in single runs, but only with k of the
  initial condition limited to 0.01 U². On the y⁺ 0.4 plate, both fail for one of three start fields changed by 1e-8,
  so this start is not robust. Without the limit, P1 fails in 4 cases; the trigger is a k peak of P0 at the leading edge
  (the production in a coarse wall cell uses the velocity jump to the wall, the wall momentum flux is only viscous;
  leaving the jump out of the sources removes the peak, but for SST with `tuIn = 0.1` P1 still does not converge). `p0Production = true`
  (production in the P0 wall cells from the momentum fluxes) also removes the peak, but does not replace the limit: in
  single runs 42 of 54 cases converge (43 with the limit), for `regularized` alone with `tuIn` 0.2 and 0.1 it is worse
  (1 of 6 perturbed starts converges, 5 of 6 with the limit). Leave it off. Check a success or failure near the
  stability limit with several slightly perturbed starts, a single run is not reliable. The failures on the
  y⁺ 0.4 plate start where k is near zero or negative (free-stream cells in front of the plate, the first wall
  cell behind the leading edge), often as an exact period-2 cycle of the residual; refining the flat cells
  upstream does not remove them (`regularized` then stagnates in every run). The cause is probably a
  non-smooth switch in the model together with the undamped Newton step. The period-2 cycle is the F1 collapse:
  with max(k, 0) = 0 in arg1, F1 = 0 even at the wall; a floor kF1 = max(k, 1e-6 kIn) (option `kF1Floor`,
  also part of `limitGradK`)
  removes it. The remaining failures upstream at the symmetry line are not caused by the other switches of the
  closure nor by the Lax-Friedrichs flux; damping the Newton update by 0.5 together with the floor converged
  in 16 of 16 perturbed starts on plate04 and plate04x, damping without the floor ends in a period-4 cycle
  (options `kF1Floor = true` and `newtonRelax = 0.5`, the latter a core option for all models; both off by
  default, not tested with A, A10 or the compressible model). The
  limit was tuned on these cases (0.02 fails in one and 0.05 in all three cases tried), a script applies it (it is not
  an option), and c_f on the y⁺ 0.8 plate stays 2.1–2.4 % low. Do not use these options for production runs.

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

**Incompressible SA-BCM** (`IncompressibleNavierStokesSpalartAllmarasTrans`): the same T3A case with `DGpureIncompressible` +
`BDFIncompressible` (`VIn = 1, 0`, `viscosity = 2.7777777778e-6`, i.e. Re = 3.6e5 per m, `linearSolver = umfpack`, staged CFL
5 / 50 / 500) converged to a residual 1e−7 in ~400 steps (t ≈ 5, 25 min, 4 threads); onset at Re_x ≈ 1.5e5, end at ≈ 2.2e5,
the turbulent c_f within 2 % of the experiment at Re_x = 3.6e5 (the incompressible model does not show the 7–13 % underprediction
of the compressible one). Plain incompressible SA with `vtIn = 0.1` is turbulent from x ≈ 0.05.
**Give `viscosity`, not `reynolds`, for the incompressible SA models**: with `reynolds` only, the dimensionless molecular
viscosity used in ν̃/ν is not set (division by zero) and the linear solver fails in the first step.

## Verification – natural transition, S809 airfoil (SA-BCM)

S809 (NREL wind turbine airfoil), Re = 2e6, M = 0.15, Delft low-turbulence tunnel, Tu = 0.02–0.04 % → `tuInf = 0.035`,
`vtIn = 0.01`. Experiment (Somers 1997, transition from fig. 15, c_l / c_d from fig. 22): `examples/s809_exp.txt`;
with a laminar separation bubble the measured x_T is the turbulent reattachment. Parameters: `examples/s809_bcm.txt`.
Mesh: `scripts/s809_mesh.py` (C-mesh of thin blocks, R = 25 c, 320 wall segments, first cell 1e−5, 26,880 quads).

```
python <this skill>/scripts/s809_mesh.py simulations/skills/s809/mesh 5e-4 [WAKE_DEG]
java -jar MeshGenerator2D.jar --batch simulations/skills/s809/mesh/geometry.geo2d simulations/skills/s809/mesh
java -jar FlowPro.jar run -g skills/s809 -s bcm        # CFL 50, then continueComputation = true, CFL 600
java -jar FlowPro.jar postprocessing velocity pressure -ftxt -d1 -g skills/s809 -s bcm -oout_d1
python <this skill>/scripts/airfoil_surface.py simulations/skills/s809/bcm/out_d1 simulations/skills/s809/mesh \
    --re 2e6 --mach 0.15 --alpha 0 --exp-tr 0.56 0.50
```

| | c_l | c_d (friction + pressure) | upper: onset / sep. / reatt. | lower: onset / sep. / reatt. |
|---|---|---|---|---|
| experiment 0° | 0.15 | 0.0069–0.0071 | x_T = 0.56 | x_T = 0.50 |
| SA-BCM 0° (t = 73) | 0.155 | 0.0059 (0.0034 + 0.0025) | 0.56 / 0.50 / 0.63 | 0.49 / 0.45 / 0.50 |
| SA (fully turbulent) 0° | 0.11 | 0.0108 (0.0079 + 0.0029) | – | – |
| experiment 4° | 0.55 | 0.007 | x_T = 0.53 | x_T = 0.51 |
| SA-BCM 4° (t = 44) | 0.60 | 0.0083 (0.0028 + 0.0055) | 0.54 / 0.50 / 0.56 | 0.52 / 0.46 / 0.53 |
| SA-BCM 4° (t = 60–89) | 0.64 ± 0.01 | 0.0052–0.0067 | – | – |

SA-BCM predicts the laminar bucket: the transition through a laminar separation bubble at x ≈ 0.5 on both surfaces
within 0.01–0.03 c of the measurement (the reattachment on the upper surface at 0° is 0.07 c late), half the friction
drag of fully turbulent SA and c_d 15–25 % below the measured 0.007. c_l at 0° matches; at 4° it is 0.04–0.09 too high
(the measured angles are not corrected for the tunnel walls) and was still drifting – the 4° case never converged:
* the starting vortex kept c_d,p too high until the far field was reset (see *Lifting bodies* in the Solver section),
* the horizontal wake cut of the mesh leaves 1e−5 thick cells in the free stream under the rising wake and ν̃ blows up
  there every ~200 steps (see *C-mesh wake cut*); generate lifting cases with `WAKE_DEG ≈ α/2` (not yet verified).
Convergence is slow: one chord takes 5.6 time units (U∞ = 0.177), the 0° case needs t ≈ 70 (~13 chords, ~1 day with
8 threads at CFL 600); the residuum stays ~1e−2 (0°) to ~1 (4°, ν̃ equation), so judge convergence by the forces.
