# k-ω SST (IncompressibleNavierStokesKOmega): divergence on wall-function-resolution meshes

**Status (30 Nov 2026):** with the bound `gradOmegaLimit = 1` the y⁺ ≈ 13 plate converges for `tuIn ≥ 1`, with
additional artificial viscosity on k and ω̃ also for `tuIn = 0.5`. The cascade still does not run. The sections
"Where it fails" to "Directions" describe the model of 4b0e79b, i.e. without the bound, unless they say otherwise.

Findings from the cascade13 study 3 (28 Nov 2026). The model is verified on the flat plate with y⁺ ≈ 0.8 and works
there. On meshes with a first cell of y⁺ ≈ 10–15, where SA and SA-BCM run without trouble, it diverges. It
needs further development for the DG discretisation before it can be used on the cascade.

## Model state

As committed in 4b0e79b:

* Unknowns are p, u, v, k and ω̃ = ln ω. The variant is `SST` (Menter SST-2003) or `Wilcox2006`.
* Realizability: ω_r = max(ω, 3 λ_max). The ω̃ equation has the source term `diffW·|∇ω̃|²`, where
  diffW = ν + σ_ω ν_t.
* Wall: k = 0 and ω_w = `omWallFactor`·6ν/(β₁ y₁²) (default 10). y₁ is the element wall distance
  (`elemWallDistance`). The wall is an interior-penalty face.
* Inlet: `tuIn` [%] and `mutRatioIn` (ν_t/ν).

Added afterwards, in the incompressible and the compressible (`NavierStokesKOmega`) model:

* `gradOmegaLimit` (default 1, 0 = off): smooth bound of `diffW·|∇ω̃|²` to `gradOmegaLimit`·βω.
* `crossDiffusionLimit` (default 0 = off): the same kind of bound for the cross diffusion. It did not stabilise the
  runs and changed c_f, so it stays off.
* `combineShockSensors`: k and ω̃ keep their own sensors, so the artificial viscosity can act on them only
  (`dampInnerTol = 1`, `dampInnerCoef = 0, 0, 0, c, c`; compressible `0, 0, 0, 0, c, c`).
* The default bound changes c_f on the resolved plate (y⁺ ≈ 0.8) by +1.2 % at x = 0.97.

The plate13 results are in the skill `flowpro-turbulence`, section "k-ω on coarse walls".

## Where it fails

### Cascade (cascade13t, steady start-up of the URANS runs)

* Mesh: block mesh `passage`, first cell 2e-3 c, y⁺ ≈ 13 at 14 m/s, 35,249 vertices, p = 1.
* Settings: `tuIn = 0.5`, `mutRatioIn = 10`, `omWallFactor = 10`, BDF1, CFL 5.
* Results after 40 steps (t = 0.25), or until the crash:

| U [m/s] | outcome |
|---|---|
| 10 | residual 0.29 (stagnating) |
| 14 | residual 2e4 |
| 20 | residual 7.4 |
| 30 | crash at step 21, `algorithm does not converge` |

* At 14 m/s on blade LOP 0 (x ≈ 0.5 c, lower side), ω reaches 3.7e6 at the first and second off-wall nodes and k
  drops to −0.18.
* Run directories `FlowPro/simulations/cascade13t/steady_SST_U*` hold only these diverged start-ups.

#### Follow-up with the plate13 fixes (28 Nov 2026)

* Same set-up plus `gradOmegaLimit = 1` (smooth limit of `diffW·|∇ω̃|²` to β·ω).
* Artificial viscosity on k and ω̃ only: `dampInnerTol = 1`, `dampInnerCoef = 0, 0, 0, ν, ν`, ν = 1/Re.
* Run directories `cascade13t/kw_av_U14` and `kw_av_U30`.

| U [m/s] | outcome |
|---|---|
| 14 | completes 40 steps; the residual jumps to 861 at step 19, falls to 0.63 and grows again to 1.07 at step 40 |
| 30 | residual 1.7e44 at step 34 and 3.5e130 at step 35 (crash) instead of the crash at step 21 |

* The fixes delay the failure but do not stabilise the cascade, although the same combination converges on plate13
  with `tuIn = 0.5`.
* Likely causes:
  * k over-production at the curved leading edges and stagnation points.
  * Low Re (9e4–2e5) with large laminar regions, where k-ω without a transition model is not valid anyway.
* Next candidates:
  * A production limiter with a lower constant, or Durbin's time-scale realizability limiter.
  * The cascade13y mesh (first cell 2e-4 c, y⁺ ≈ 1).

### Reproducer: flat plate with y⁺ ≈ 13 (seconds per run)

`FlowPro/simulations/skills/plate13/`:

* Mesh: `python FlowPro/simulations/skills/make_plate.py <dir> 30 3e-4`. That is the plate x ∈ [0, 2],
  30 cells across, first cell 3e-4, 1,860 quadrilaterals.
* Flow: Re = 1e6 per unit length, `tuIn = 1`, `mutRatioIn = 10`, BDF1, umfpack, p = 1.
* Baseline (`sst/`, `omWallFactor = 10`, CFL 5): blows up at step 25 (t ≈ 0.04).
* Snapshots `sst/s10`, `s18`, `s22` and `s24` show the growth.
  * At step 24, ω̃ oscillates between about +700 and −700 (±inf in places) in the **2nd and 3rd cell rows above the
    wall at x ≈ 0.06**.
  * k peaks at the leading edge.
* `sst_w1/` and `sst_w3/` are the same case with `omWallFactor` 1 and 3.

| change (plate13) | result |
|---|---|
| baseline, CFL 5 | fails at t = 0.04 |
| CFL 1, CFL 0.5 | fail at the same physical time, so it is not a time-step problem |
| `omWallFactor = 3` | fails at t = 0.05 |
| `omWallFactor = 1` | survives CFL 5 to t = 0.41, fails after the switch to CFL 50 (t = 0.14 of that stage) |
| `omWallFactor = 0.1` | fails at t = 0.06 |
| cap `diffW·|∇ω̃|² ≤ C·β·ω` (trial code, reverted) | C = 1 and 10 survive 150 steps, C = 3 fails |
| `variant = Wilcox2006` | survives 150 steps |
| `mutRatioIn = 1` | survives 150 steps |
| `tuIn = 0.1` | survives 150 steps, but residual 6.5 |

## Interpretation

* The instability sits in the **ω̃ = ln ω equation at the outer edge of the under-resolved boundary layer**, not at
  the wall.
* Across one cell, ω̃ falls steeply from the wall value (ω_w ∝ 1/y₁²) to the free-stream value.
  * A linear DG polynomial cannot represent that profile and overshoots.
  * The undershoot makes ω → 0, so ν_t = k/ω and the `diffW·|∇ω̃|²` source both grow without bound.
* The wall value only moves the failure earlier or later.
* The outcome flips between fail and survive under small, unrelated parameter changes (e.g. cap C = 1 and 10 survive,
  C = 3 fails). The case is marginal, so none of the "surviving" variants is a fix.
* With y⁺ ≲ 1 the near-wall ω̃ profile is resolved and the model runs (verified plate, `examples/plate_inc_kw.txt`).

## Directions for the DG development

1. **Limit the ω̃ update per Newton step.** Under-relax or clip Δω̃ (e.g. |Δω̃| ≤ 1–2) so the overshoot cannot run
   away while the boundary layer forms.
2. **Bound the cross-diffusion-like source `diffW·|∇ω̃|²`.**
   * Use a physically motivated limit instead of the ad-hoc cap.
   * Or move the term to the implicit side with a positivity-preserving linearisation.
3. **Lower bound on ω̃ relative to the local strain.** ω ≥ C_lim·|S|/√β* (Wilcox 2006 stress limiter) also in the SST
   variant, so ν_t cannot explode where ω undershoots. The current lower bound is only 3 λ_max.
4. **Shock-capturing-type artificial viscosity on ω̃ (and k).** Use a sensor on the inter-element jump of ω̃
   (`artificialViscosity.txt` exists in the solver).
5. **Wall treatment for y⁺ ≫ 1.**
   * Use a blended ω_w (Menter's automatic wall treatment, mixing the viscous 6ν/(β₁y²) and the log-layer
     u_τ/(√β* κ y) values).
   * Or impose ω weakly via the analytic near-wall profile instead of a point value. The element average `Wavg`
     (`solutionAverage = true`) could give a u_τ estimate.
6. **Verification ladder.**
   * plate13 (y⁺ 13) has to converge to a residual of 1e-6 with a c_f within a few % of the y⁺ 0.8 plate.
   * Then S809 / T3A, then cascade13t.

Alternative that needs no model change: the cascade mesh cascade13y with a first cell of 2e-4 c on the blades
LOP −3 to +3. It has 40,516 elements (+17 %) and a mean y⁺ of 1.6 on LOP 0 (SA, 20 m/s). The SA reference at 20 m/s is
computed on it; k-ω has not been run there yet.

## Files

* Model: `ModuleProjects/Equations/IncompressibleFlow/src/main/java/flowpro/user/equation/IncompressibleNavierStokesKOmega.java`.
* Compressible model: `ModuleProjects/Equations/Aerodynamics/src/main/java/flowpro/user/equation/NavierStokesKOmega.java`.
* The model is part of the regular build (`gradlew build`). The side deployment `FlowPro/deploy_kw/` from the
  development and the directories in `FlowPro/simulations` named here are local and not versioned.
* Cascade case setup: `FlowPro/simulations/cascade13/scripts/setup_cases.py` (`MODELS["sst"]`) and `chain_highU.sh sst`.

## Literature-based changes (k-ω session, 30 Nov to 7 Dec 2026, uncommitted)

**No tested variant meets all the criteria; the defaults are unchanged.** With the P0 -> P1 start and a limited initial k
(below), R and A10 converge in all 11 cases in single runs, but both fail on plate04 for one of three start fields
changed by 1e-8 ("Sensitivity"). c_f on plate08 is still 2.4 % and 2.1 % low (criterion 2 %). Plan and literature review:
`~/.claude/plans/pou-vej-e-tinu-moonlit-blossom-of-914f8162-*.md`. Incompressible model, no artificial viscosity, staged
CFL 5 / 50 / 500. Not deployed, not run on the cascade, not ported to the compressible model.

### New optional parameters

With the default values, SST (log form) and SA give bitwise the same solution as the deployed version (20 steps, plate13).
The final code (with `p0Production`) was compared with the version before the P0 options: bitwise the same solution for
SST and SA, order 2 and the old order 1. With `p0Gradient`, upwind and `p0Production` off, it is bitwise the same as the
version before `p0Production` (D and A, tuIn 1). Both: 20 steps, plate13, 1 thread, `r9_*`, order checked in the logs. All 5
core tests pass. **Correction:** the earlier claim for order 1 relied on `r8_*_o1`, but these runs used order 2
(`order = 2` in parameters.txt), so order 1 had not been tested until `r9_*`.

* `penaltyCoef` (core; DG, DGpure and DGpureIncompressible, rejected by DGjacobi and DGpureFast): factors of `penalty` of
  the individual equations. `penalty` is not scaled by the viscosity; in the DG papers read in full (BR2) it is.
* `omegaForm = regularized` (default `log`; incompressible model only): the unknown is w^ = ln(omega) - g,
  g = ln(omegaIn + 6 nu/(beta1 y^2)). The wall value is 0, `omWallFactor` and `gradOmegaLimit` are not used.
  * Own derivation after Tomboulides et al. 2018; the paper of Pueblas and Gisbert 2024 was not available.
  * Residuals of the w equation of the two forms agree to 3e-8 for smooth profiles (SST, Wilcox, moving mesh velocity).
  * The solution files of the two forms are not interchangeable. grad y is not rotated with a moving mesh.
* `limitGradK = true` (default false): grad k -> 0 in the cross diffusion and in F1 where k < 0. The factor rises smoothly
  to 1 at k = `gradKWidth` * kIn (default 0.01). For k <= 0 the original code gives F1 = 0 even at the wall, i.e. the
  full cross diffusion with a spurious grad k.
* `kF1Floor = true` (default false; incompressible k-ω model only): k in arg1 of F1 at least 1e-6 kIn, i.e.
  kF1 = max(k, 1e-6 kIn) instead of max(k, 0). It removes the F1 collapse at k <= 0 (the period-2 cycle, see "Which
  switch"). `limitGradK = true` already contains it. The compressible `NavierStokesKOmega` has no such option.
* `newtonRelax` (core, default 1, allowed (0, 1]): the Newton update is W += newtonRelax * dW (`Element.updateW`), for all
  models and all implicit solvers (local, KSP, Schwarz). With `newtonIters` > 1 every iteration is damped, so an unsteady
  run needs more iterations for the same tolerance. Values outside (0, 1] stop the run with an error.
* `p0Gradient = true` (core, only `order = 1` of DGpureIncompressible, default false): viscous flux from the jump
  (W_R - W_L)/dL (`beta0` = 1 instead of 0) and a Green-Gauss gradient with averaged face values in the source term (the
  lifted gradient for P0). The Jacobian includes the dependence of the source term on the neighbours.
* `p0Production = true` (core and incompressible k-ω model, default false, needs `p0Gradient = true`): production of k in
  the P0 wall elements from the momentum fluxes, see "Production of k in the P0 wall cells". Not recommended.
* `convectiveFluxType = upwind` (incompressible k-ω model, default `laxFriedrichs`): the tangential velocity, k and w~ are
  damped with |u.n| instead of |u|, the pressure and the normal velocity as before.

### Results

Columns: **D** = default (log, `gradOmegaLimit = 1`), **B** = D + `penaltyCoef = 1, 1, 1, 0.01, 0.01`,
**R** = regularized, **A** = R + `limitGradK`, **A10** = A + `gradKWidth = 10`. ok = residual < 1e-6, – = not run.

| case | D | B | R | A | A10 |
|---|---|---|---|---|---|
| plate13, tuIn 5 | ok | two-step cycle, 1e-4 | ok | ok | ok |
| tuIn 1 | ok | ok | ok | ok | ok |
| tuIn 0.5 | fails | ok | ok | ok | ok |
| tuIn 0.2 | – | fails | fails | ok | ok |
| tuIn 0.1 | fails | fails | fails | two-step cycle, 0.06 | ok |
| mutRatioIn 1 | ok | fails | ok | ok | ok |
| mutRatioIn 100 | ok | ok | ok | ok | fails (step 14) |
| Wilcox, tuIn 1 | ok | fails | ok | ok | ok |
| Wilcox, tuIn 0.1 | – | – | ok | ok | ok |
| plate08 (y+ 0.8), c_f at x = 0.97 | 0.00343 | 0.00343 | 0.00331 | 0.00331 | 0.00332 |
| difference from 0.00339 (criterion 2 %) | +1.2 % | +1.2 % | -2.4 % | -2.4 % | -2.1 % |
| plate04 (y+ 0.4) from the start | – | – | fails (step 97) | fails (step 117) | ok, c_f 0.00345 |

* The reference (log, `gradOmegaLimit = 0`) is not grid converged: 0.00339 on plate08, 0.00347 on plate04 (90 cells
  across, first cell 1e-5).
* R on plate08 had a residual spike of 3e4 at step 47 before it converged; A and A10 did not.
* Restart of plate04 from the converged A10 solution (150 steps, CFL 500): neither R nor A fails. The failures there are
  mainly start-up failures. Both give c_f 0.00341 (about -1.7 % vs. 0.00347), but they are not converged (residual
  1.7e-4 for R, stagnating at 1.4e-3 for A). So `gradKWidth = 10` raises c_f by about 1 % on plate04, and the -0.6 %
  of A10 vs. the log form is partly an effect of the width.
* Weak point of the regularization: near the leading edge the omega layer is much thinner than the reach of g
  (y ~ 2e-3), so w^ has to cancel g (w^ ~ -4 at x = 0.003) and is steep there. Not proven to be the cause of the failures.
  Multiplying the constant omegaIn in g by 10 failed on plate04 earlier (step 86); that option was removed.
* Low tuIn: k undershoots by ~1 % of its maximum at the edge of the layer, which is many times the free stream k. The
  cross diffusion divides its gradient by the small free stream omega. `limitGradK` and the Wilcox model (no negative
  cross diffusion) help, which supports this explanation but does not prove it. The tuIn = 0.1 cycle of A is at and just
  upstream of the leading edge; CFL 50 and `gradKWidth = 1` do not remove it.
* `penaltyCoef` without `gradOmegaLimit` (log form): tuIn 1 converges with 0.01 and 0, c_f on plate08 is 0.00341 with
  0.01. tuIn 0.5 and 0.2 and mutRatioIn = 1 fail with 0.01, so it does not replace the bound. With the bound and
  tuIn = 0.5, the factors 0.1 and 0.01 converge, 0 needs `beta0 = 4`.
* Global `penalty` (log form, with the bound): 0.1 fails for tuIn = 1 and converges for 0.5; 0.01 converges for both;
  0 converges for 1 and fails for 0.5. No setting converges for tuIn = 0.1. On SA, 0.01 gave a 21 % slip at the wall.
* In the regularized form, `penaltyCoef` 0, 0.01 and 0.1 for k and w^ did not help for tuIn 0.2 and 0.1. With
  `limitGradK`, 0.01 made no difference for tuIn 1 and 0.2 and failed for tuIn = 0.1.
* c_f on plate13 (x = 0.97, no criterion): D 0.00369, B 0.00404 (tuIn = 0.5) and 0.00407 (tuIn = 1), R and A 0.00297.

### P0 -> P1 start-up

P0: `order = 1`, `p0Gradient = true`, `convectiveFluxType = upwind`. P1: default (Lax-Friedrichs) flux, initial condition =
P0 cell averages (`initW.txt`). Both use the stages CFL 5 / 50 / 500. P1 starts as a new computation, so its residual is
normalised by its own first steps and "< 1e-6" is not strictly the criterion of the table above. Check: for A10, the 8
plate13 cases that converge from both starts (P0 with the limit below) give the same solution (max. difference 4e-6 in u,
5e-8 in k, 1.3e-4 in w^).

**P0 solution** (SST, plate08, tuIn 1; c_f from the wall flux at x = 0.94, White 0.00380):

* Old P0: no boundary layer, u = 1 up to the wall (no viscous flux).
* `p0Gradient` with Lax-Friedrichs (A): c_f 0.0167, no turbulent layer. The dissipation of the flux, about |u| dy / 2, is
  much larger than nu (estimate for the wall cells of plate13: about 60 nu for u = 0.4).
* `p0Gradient` with upwind: c_f 0.00350 (D) and 0.00348 (A), i.e. -8 %.
* The first version of the Jacobian left out the neighbours in the source term, and A failed at step 158. A finite
  difference check found the dependence of the production on the neighbour's u completely missing. With it, A
  converges. Errors of 1 to 4 % remain, mainly in the derivatives with respect to v. They were there before this fix;
  the kink of |u.n| is a possible cause (not proven).
* R, A and A10: P0 converges in all 11 cases. D and B (log form, the same P0 steps and final residuals): P0 fails on
  plate13 for tuIn 0.2 and 0.1 and for Wilcox (tuIn 1 and 0.1). D with tuIn 0.1 failed with both versions of the Jacobian.

**P1 from the unchanged P0 solution** (`pp_*`) converges on plate08 (all five) and plate04 (D, R, A, A10; B was not run).
On plate13 it is worse than the direct start: 17 P1 runs fail, all in the first stage (CFL 5), residual files of 6 to 17
lines (this includes the lines of the later stages, which the script started after the failure): R, A and A10 for tuIn 0.2
and 0.1, Wilcox with tuIn 0.1 and mutRatioIn 100; D for tuIn 0.5 and mutRatioIn 100; B for tuIn 1 and 0.5 and
mutRatioIn 100. B with tuIn 5 stagnates at 3e-5.

**Trigger: the peak of k in the P0 solution at the leading edge.** In the 6 checked P0 solutions on plate13 (A), k is 0.12
to 0.15 in the wall cell at x = 0.01, almost independent of tuIn (0.0064 to 0.0066 near x = 0.97). On plate08 the maximum
is 0.0106. The cause is in "Cause of the k peak" below. One change at a time; tuIn 0.2 / tuIn 0.1 / mutRatioIn 100, all six
runs fail without a change:

| change of the P1 start | A | A10 |
|---|---|---|
| k of the initial condition limited to 0.01 (`kcap`) | ok / stagnates, 6e-4 / ok | ok / ok / ok |
| 200 steps with CFL 0.5 first (`cfl`) | ok / stagnates, 6e-4 / ok | ok / fails / ok |
| upwind flux also in P1 (`up`) | fails in all three | fails in all three |

The limit only changes the initial condition, for A10 in 38 (tuIn 0.1) and 32 (mutRatioIn 100) of 1860 cells on plate13,
2 cells on plate08 and none on plate04. The A10 run on plate04 with the limit is therefore a repetition, not further
evidence.

**All cases with the limit 0.01** (`qq_*_kcap`; "P0" = failed already in P0, so P1 was not run):

| case | D | B | R | A | A10 |
|---|---|---|---|---|---|
| plate13, tuIn 5 | ok | stagnates, 4e-5 | ok | ok | ok |
| tuIn 1 | ok | ok | ok | ok | ok |
| tuIn 0.5 | ok | ok | ok | ok | ok |
| tuIn 0.2 | P0 | P0 | ok | ok | ok |
| tuIn 0.1 | P0 | P0 | ok | stagnates, 6e-4 | ok |
| mutRatioIn 1 | ok | ok | ok | ok | ok |
| mutRatioIn 100 | fails (CFL 5) | ok | ok | ok | ok |
| Wilcox, tuIn 1 | P0 | P0 | ok | ok | ok |
| Wilcox, tuIn 0.1 | P0 | P0 | ok | ok | ok |
| plate08, c_f at x = 0.97 | 0.00343 | 0.00343 | 0.00331 | 0.00331 | 0.00332 |
| difference from 0.00339 (criterion 2 %) | +1.2 % | +1.2 % | -2.4 % | -2.4 % | -2.1 % |
| plate04, c_f at x = 0.97 | 0.00349 | not run | 0.00343 | 0.00343 | 0.00345 |

* Each entry of the table is one run. Some results change with a 1e-8 change of the start ("Sensitivity").
* With the limit, 15 of the 17 failed runs converge. A with tuIn 0.1 stagnates, D with mutRatioIn 100 still fails. D is
  worse than from the direct start for mutRatioIn 100 (fails) and Wilcox with tuIn 1 (fails in P0).
* R now also converges for tuIn 0.2 and 0.1 and A10 for mutRatioIn 100, which fail from the direct start.
* c_f on plate08 is the same as from the direct start. The -2.1 to -2.4 % belongs to the steady solution of the
  regularized variants, not to the start.
* **The limit was chosen after the failures and tested on the same cases.** It is an absolute value for U = 1 (0.01 U^2),
  and a script applies it to `initW.txt`; the code has no such option. Other values were tried only for A10 (tuIn 0.2 /
  tuIn 0.1 / mutRatioIn 100): 0.005 ok / ok / ok, 0.01 ok / ok / ok, 0.02 ok / fails / ok, 0.05 fails in all three. No
  other geometry and no cascade were tested, so this is not a general setting.
* c_f on plate13 with the limit (A10, x = 0.97, no criterion): 0.00297 (tuIn 1), 0.00291 (0.2), 0.00289 (0.1), 0.00298
  (mutRatioIn 100).

### Cause of the k peak of P0 at the leading edge

**The production of k in the first cell at the wall is evaluated with the jump of the velocity to the wall.** The
Green-Gauss gradient of `p0Gradient` uses u = 0 on the wall face. On plate13 (first cell 3e-4) the flow in this cell is not
slowed down yet just behind the leading edge (u = 0.92 to 0.97 at x < 0.01), so S is about 3100, and it multiplies nu_t of
the cell. The momentum flux on the wall face is only viscous (k = 0 there), so this production has no counterpart in the
turbulent momentum fluxes. On plate08 the first cell is 15 times lower (u <= 0.12 at x > 0), its k is negligible.

Budget of k (`P0Budget.java`, sources and face fluxes from the solver, it closes to 2e-12 in the printed cells). Pmom, the
production which agrees with the turbulent momentum fluxes, is an own estimate: sum of nu_t (du)^2 / dL over the inner faces
/ 2. First row of cells, A:

| case | x | k | S | S without the wall jump | P / Pmom |
|---|---|---|---|---|---|
| plate13, tuIn 1 | 0.003 | 0.021 | 3200 | 20 | 196 |
| | 0.0095 | 0.133 | 3100 | 51 | 528 |
| | 0.016 | 0.072 | 3000 | 110 | 158 |
| | 0.048 | 0.0089 | 2400 | 370 | 7.7 |
| | 0.27 | 0.0016 | 1600 | 430 | 1.0 |
| plate13, tuIn 0.1 | 0.0095 | 0.153 | 3200 | 41 | 716 |

In the second to fifth row (x = 0.003 to 0.016, tuIn 1) P / Pmom is 0.9 to 1.0. k of the cell in front of the edge is only
4e-4 (tuIn 1) and 1e-3 (tuIn 0.1), so the peak is produced in the wall cells, which fits its weak dependence on tuIn.

**Test:** the velocity gradient in the source of the selected equations is evaluated without the wall jump (patched copy of
DGpureIncompressible, outside of the source tree). All these P0 runs converge (A, plate13). With the change switched off
(`none`), the patched class gives exactly the solution of the original P0.

| wall jump left out | k_max, tuIn 1 | k_max, tuIn 0.1 |
|---|---|---|
| nowhere | 0.133 | 0.153 |
| k and w~, everywhere (`all`) | 0.0102 | 0.0101 |
| k and w~, x < 0.05 (`allLE`) | 0.0088 | 0.0085 |
| only k, x < 0.05 (`kLE`) | 0.0085 | 0.0084 |
| only w~, x < 0.05 (`wLE`) | 0.143 | 0.139 |
| control: k and w~, x > 0.05 (`allDown`) | 0.133 | 0.153 |

* So the k source in the wall cells near the edge is the cause. The w~ source alone does not remove the peak, and the
  change further downstream does not affect it.
* `all` on plate08 changes neither k_max (0.0106) nor c_f (0.00350).
* `all` is a test, not a fix: it also removes the legitimate production in the wall cell. P0 wall flux 2 nu u1 / (dy / 2) on
  plate13 at x = 0.97, tuIn 1 (not divided by Ue^2): 0.00360 without the change, 0.00362 with `all`, 0.00348 with `allLE`,
  0.00375 with `allDown`.

**P1 from P0 with `all`, without the limit of k** (`kp1_*_all`, P1 with the unchanged FlowPro.jar). Only the 25 plate13 cases
that failed with the unchanged P0 were run, so a regression in the other cases is not excluded. 15 of them converge:

* 13 of the 17 cases that failed in P1: R and A for tuIn 0.2, mutRatioIn 100 and Wilcox with tuIn 0.1; A10 for tuIn 0.2
  and mutRatioIn 100; D for tuIn 0.5 and mutRatioIn 100; B for tuIn 1 and 0.5 and mutRatioIn 100.
* The other 4: R (line 23) and A10 (line 39) with tuIn 0.1 fail in the CFL 5 stage, A10 with Wilcox, tuIn 0.1 in the CFL 50
  stage (line 48), A with tuIn 0.1 stagnates at 7e-4 (6e-4 with the limit). R and A10 converge there with the limit 0.01.
  D with mutRatioIn 100 is the opposite: it converges here and fails with the limit.
* 2 of the 8 cases that failed in P0 (D and B, Wilcox with tuIn 1) now converge in P0 and P1. D and B with tuIn 0.2, tuIn
  0.1 and Wilcox with tuIn 0.1 still fail in P0, so the peak is not the (only) reason for these failures.
* Where P1 converges both from this P0 and with the limit, the solution is the same (12 cases, max. difference 4e-6 in u,
  6e-8 in k, 5e-5 in w~ or w^).
* For tuIn 0.1 the maximum of k in P0 is 0.0101 as for tuIn 0.2, where P1 converges. The remaining failures of R and A10
  are therefore probably not caused by the height of the peak. Their cause was not examined.

### Production of k in the P0 wall cells (`p0Production`)

**It removes the k peak, but it does not replace the limit of k.** In the elements with a wall face, the production is half
of the sum over the inner faces of the integral of nu_t (grad u + grad u^T) n . [u], divided by the area. It uses the same
closure and face values as the momentum flux. SST still limits it (10 beta* omega k), Wilcox has no such limit. The w~
equation and the other elements are unchanged: the two-point flux also dissipates a rigid rotation, so away from the wall
it would produce k where there is no strain. The Jacobian includes the dependence on the neighbours.

* Jacobian against finite differences (`P0JacCheck2`, state `pp_A_tu1_p0`): largest relative error in the 50 wall elements
  4e-6. The other elements checked (259) give the same result with the option on and off, up to 1.7e-3. This is a
  different selection of elements than in the check that found 1 to 4 %, so those errors may still be there.
* Without `p0Gradient` and with SA, the computation stops with a clear error (`r9_err_*`).
* k_max in P0 on plate13: 0.0086 (A, tuIn 1; 0.133 before), 0.0085 (A, tuIn 0.1; 0.153), 0.0081 (D, tuIn 1; 0.614). The
  maximum is now in the second row at x = 0.10. For A on plate08 it stays 0.0106.
* Budget of k (A, plate13, tuIn 1, first two rows, x up to 0.43; it closes to about 1e-13): P / Pmom is 1.0 in the wall
  cells at x > 0, at most 0.10 of the SST limit. **It is 1.4 to 1.7 in the second row**, which still uses the gradient.
  Only the wall cells are consistent with the momentum fluxes.
* **c_f of P0 on plate13 (A, tuIn 1, divided by Ue^2) moves away from White:** 0.00351 at x = 0.94 (0.00358 before, 0.00360
  with `all`, White 0.00380) and 0.00387 at x = 0.50 (0.00404, 0.00400, White 0.00428). On plate08 it stays 0.00348.

**All 54 cases without the limit of k** (`cp_*`, one run each; "P0" = failed in P0, so P1 was not run):

| case | D | B | R | A | A10 |
|---|---|---|---|---|---|
| plate13, tuIn 5 | ok | stagnates, 4e-5 | ok | ok | ok |
| tuIn 1 | ok | ok | ok | ok | ok |
| tuIn 0.5 | ok | ok | ok | ok | ok |
| tuIn 0.2 | ok | fails (CFL 50) | fails (CFL 5) | ok | ok |
| tuIn 0.1 | fails (CFL 50) | fails (CFL 50) | fails (CFL 5) | stagnates, 7e-4 | ok |
| mutRatioIn 1 | ok | ok | ok | ok | ok |
| mutRatioIn 100 | ok | fails (CFL 5) | ok | ok | ok |
| Wilcox, tuIn 1 | ok | ok | ok | ok | ok |
| Wilcox, tuIn 0.1 | P0 | P0 | ok | ok | ok |
| plate08 | ok | ok | ok | ok | ok |
| plate04 | ok | not run | fails (CFL 50) | fails (CFL 500) | ok |

* 42 of 54 converge: 28 from the unchanged P0, 43 with the limit 0.01 (single runs). 16 cases are new against the unchanged
  P0, two are worse (R and A on plate04, see below).
* Only with `p0Production`: D with tuIn 0.2, mutRatioIn 100 and Wilcox tuIn 1, B with Wilcox tuIn 1. Only with the limit: R
  with tuIn 0.2 and 0.1, B with mutRatioIn 100, R and A on plate04.
* P0 now converges for 6 of the 8 cases that failed in P0. D and B with Wilcox, tuIn 0.1 still fail (CFL 5, line 40).
* Where P1 converges both with `p0Production` and with the limit, the solution is the same (38 cases, max. difference 6e-6 in
  u, 8e-8 in k, 1e-4 in w~ or w^).
* c_f in P1 at x = 0.97 is the same as with the other starts. plate08: D and B 0.00343, R and A 0.00331, A10 0.00332.
  plate04: D 0.00349, A10 0.00345 (R and A did not converge). So the start does not change the -2.1 to -2.4 %.

### Sensitivity to the start

All starts below were multiplied by 1 + 1e-8 N(0,1), seeds 1 to 3 (`ss_*`, `run_sens.sh`, the same stages). The rules were
chosen before the runs: if any old start fails, the regression on plate04 is not attributed only to `p0Production`; A10
with `p0Production` is called convergent in all cases only if all 33 runs converge.

| converged / runs, without the run with the unchanged field | unchanged P0 | limit 0.01 | `p0Production` |
|---|---|---|---|
| R and A (each), plate04 | 2 / 3 | not run separately | 3 / 3 |
| A10, plate04 | not run | 2 / 3 | **1 / 3** (one fails, one stagnates at 6e-4) |
| A10, plate08 | not run | 3 / 3 | 3 / 3 |
| A10, the 9 plate13 cases | not run | 27 / 27 | 27 / 27 |
| R, plate13, tuIn 0.2 | not run | 3 / 3 | **1 / 3** |
| R, plate13, tuIn 0.1 | not run | 2 / 3 | **0 / 3** |

* With the unchanged fields, R and A on plate04 converge from the unchanged P0 and fail with `p0Production`. Their P0 fields
  differ by at most 1.5e-7 (A). The unchanged P0 also fails for seed 3, so the regression is not attributed only to
  `p0Production`. **R and A are not independent:** the compared start fields of the two are identical. The test has only
  four fields per start, so it does not rank the starts on plate04. The limit changes nothing there for A10 (no cell above
  0.01).
* The failures differ: with `p0Production` (unchanged field) the residual of R and A departs already in the CFL 5 stage. The
  unchanged P0 with seed 3 fails in the CFL 50 stage (line 66 for R, 91 for A).
* A10 with `p0Production` converges in 31 of 33 runs, with the limit in 32 of 33. **The claim "A10 converges in all 11 cases"
  therefore does not hold for either start.** All three failures are on plate04. They differ by one run, which does not
  show which start is better for A10.
* For R with low tuIn on plate13, `p0Production` is worse than the limit: 1 of 6 and 5 of 6 (with the unchanged fields 1 of
  8 and 7 of 8). The reason was not examined.
* The converged solutions agree with the unperturbed ones: within 6e-8 in u for R and A on plate04, within 2e-6 in u, 3e-8
  in k and 5e-5 in w^ for A10 and R (second set).
* The old P0 start without a perturbation gives bitwise the same P1 result with the new core (A and R on plate04).
* **Single runs near the stability limit are not reliable evidence**, for a success or a failure. The other cases (D, B, A on
  plate13, D on plate04, the direct start) were not perturbed. Where P1 fails on plate04 is in the next section.

### Where and why P1 breaks down on plate04 (2 to 3 Dec 2026)

Repeated failures (`fx_*`, every step saved, `run_fx.sh`, analysed by `fx_an.py`) reproduce the original runs bitwise.

* **Where:** on plate04 the failures start in free-stream cells in front of the plate next to the symmetry line, not in
  the boundary layer: R (old start, seed 3) in the column at x = -0.031, y = 3e-5 to 3e-4 (aspect ratio up to 1562),
  A10 (`p0Production`, seed 3) at x = -0.005, y = 1.5e-4 to 4e-4 (aspect ratio about 1000). The upstream block keeps the
  wall clustering of the plate (first cell 1e-5), so these cells are very flat; plate08 has about half the aspect ratio.
* **How:** w^ grows first (0.9, 6.9, 36, 80, 1158 per step in R), k follows only at the blow-up. The failures come when the
  CFL ramp reaches its target (CFL 50 at steps 61 to 68, CFL 500 at steps 154 to 158). No positivity limiter acted, and
  the GMRES warnings only follow the blow-up. The Jacobian is the finite difference of the whole residual, so missing
  Jacobian terms are ruled out.

**Mesh test (`plate04x`, rules fixed before the runs).** The upstream block has 48 instead of 12 cells
(`block 0 1 4 5 48 90 ...`), the cells with x >= 0 are identical to plate04. The largest aspect ratio near the leading
edge (x > -0.05) drops from 1926 to 500. P0 and then P1 were run for R and A10 from the `p0Production` P0 (cp) and from the
unchanged P0 with k limited to 0.01 (kcap), seeds 0 to 3 (16 P1 runs). On plate04, 6 of 24 comparable runs had failed.
Rule: no failure in 16 confirms the flat cells as the cause (about 1 % chance at p = 0.25), one or more refutes it.

| plate04x | converge (< 1e-6) | stagnate | fail |
|---|---|---|---|
| R, cp and kcap, seeds 0 to 3 | **0 / 8** | 6 (residual 4.1e-2 / 3.6e-2, alternating) | 2 (cp seed 2 at CFL 50, line 130; kcap seed 2 at CFL 500, line 245) |
| A10, cp and kcap, seeds 0 to 3 | 7 / 8 | 1 (kcap seed 1, 3.5e-5) | 0 |

* **The flat cells alone are not the cause** (rule above). For R the finer upstream block is worse than plate04.
* **The R stagnation is a period-2 cycle** from step 49 (the CFL 50 ramp) to the end: the residual alternates exactly
  between two states, almost entirely in the w^ equation. It sits in the first wall cell behind the leading edge
  (x = 0 to 0.0062, y < 1e-5, aspect ratio 622, identical on both meshes), where the mean of k is negative (-1.1e-5): the
  w^ coefficients jump by 0.11 every step (`fx_R_cyc`, a continuation of `ss_R_cp_0` with `run_cyc.sh`).
* **The R failure on plate04x** (`fx_x_R_cp2`) grows out of this cycle, but the blow-up is again upstream next to the
  symmetry line: x = -0.013, y = 5e-6 to 4e-5 (aspect ratio 290 to 320), where k changes sign between steps (-3.7e-4,
  then 1.5e-4) and w^ jumps by 2.1, then by 71 and diverges.
* **The A10 stagnation** is one cell on the symmetry line at x = -0.06 (aspect ratio 551) whose u alternates by 1.6e-3
  (`fx_A10_cyc`).
* Where A10 converges on both meshes, the plate solutions differ near the leading edge (up to 6e-2 in u, 3 in w^) and
  little at x > 0.9 (1.3e-3 in u, 3e-5 in k).

**Interpretation (hypothesis, not proven):** all the sites have k near zero or negative, and the exact period-2 cycles
point to a non-smooth switch rather than to the aspect ratio. Candidates in `IncompressibleNavierStokesKOmega` are
max(k, 0) in the sources and nu_t, the lower bound of omega (3 lambda_max), the SST limiters and, in R, the switch-free
gradient of k (A10 has `limitGradK`, which is consistent with its better behaviour). One undamped Newton step per time
step jumps between the two branches at large CFL instead of settling. Not checked: which switch it is (this needs an
instrumented build or turning the switches off one at a time) and whether damping the update (Langer and Swanson) or
smoothing max(k, 0) removes the cycle.

**Caveat:** the wall distance is measured along mesh edges. Upstream of the plate it differs from the exact distance by
up to 35 % on plate04x (median 0), and the regularized w^ depends on it through g(y), so the mesh change also changes the
model slightly in front of the plate, not only the aspect ratio.

**Practical note:** runs started together on a mesh without `mesh/wallDistance.txt` all write the file. On plate04x one run
read it half-written (2886 of 9009 values) and stopped with ArrayIndexOutOfBoundsException at the start (`*_crashed`
cases). Run one case first on a new mesh.

### Which switch: the F1 collapse at k <= 0 (3 to 4 Dec 2026)

Method: a patched copy of `IncompressibleNavierStokesKOmega` (`deploy_kw4/diag/eq`, made by `diag/eq/patch_sw.py`,
compiled into `diag/eq/out` and put in front of `FlowPro.jar` on the class path) smooths the switches of `closure` chosen
by `-Ddiag.sw`. Without switches it reproduces the original runs bitwise. The deployed jars were not changed.

| switch | original | smoothed |
|---|---|---|
| `kf1` | kF1 = max(k, 0) in arg1 | kF1 = max(kb, 1e-6 kIn) (the floor that `limitGradK` already has) |
| `kb` | kb = max(k, 0) | smooth max with width 1e-2 kIn (also keeps kF1 > 0) |
| `om` | max(e^w, 3 lambda_max) | smooth max, width 1e-2 of the sum |
| `sst` | max(omega, sqrt(S2) F2 / a1) in nu_t | smooth max, width 1e-2 of the sum |
| `pk` | min(P_k, prodLimit beta* omega k) | smooth min, width 1e-2 of the sum |
| `arg` | min and max in arg1 and arg2 | smooth min and max, width 1e-2 of the sum |

**The period-2 cycle of R comes from the F1 collapse.** With max(k, 0) = 0 in arg1, arg1 = 0 and F1 = 0 even in the
first wall cell, so beta, sigma_w and gamma jump to their outer values and the full cross diffusion switches on; with
k changing sign between Newton steps the cell jumps between the two branches. Continuing the cycle state of R on
plate04x (`fx_R_cyc`, residual 4.1e-2 alternating) for 100 steps at CFL 500 (`run_sw.sh`, cases `plate04x/sw_R_*`):

| smoothed | result |
|---|---|
| `kf1` | converges, 9.4e-8 after 20 steps |
| `kb` | converges, 7.2e-7 after 100 steps (it also keeps kF1 > 0) |
| `om`, `sst`, `pk`, `arg` | the cycle stays (4.1e-2) |
| all six | diverges after 23 steps (explained by `arg`, below) |

**R with the kF1 floor from the P0 starts** (`run_sens_sw.sh`, cases `sw_R_kf1_*`, cp and kcap, seeds 0 to 3, rule fixed
before the runs): plate04 7 of 8 converge (cp seed 0 fails at CFL 50); plate04x 5 of 8 converge (without the floor 0 of
8), cp seed 3 stagnates at 2.9e-5, cp seed 2 and kcap seed 2 fail at CFL 50. The floor removes the cycle in every run,
**but not all the failures: there is a second mechanism.**

**The second mechanism (not identified).** Repeated with every step saved (`run_fx_sw.sh`, `fxk_R_cp0` on plate04,
`fxk_R_kcap2` on plate04x), the two failures are bitwise the same and both start upstream of the plate next to the
symmetry line: plate04 in the column at x = -0.031, plate04x at x = -0.013 (and -0.016). The free-stream k there is near
zero and changes sign (k_in = 1.5e-4), w^ jumps by tens per step. The stagnating run (`swc_R_kf1_cp3`, plate04x) is one
cell on the symmetry line at x = -0.031 whose u alternates, with k positive, like the A10 stagnation (`fx_A10_cyc`,
x = -0.06). Smoothing `kb`, `om`, `sst` or `pk` does not stop the A10 one (`sw_A10_*`, 3.46e-5 in every case).

Tests of the kF1 floor together with one more smoothing, first on the two failing starts (`fxk_R_cp0_X`,
`fxk_R_kcap2_X`), then (rule fixed before the runs: 8 of 8 confirms, about 2 % by chance at 5 of 8) on all eight plate04x
starts (`sw_R_kf1_kb_*`, `sw_R_kf1_om_*`):

| kf1 + | plate04 cp seed 0 | plate04x kcap seed 2 | plate04x, 8 starts |
|---|---|---|---|
| `kb` | converges | converges | **refuted**: cp seeds 0 and 2 fail at CFL 500; 5 converge, 1 cut by a restart |
| `om` | converges | converges | **refuted**: cp seed 0 fails at CFL 500; the other 4 started were cut by a restart |
| `sst` | fails at CFL 50 | converges | not run |
| `pk` | converges | fails at CFL 50 | not run |
| `arg` | fails at the start | fails at the start | invalid test (below) |

* Every smoothing rescues some failing start and breaks another one. Each one also changes the model by up to about
  1 % (the smooth max adds half the width), so these outcomes behave like the 1e-8 perturbations of the start: **the
  second mechanism is not one of the switches of `closure`.**
* **The `arg` test is invalid.** The smooth min subtracts 0.005 (|a| + |b|); in the free stream the second term of arg1,
  4 sigma_w2 k / (CD y^2) with CD >= 1e-20, is huge, so arg1 becomes large and negative and F1 = 1 everywhere. This also
  explains the divergence with all six switches.
* Not tested: the cross diffusion with the unlimited gradient of k (R has no `limitGradK`; A10, which has it, did not fail
  on plate04x but failed on plate04), the switch max(lambda(W_L), lambda(W_R)) of the Lax-Friedrichs flux at the symmetry
  line (the stagnating cells oscillate in u, not in k or w^), and damping the Newton update.

Runs cut by the computer restart are kept as `*_crashed`. Scripts in `deploy_kw4`: `run_sw.sh`, `run_sens_sw.sh`,
`run_fx_sw.sh`, `diag/eq/patch_sw.py`; lists and results `sweep_sw`, `sweep_kf1`, `sweep_kf2`, `sweep_kf3` (`.txt`,
`.out`).

### Lax-Friedrichs switch and damping of the Newton update (4 to 5 Dec 2026)

Two more diagnostic options, again only in `deploy_kw4` (class path `diag/core/out;diag/eq/out;FlowPro.jar`):

* `-Ddiag.sw=lf` (`diag/eq/patch_lf.py`, applied after `patch_sw.py`): max(lambda_L, lambda_R) of the Lax-Friedrichs
  flux becomes a smooth max with the absolute width 1e-3 (free-stream speed 1).
* A copy of `flowpro.core.element.Element` (`diag/core/patch_relax.py`) damps the update in `updateW`: `DIAG_RELAX=a`
  gives W += a x; `DIAG_DWMAX=c` scales the update of an element so that no coefficient of w^ changes by more than c.
  `run_sw.sh`, `run_fx_sw.sh` and `run_sens_sw.sh` pass both (environment variables; `DIAG_TAG` adds a tag to the case
  name of `run_sens_sw.sh`). Unset, the runs repeat the earlier ones bitwise (`ctl_R_none` = `sw_R_none`,
  `ctl2_R_kf1` = `sw_R_kf1`, all columns except the time). `ctl_R_kf1` was continued by mistake from `fx_R_cyc`
  instead of `ss_R_cp_0`, so it differs in the eighth digit; it is not a control.

**Continuing the stagnating states** (100 steps at CFL 500, `sweep_lf`): the A10 state `ss_A10_kcap_1` and the R + kF1
state `sw_R_kf1_cp_3`, both oscillating in u in one cell on the symmetry line.

| change | A10 (3.46e-5) | R + kF1 (2.91e-5) |
|---|---|---|
| `lf` | unchanged | unchanged |
| `DIAG_DWMAX=1` | unchanged | unchanged |
| `DIAG_RELAX=0.5` | 9.3e-8 after 9 steps | 7.7e-8 after 9 steps |

The Lax-Friedrichs switch is not the cause. Damping by 0.5 removes any exact period-2 cycle of the iteration by
construction, so this result alone proves little.

**From the P0 starts** (R with the kF1 floor, plate04x, cp and kcap, seeds 0 to 3, `sweep_damp`; rule fixed before the
runs: 8 of 8 confirms, about 2 % by chance at the 5 of 8 without damping, one failure refutes):

| R + kF1 on plate04x | converge (< 1e-6) | stagnate | fail |
|---|---|---|---|
| no damping (`sw_R_kf1_*`) | 5 / 8 | 1 | 2 (CFL 50) |
| `DIAG_DWMAX=1` (`sw_R_kf1_dw1_*`) | 6 / 8 | 1 (cp 3, 2.9e-5) | 1 (cp 2, CFL 500, line 673) |
| `DIAG_RELAX=0.5` (`sw_R_kf1_relax05_*`) | **8 / 8**, 807 steps each | 0 | 0 |

* **Damping the Newton update by 0.5 together with the kF1 floor passes the rule.** The 8 runs need 807 instead of 445
  steps (all identical in length, the residual falls smoothly). The converged solution equals the undamped one within
  the convergence tolerance (cp 0 and kcap 0: u differs by 7e-5, w^ by 1.6e-3 of 3.6).
* The limit of the w^ change is not enough: it never acts in the runs that converge without it (bitwise the same
  residuals), it rescues kcap seed 2, and in cp seed 2 it only slows the divergence (residual 1e13 at step 600 instead
  of a failure at step 140); the stagnation of cp seed 3 stays.
* So the second mechanism is not a single switch but the undamped Newton step: at CFL 500 the update overshoots (in u
  on the symmetry line, in k and w^ in the free stream next to it) and the iteration cycles or diverges.
* Not tested: damping for A, A10 and the compressible model, other values than 0.5 or a damping that adapts to the
  residual (Langer and Swanson). Damping is now the core option `newtonRelax` (see "Options in the code").

**Second check (5 to 6 Dec 2026, `sweep_damp2`, rules fixed before the runs).** Damping 0.5 without the floor on plate04x
(rule: 8 of 8 means damping alone is enough, any failure or stagnation means the floor is needed) and with the floor on
plate04 (any failure refutes the damping; 8 of 8 only agrees with it, about 34 % by chance at the 7 of 8 without
damping):

| R, damping 0.5 | converge (< 1e-6) | stagnate | fail |
|---|---|---|---|
| plate04x, no floor (`sw_R_none_relax05_*`) | **0 / 8** | 8 (exact period-4 cycle) | 0 |
| plate04, with the floor (`sw_R_kf1_relax05_*`) | **8 / 8**, 796 steps each | 0 | 0 |

* **Damping alone is not enough; the floor is needed.** Without it all eight runs end in the same exact cycle of period
  4 (residual 0.0048, 0.0377, 0.0196, 0.0097, repeated; cp and kcap differ only in the phase): the damping turns the
  period-2 cycle of the F1 collapse into a period-4 one, but nothing fails.
* **With the floor, damping passes on plate04 too** (8 of 8, before 7 of 8). Together with plate04x, R with the kF1 floor
  and damping 0.5 converged in 16 of 16 perturbed starts on the two meshes.

### Options in the code (6 to 7 Dec 2026)

The floor and the damping are options of the real code now: `kF1Floor = true` (incompressible k-ω model) and
`newtonRelax = 0.5` (core). Both are off by default. Built from the working tree into the git-ignored
`FlowPro/deploy_kw5`; `FlowPro/FlowPro.jar` and `FlowPro/modules` are unchanged.

Checks on plate04x, all continuations at CFL 500 from the same saved state (residuals compared without the time column):

| Run with the options | Compared with | Result |
|---|---|---|
| default, from `ss_R_cp_0`, 8 steps (`opt_ctl_none`) | old code (diagnostic build without switches, `sw_R_none`) | bitwise the same, W too |
| default A10 (`limitGradK` path), from `ss_A10_kcap_1`, 8 steps (`opt_ctl_A10`) | old code (diagnostic build without switches, `sw_A10_none`) | bitwise the same |
| `kF1Floor = true`, 20 steps (`opt_ctl_kf1`) | diagnostic build `kf1` (`sw_R_kf1`) | bitwise the same |
| `kF1Floor = true`, `newtonRelax = 0.5`, 20 steps (`opt_ctl_kf1_relax05`) | diagnostic build, `kf1` + damping (`sw_R_kf1_relax05_ctl`) | bitwise the same |
| the same options, full P0 -> P1 run, cp seed 2 (`opt_R_kf1relax05_cp_2`) | `sw_R_kf1_relax05_cp_2` | bitwise the same: 9.906e-7 after 807 steps, W the same |
| `newtonRelax = 0` | | rejected: "newtonRelax must be in (0, 1]" |

So the 16 of 16 converged starts of R with the floor and damping 0.5 hold for the options as well. Not tested: the options
with A and A10, other damping values, the compressible model, unsteady runs with several Newton iterations, the effect on
c_f (the converged solution does not depend on the damping, but it does on the floor where k <= 0).

### Next steps (the user decides)

1. P1 on plate04, where R, A and A10 sometimes fail for a 1e-8 change of the start: the flat upstream cells are not the
   cause alone (see "Where and why P1 breaks down on plate04"). The period-2 cycle of R is the F1 collapse at k <= 0, and
   the floor kF1 = max(k, 0+) removes it (see "Which switch"). The remaining failures go away with the Newton update
   damped by 0.5: R with the floor and damping converged in 16 of 16 perturbed starts on plate04 and plate04x; damping
   without the floor cycles (see "Lax-Friedrichs switch and damping"). Both are options now (`kF1Floor`, `newtonRelax`,
   off by default, see "Options in the code"). Next (the user decides): whether to make them the default, then A and
   A10 with damping, c_f on plate08 and the cascade. `p0Production` does not solve this; keep it off.
2. c_f of the regularized form on plate08. Jump-corrected (lifted) gradients in the P1 source terms are the next candidate
   from the literature. It is not known whether they change c_f or the failures. A larger core change; the Jacobian has to
   include the neighbours.
3. Keep `p0Production` as an experimental option or remove it. The limit of k would also need an option in the code.
4. Compressible model and the cascade only after a variant meets the criteria. Low-Re cascade cases probably need a
   transition model as well (Bassi et al. 2016: plain k-ω is turbulent from the leading edge of T3A).

Cases: `simulations/skills/plate13` k0_* to k7_* (`k0` global penalty, `k1` `penaltyCoef`, `k2` regularized, `k12`
regularized with `penaltyCoef`, `k3` low tuIn, `k13` A with `penaltyCoef`, `k4` / `k5` A10, `k6` `penaltyCoef` without
the bound, `k7_A` / `k7_B`), `plate08/reg_*`, `plate08/log_pc001*`, `plate04/*` (`st_*` are the restarts).
P0 -> P1: `plate08/p0_*` and `plate13/p0_D_tu01` (first P0 tests, old Jacobian; `plate04/p0_D` was stopped and is not a
result), `pp_*` (P1) and `pp_*_p0` (P0) on all three plates, `qq_*_{up,cfl,kcap,kcap0.005,kcap0.02,kcap0.05}`, `r8_*`
(regression, but the `o1` runs used order 2, use `r9_*`). Scripts in the git-ignored `FlowPro/deploy_kw3`: `run_p0p1.sh` and `run_p1diag.sh`.
k peak: `kp_*_{none,all,allLE,allDown,kLE,wLE}` (P0) and `kp1_*_all` (P1). Scripts `run_p0k.sh` and `run_p0p1k.sh`
(they need DIAG_OUT, the directory with the patched class), sources of the budget and of the patch in
`FlowPro/deploy_kw3/diag`.
`p0Production`: `cp_*_p0` (P0), `cp_*` (P1), `ss_*_{pp,cp,kcap}_SEED` (perturbed starts, seed 0 is without a change), `r9_*`
(regression and error messages). Failure analysis: `plate04/fx_*` and `plate04x/fx_*` (every step saved), `plate04x` (mesh test, `ss_*`, `*_p0`, `*_crashed` are the runs stopped by the wall distance race and the restart). Scripts `run_fx.sh`, `run_cyc.sh`, `fx_an.py`, `run_p0.sh`, `run_cp.sh`, `cp_summary.py`, `run_sens.sh`, `sens_summary.py`, `run_regress.sh`,
the lists and outputs of the sweeps and the sources of the checks (`diag`) are in the git-ignored `FlowPro/deploy_kw4`. Its
`simulations` (and that of `deploy_kw3`) is a junction to `FlowPro/simulations`: **never delete them recursively.**
Options `kF1Floor` and `newtonRelax`: `plate04x/opt_*` (`opt_ctl_*` are the controls). Scripts `run_opt.sh` (continuation
with options) and `run_sens_opt.sh` (P0 -> P1 from a perturbed start with options) in the git-ignored `FlowPro/deploy_kw5`,
whose `simulations` is again a junction to `FlowPro/simulations`.
In the `*_up` runs, a
final residual of 1.0 after 3 to 5 steps is a failure, not a result.
k8_* and `plate04/reg_f10` used the removed option. `run_plate13.sh CASE -p steps=N` overrides the steps of all stages.
