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
