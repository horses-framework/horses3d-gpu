# RANS (SA) flat plate: convergence log

Goal: an affordable strategy to converge steady RANS (Spalart–Allmaras) with horses3d-gpu.
Case: 2D zero-pressure-gradient flat plate (NASA TMR / Lodares et al. JCP 455 (2022) Sec. 7.3),
M = 0.2, Re = 5e6, DGSEM N = 4 (x, y), N = 1 (z), Gauss–Lobatto, BR1, Lax–Friedrichs.
Wall-modeled (WallModel BC, Reichardt) and wall-resolved (no-slip) meshes.

Branch: `arr/wall_model_jacobians`. Times are wall-clock on 1 core (sequential build, 4 runs
sharing a 4-core machine), so they are comparable only roughly (±20 %).

## Summary of findings (latest first)

### 5. Remaining plateau after the SA-neg fix: coarse streamwise elements at the outlet
With the SA-neg fix (item 4) the modeled case converges further but plateaus with dt ≈ 4e-3–1e-2.
Saving every 5 iterations and differencing showed that the oscillation lives in the last column of
elements before the outlet (x ≈ 1.81, element length 0.38, aspect ratio 20–55 at the BL edge, up to
700 at the wall), with theta still undershooting (≈ −4) at the boundary-layer edge, plus the
leading-edge elements (theta ≈ −6.8). The plate had 26 elements with geometric growth from the
leading edge (dx 2e-3 → 0.38). → refined meshes with capped streamwise growth (item 6, running).

### 4. Main convergence killer: the negative-SA production (`sa negative production`)
For theta < 0 the code used P = cb1 Ω ρθ g_n, g_n = 1 − 1000χ²/(1+χ²): continuous with the positive
branch at θ = 0 but ~5000× the standard SA-neg production for |χ| ≳ 1, and extremely nonlinear just
below 0. The flat-plate solution has theta undershoots (leading edge, boundary-layer edge in long
elements), so every implicit step crossing/inside that region made the residual jump 10–1000×,
whatever dt (dt was cut to 6e-5 and the solver stalled; the old runs without step rejection blew up).
Fix (commit fc14add): `sa negative production = standard` → P = cb1 (1 − ct3) Ω ρθ, ct3 = 1.2, as in
Lodares et al. eq. (16) / Allmaras–Johnson–Spalart 2012. Default still `gn` (unchanged behaviour).
Result (modeled mesh, SER): the stall disappears; x-mom residual 0.7 (stalled) → 1.6e-2 (still
decreasing at the 90 min limit), turbulence 200–300 → 2.

Other switches/kinks reviewed (not changed): S̃ limiter (C1 by design), r = min(·, rmax) with
rmax = 2 (paper: 10), |ω| at ω = 0 (freestream), dwall > 0 switch at wall nodes, LxF λ = max(|un|+c),
upwinding of ρθ by the sign of the mass flux, wall-function Newton tolerance 1e-10 (vs FD
Jacobian-vector products: consider `wall function tolerance = 1e-14`), outflow subsonic/supersonic
switch (inactive). The diffusion coefficient for θ < 0 is 1 + χ + χ²/2 instead of the paper's
max(1 + f_n χ, 0) (both positive).

### 3. Globalization: SER pseudo-transient continuation with step rejection (commit 1fde654)
JFNK (BDF1, 1 Newton it, GMRES + Block-Jacobi) diverged with hand-made dt ramps once GMRES stopped
converging (dt ≳ 0.2 modeled, 0.02 resolved): unconverged updates were applied blindly. Added
`implicit ser = .true.`: dt_{n+1} = dt_n min(max growth, (R_n/R_{n+1})^p), min growth when R
did not grow, rejection (restore + halve dt) on GMRES failure / non-finite / R growth > factor.
`ser min growth = 1.25` is needed to recover dt after a cut (pure SER creeps).

### 2. Analytical viscous Jacobian metric bug (commit dc8e063)
Right-side face gradient derivatives used the left element's metrics. Fixed with T = G_R G_L⁻¹;
non-uniform-mesh unit tests added. Validated on affine (straight-sided) elements only.

### 1. FAS / BIRK5 / alternating
* FAS (RKOpt + LTS) stalls at the N=4 level (x-mom ~10²).
* BIRK5 + LTS smoother (commit 2c776ea): only stable for CFL ≲ 0.05: not useful.
* Alternating FAS/JFNK: FAS undoes the JFNK progress; worse than JFNK alone.
* `mg sweeps exact` with fewer values than levels was read out of bounds (now an error).

## Code changes on the branch (this study)
| commit | change |
|---|---|
| 2c776ea | FAS: check sweeps per level; BIRK5 smoother with LTS |
| dc8e063 | Analytical Jacobian: right-side viscous face derivatives with own metrics + tests |
| 1fde654 | BDF: SER pseudo-transient continuation with step rejection (`implicit ser`) |
| fc14add | SA: `sa negative production = standard` (Lodares eq. 16) |

## Tools (`tools/`)
* `stages.sh`: chain of restarted runs (`rk`, `fas`, `jfnk`, `ser` stages, per-stage polynomial order).
* `gen.py`: control-file generator for the flat plate (`modeled[:Mesh]` / `resolved[:Mesh]`).
* `flatplate_mesh_capped.py`: mesh generator (copy of horses3d-meshes/flat-plate with capped
  geometric stretching, `--plate-growth/--dx-max`, `--normal-growth/--dy-max`).
* `hsol.py`: reader of .hsol solution files and SpecMesh meshes (numpy) for diagnostics.
* `cmpplot.py`, `cmpplot2.py`: residual vs wall-time plots from the run logs.

## Experiment log
(chronological; newest at the bottom)

### E1–E5 (before 2026-12-05 afternoon): see findings 1–5 above.
Meshes: Modeled 476 elements (34 × 14), Resolved 816 elements (34 × 24); plate 26 elements, geometric.
N=1 start-up: 8000 RK+LTS iterations (2184 s modeled, 4606 s resolved): turbulence residual flat
after ~500 s, most of it wasted.

### E6: refined meshes (capped streamwise growth), 2026-12-05
Meshes (`flatplate_mesh_capped.py`, dx_le = 1e-3, plate growth 1.2 up to dx_max = 0.1):
* M1 modeled 672 elements (48 × 14), `--n-normal 14 --yplus-cell 100 --x-ref 0.97008`
* M2 modeled 1008 elements (48 × 21), also `--normal-growth 1.4 --dy-max 0.15`
* R1 resolved 1152 elements (48 × 24), `--n-normal 24 --yplus-lgl 1 --order 4`
Runs (all `sa negative production = standard`, `ser min growth = 1.25`):
* A_M1: rk N=1 3000 it → SER N=4
* B_M1_pseq: rk N=1 500 it → SER N=1 (150) → SER N=2 (100) → SER N=4
  (first attempt: SER JFNK from the uniform flow at N=1 failed — GMRES never converged)
* C_R1: rk N=1 3000 it → SER N=4
* D_M2: rk N=1 3000 it → SER N=4
Results: pending.
