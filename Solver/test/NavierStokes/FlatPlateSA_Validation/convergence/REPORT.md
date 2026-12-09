# Steady RANS (Spalart–Allmaras) with horses3d-gpu: meshing, set-up, solution strategy

Evidence: 2D zero-pressure-gradient flat plate, M = 0.2, Re_L = 5e6, DGSEM N = 4 (N_z = 1),
Gauss–Lobatto nodes, Lax–Friedrichs flux, BR1, SA-neg. Wall-modeled (Reichardt wall model on the
first element) and wall-resolved meshes. All timings are single-core runs (CPU time = wall time;
runs sharing a core are marked). Detailed history, every run and the raw numbers: `LOG.md`
(findings 1–19). Figures: `figs/`, regenerated with `tools/methods_figs.py` and `tools/cmpplot*.py`.

Contents
1. Recommendations at a glance
2. How to set up and run a RANS case that converges fast
3. Mesh generation for DG RANS-SA
4. Solution strategy: why it works
5. Methods tried, with residual vs CPU time comparisons
6. New implementations (keywords)
7. Bug fixes
8. Measured cost
9. Open items

---------------------------------------------------------------------------------------------------

## 1. Recommendations at a glance

| item | recommendation |
|---|---|
| Wall treatment | **wall model** whenever acceptable: AR of the wall elements is ~17× smaller (N = 4) and it converges 4–5× faster than wall-resolved |
| SA model | `sa negative production = standard` (**mandatory**: the default `gn` branch stalls every implicit solver), `sa ft2 = .true.`, `sa rmax = 10.0` |
| Discretization | standard DGSEM, BR1 + Gauss–Lobatto nodes, Lax–Friedrichs (no flux smoothing). Split form (Pirozzoli) also works now (Sec. 5.4) |
| Mesh | Sec. 3 (L = plate length, dx = streamwise element length): dx_LE ≈ 1e-3 L, streamwise growth ≤ 1.2 capped at dx ≈ 0.05–0.1 L, ≥ 6–8 elements across δ99, modeled h_w⁺ ≈ 100 (resolved: h_w⁺ ≈ 1/ξ₁(N)) |
| Start-up | N = 1 explicit RK + local time stepping, CFL 0.9, ~3000 iterations → **40 SER steps at N = 2** → N = 4 |
| Main solver | BDF1 pseudo-transient, 1 Newton iteration, **SER with step rejection** (`implicit ser`, `ser min growth = 1.25`), matrix-free GMRES(30, max 300) + **Block-Jacobi** (analytical blocks), default linear tolerance |
| Optional | `ser jacobian every = 5` (fewer Jacobian evaluations, no harm); `pseudo-time preconditioning = .true.` (low Mach, Jacobian every step) |
| Robustness | `autosave interval = 20`; restart from the newest autosave after a crash; ~2 GB (modeled) – 3 GB (resolved) per run at N = 4 |
| Do not use | FAS with RK smoothers at N = 4, BIRK5, alternating FAS/JFNK, prescribed dt ramps, Block-SGS / PETSc ILU on the approximate BR1 neighbour blocks at N ≥ 2, two-level p-multigrid, long N = 2 stages, implicit local time stepping (with Block-Jacobi), GMRES equation scaling, `riemann smoothing`, IP with Gauss–Lobatto nodes |
| Cost (M1, 672 elements, 2e5 dofs) | x-momentum 1e-2 in ~1.4 h, 1e-3 in ~1.7 h of N ≥ 2 time on one core (plus the N = 1 start-up) |

## 2. How to set up and run a RANS case that converges fast

### 2.1 Build
```bash
make nssa COMPILER=gfortran MODE=RELEASE COMM=SEQUENTIAL WITH_METIS=NO WITH_HDF5=NO WITH_MKL=NO
```
(PETSc preconditioners only: add `WITH_PETSC=YES PETSC_DIR=/usr/lib/petsc PETSC_ARCH=`; not needed
for the recommended set-up.) After changing a derived type, delete the objects of the libraries
that use it (`src/libs/*/build_nssa/*.o`): the Makefiles do not track module dependencies, and
stale objects give segmentation faults or "not a member" errors.

### 2.2 Mesh
Generate the mesh following Sec. 3 (`tools/meshguide.py --N 4 --Re …` for the wall spacing,
`tools/flatplate_mesh_capped.py` for the flat plate). Wall-modeled: the wall boundary uses
`type = WallModel` and the control file sets the wall function.

### 2.3 Control file (N = 4 stage)
`tools/gen.py <out.control> modeled:M1 key=value …` writes it; the essential keys are:
```
Flow equations              = "NSSA"
polynomial order i          = 4
polynomial order j          = 4
polynomial order k          = 1            ! 2D
discretization nodes        = Gauss-Lobatto
Inviscid Discretization     = standard
riemann solver              = "lax-friedrichs"
viscous discretization      = "BR1"
simulation type             = steady-state
wall function               = standard     ! wall-modeled only
wall function boundaries    = "[NoSlipAdiabaticWall]"
sa negative production      = standard     ! mandatory
sa ft2                      = .true.
sa rmax                     = 10.0
time integration            = implicit
bdf order                   = 1
newton max iter             = 1
implicit ser                = .TRUE.
dt                          = 0.01         ! initial pseudo time step (SER adapts it)
ser min growth              = 1.25
linear solver               = "matrix-free gmres"
preconditioner              = "Block-Jacobi"
compute jacobian every      = 1
linsolver max iter          = 300
ser jacobian every          = 5            ! optional
autosave mode               = "iteration"
autosave interval           = 20
restart                     = .true.
restart file name           = "RESULTS/s1.hsol"
restart polorder            = 2            ! order of the restart file (here: the N = 2 stage)
restart polorder k          = 1            ! keep N_z = 1 when the file has N_z = 1

#define jacobian
   type = 2                                 ! analytical
#end
```
Free-stream SA value: the inflow default is ν̃∞ = 3ν∞. It can be changed in the inflow boundary
blocks with `Turbulence parameter theta = <value × reference viscosity>` (fixed in commit d3fe827;
`gen.py ... "inflow theta=…"`); 5ν∞ was not beneficial.

### 2.4 Run sequence
```bash
tools/stages.sh RUNDIR modeled:M1 horses3d.nssa 14400 "rk:0.9:3000:1 ser:1e-3:40:2 ser:0.01:100000:4" \
    "sa negative production=standard" "sa ft2=.true." "sa rmax=10.0" "ser min growth=1.25" "autosave interval=20"
```
* stage 1, `rk:0.9:3000:1`: N = 1, explicit RK with local time stepping (single-level FAS driver),
  CFL 0.9, 3000 iterations. Implicit solvers do not start from the uniform flow (GMRES fails at any dt)
  and the N = 1 implicit solver stalls at dt ≈ 2e-4.
* stage 2, `ser:1e-3:40:2`: N = 2, **only 40** SER steps (~2 min). Longer N = 2 runs drift (dt collapses
  after ~45 steps); the short stage cuts the N = 4 time by 25–30 %.
* stage 3, `ser:0.01:100000:4`: N = 4 with SER until the time limit or convergence.
* Monitor the residuals and the `SER:` lines (dt, rejections). dt typically settles at 2e-2–1e-1
  (wall-modeled) and 1e-3–1e-2 (wall-resolved).
* After a crash or a time limit: restart from the newest `RESULTS/s3_*.hsol` with the last dt.

## 3. Mesh generation for DG RANS-SA

Notation: L = plate length (reference length of Re_L; L = 1 here); x = distance from the leading edge;
dx = streamwise length of an element along the plate (dx_LE: at the leading edge); h_w = wall-normal
height of the first (wall) element; AR_w = dx / h_w = aspect ratio of a wall element. Example, M1
(modeled, h_w ≈ 5.5e-4 L): AR_w ≈ 2 at the leading edge (dx_LE = 1e-3 L), ≈ 190 where dx reaches its
cap 0.1 L. R1 (resolved, h_w ≈ 3.2e-5 L): ≈ 30 at the leading edge, ≈ 4100 downstream.

### 3.1 Wall-normal size of the first element
For DGSEM of order N with Gauss–Lobatto nodes, the first interior node sits at ξ₁(N)·h_w:

| N | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| ξ₁ | 0.500 | 0.276 | 0.173 | 0.117 | 0.085 |
| h_w⁺ for y⁺(node 1) = 1 | 2.0 | 3.6 | 5.8 | 8.5 | 11.8 |

* **Wall-resolved:** h_w⁺ ≈ 1/ξ₁(N), h_w ≈ (1/ξ₁) ν/u_τ with u_τ/U = (c_f/2)^½,
  c_f ≈ 0.0576 Re_x^-0.2. Size it where u_τ is largest (near the leading edge) or let it vary with x.
* **Wall-modeled:** the first element is the matching region; put it in the log layer:
  50 ≲ h_w⁺ ≲ 150 (100 used here) and h_w ≲ 0.1–0.2 δ99.

### 3.2 The aspect ratio is set by the Reynolds number
With dx = (dx/x)·x, AR_w = dx/h_w = (dx/x)·Re_x·(u_τ/U)/h_w⁺ ∝ Re_x^0.9. For dx/x = 0.1 at x = 1, N = 4:

| Re_L | Re_τ | δ99/L | h_w resolved | AR_w resolved | h_w modeled (h⁺=100) | AR_w modeled |
|---|---|---|---|---|---|---|
| 1e6 | 1.0e3 | 2.3e-2 | 1.4e-4 | 7.4e2 | 2.4e-3 | 43 |
| 5e6 | 3.1e3 | 1.7e-2 | 3.2e-5 | 3.1e3 | 5.5e-4 | 1.8e2 |
| 1e7 | 5.0e3 | 1.5e-2 | 1.7e-5 | 5.8e3 | 3.0e-4 | 3.4e2 |
| 5e7 | 1.5e4 | 1.1e-2 | 4.0e-6 | 2.5e4 | 6.9e-5 | 1.4e3 |
| 1e8 | 2.5e4 | 9.3e-3 | 2.2e-6 | 4.6e4 | 3.7e-5 | 2.7e3 |

* The discretization tolerates these aspect ratios; the **solver** does not: Block-Jacobi does not
  couple the thin wall elements and the pseudo time step is limited (resolved R1, AR_w ≈ 4000: dt
  1e-3–1e-2 vs 2e-2–1e-1 for the modeled M1, AR_w ≈ 190).
* Wall modeling divides AR_w by ≈ 17 (N = 4): the main reason it converges 4–5× faster.
* Higher N makes the resolved wall element thicker (AR_w 3.1e3 at N = 4 vs 1.5e3 at N = 6, Re = 5e6).
* Allowable aspect ratio with the current solver (Block-Jacobi): AR_w ≲ 200–300 converges at the rates
  of Sec. 8 (modeled, Re ≲ 1e7); AR_w ≈ 4000 converges ~4–5× slower and plateaus at x-momentum ~3e-3.

### 3.3 Streamwise distribution and boundary-layer edge
* **Leading edge:** dx ≈ 1e-3 L, growth ≤ 1.2.
* **Downstream:** cap dx at ≈ 0.05–0.1 L. A mesh growing geometrically to dx = 0.38 L kept an
  oscillation (and θ undershoots) in the last column before the outlet and stalled (LOG 5).
* **Boundary-layer edge:** SA has a sharp front there. With N = 4 and h(edge) ≈ 0.7 δ99, θ undershoots
  (θ < 0). Keep h(edge) ≲ 0.3–0.5 δ99 (≥ 6–8 elements across δ99, modeled mesh).
* **Normal growth:** ≤ 1.2–1.3 per element, capped in the far field.

Meshes used (Re = 5e6):

| mesh | elements | plate elements | max AR (wall) | elements in δ99 at x = 1 | h(edge)/δ99 |
|---|---|---|---|---|---|
| Modeled (old) | 476 | 26, geometric to dx 0.38 | 700 | 7 | 0.67 |
| M1 | 672 | 40, growth 1.2, dx ≤ 0.1 | 190 | 7 | 0.67 |
| M2 | 1008 | 40 | 190 | 8 | 0.34 |
| Resolved (old) | 816 | 26 | 15 000 | 15 | 0.48 |
| R1 | 1152 | 40 | 4 100 | 15 | 0.44 |

## 4. Solution strategy: why it works

### 4.1 Globalization: SER pseudo-transient continuation with step rejection
`implicit ser = .true.` (BDF1, 1 Newton iteration per step):
dt_{n+1} = dt_n · clip((R_n/R_{n+1})^p, min growth (if R did not grow), max growth). A step is rejected
(state restored, dt halved) when GMRES does not converge, the update or residual is not finite, or the
residual grows by more than `ser reject factor` (2). `ser min growth = 1.25` recovers dt after a cut.
Prescribed dt ramps blow up as soon as GMRES stops converging (unconverged updates applied blindly).

### 4.2 Non-smooth terms (kinks)
| term | issue | action |
|---|---|---|
| SA-neg production (θ < 0), `gn` | ~5000× the standard production, very nonlinear: stall | `sa negative production = standard` (Lodares et al. eq. 16) |
| SA production slope at θ = 0 (no ft2) | dP/dθ jumps | `sa ft2 = .true.` |
| r = min(·, rmax) | kink at rmax = 2 (standard 10) | `sa rmax = 10` |
| LxF λ = max(\|vn\|+a) and SA upwinding by the sign of the mass flux | switches where vn ≈ 0 | `riemann smoothing = δ` available, **harmful**: leave off |
| S̃ limiter, \|ω\| at ω = 0 | C¹ by design / free stream only | none |

## 5. Methods tried, with residual vs CPU time comparisons

Protocols: (a) whole runs from the same N = 1 start-up state; (b) runs from the same partially converged
N = 4 M1 state (x-mom ≈ 2, the "L_bj state"); (c) runs from the R1 plateau state. Two identical
set-ups differ by up to ~2× in the residual at a given time: differences below 2× in a single run are
not significant. Residuals are the max-norm residuals printed by horses (x-momentum, ρν̃).

### 5.1 Summary table

| method | keyword(s) | verdict | evidence |
|---|---|---|---|
| FAS, explicit RK + LTS smoothers | `time integration = fas` | converges at N = 1–2, stalls at N = 4 (x-mom ~1e2) | LOG 1 |
| BIRK5 smoother | `mg smoother = BIRK5` | stable only for CFL ≲ 0.05 | LOG 1 |
| JFNK with prescribed dt ramp | `implicit adaptive dt` / fixed dt | blows up when GMRES stops converging | LOG 3 |
| **SER with step rejection** | `implicit ser` | **robust; basis of all runs** | LOG 3 |
| **SA-neg standard production** | `sa negative production = standard` | **removes the main stall** | LOG 4 |
| ft2 / rmax 10 | `sa ft2`, `sa rmax` | equal or slightly better | LOG 9 |
| C¹ flux smoothing | `riemann smoothing` | harmful (dt collapses) | LOG 9 |
| IP viscous scheme | `viscous discretization = IP` | diverges with GL nodes; dt collapse at N ≥ 2 with Gauss nodes | LOG 8 |
| Block-SGS on approx. BR1 blocks | `preconditioner = "Block-SGS"` | diverges at N = 4 (Fig. 5.2) | LOG 12 |
| PETSc ILU(k)/ASM on approx. BR1 blocks | `preconditioner = "PETSc"` | good at N = 1 only; worse than Block-Jacobi at N = 2 | LOG 11 |
| two-level p-multigrid | `preconditioner = "p-multigrid"` | 2.5× fewer GMRES its, 2.5× dearer each; stalls (Fig. 5.3) | LOG 13 |
| tighter linear tolerance | `linsolver rel tol` | better steps, more iterations; no net gain; no effect on R1 plateau | LOG 13, 15 |
| **short N = 2 stage** | `stages.sh ... ser:1e-3:40:2` | **−25–30 % on M1/M2**, no effect on R1 (Fig. 5.2) | LOG 14 |
| Jacobian reuse | `ser jacobian every = n` | 5–14× better from the L_bj state; unchanged over a whole run (Figs. 5.2, 5.4) | LOG 18, 19 |
| low-Mach pseudo-time preconditioning | `pseudo-time preconditioning` | 2–4× better from the L_bj state (near noise); worse when combined with Jacobian reuse | LOG 18, 19 |
| split form + standard-form Jacobian | `inviscid discretization = split-form` | dt stuck at 1e-4–1e-3 | LOG 17 |
| **split form + split-form Jacobian** | same (new Jacobian) | **converges like the standard form** (Fig. 5.5) | LOG 17, 18 |
| implicit local time stepping | `implicit lts` | worse with Block-Jacobi (300 GMRES its at large CFL) (Fig. 5.6) | LOG 16 |
| GMRES equation scaling | `linsolver equation scaling` | worse; R1 linear solves fail | LOG 18 |
| Newton update limiting | `newton update limit` | never active at 10 % | LOG 18 |
| free-stream ν̃ = 5ν∞ | `Turbulence parameter theta` | large transient on R1 (dt 4e-5) | LOG 18 |

### 5.2 Whole runs from the N = 1 start-up

![M1 start-up](figs/m1_startup.png)

M1: the short N = 2 stage (orange) reaches x-momentum 1e-2 in 4900 s instead of 7060 s (blue) and 1e-3
in 6300 s. Jacobian reuse every 5 steps (green) is within the run-to-run spread of it (1e-2 at 5500 s).
Low-Mach preconditioning combined with Jacobian reuse (yellow) stalls; Block-SGS (pink) diverges.

![M2 and R1 start-up](figs/meshes_startup.png)

M2: N = 2 stage −25 % (x-mom 1e-3 at 11 800 s); Jacobian reuse similar. R1 (dashed): all variants sit at
x-mom ≈ 10 for ~2 h; the direct run (4 restarts) then reaches 1e-2 after 8.3 h and plateaus at 3e-3.

### 5.3 Preconditioners (from the L_bj state)

![preconditioners](figs/m1_preconditioners.png)

Block-Jacobi reaches x-momentum 1.7e-4 and turbulence 0.22 in 1.9 h; the two-level p-multigrid
stays at x-mom 0.1–0.7, turbulence ~100 (each iteration 2.5× more expensive, frequent rejections).

### 5.4 Jacobian reuse (from the L_bj state, 4 runs on 4 cores)

![Jacobian reuse](figs/m1_jacobian_reuse.png)

At 3100 s: rebuilt every step 0.15 / 7.1; every 3 steps 0.061 / 3.1; every 5 steps 0.011 / 1.3 and
0.028 / 1.5 (two runs); every 10 steps 0.076 / 1.8; every 20 steps 0.032 / 1.8 (x-mom / turbulence).
Over a whole run from the start-up the gain disappears (Sec. 5.2): reuse is harmless but not a reliable
speed-up.

### 5.5 Low-Mach preconditioning and split form (from the L_bj state)

![low Mach and split form](figs/m1_lowmach_split.png)

Low-Mach pseudo-time preconditioning (blue): 0.087 / 4.2 and 0.041 / 1.5 at 3100 s (two runs) vs 0.15 / 7.1.
Split form: the standard-form converged state has a split-form residual ~100× larger (x-mom 205), hence
the first ~0.15 h. With the standard-form Jacobian (pink) the turbulence residual never moves; with the
new split-form Jacobian (orange, green) it converges at the rate of the standard form. Note that the
split-form and standard-form residuals are residuals of different discrete operators.

### 5.6 Options that did not help (runs on shared cores)

![rejected options](figs/m1_rejected.png)

These runs shared 4 cores with 5–6 processes: their time axis is stretched by ~1.5× relative to the
reference. Even per step, local time stepping and equation scaling are behind the reference.

### 5.7 Resolved R1 plateau

![R1 plateau](figs/r1_plateau.png)

From the plateau state (x-mom ≈ 3e-3, turbulence ≈ 2.5), neither a tighter linear tolerance, local time
stepping nor Jacobian reuse breaks the plateau.

## 6. New implementations (branch `arr/wall_model_jacobians`)

All are off by default (backward compatible).

| commit | implementation | keyword(s) |
|---|---|---|
| 2c776ea | FAS: sweeps per level check; BIRK5 smoother with local time stepping | `mg smoother = BIRK5` |
| 1fde654 | SER pseudo-transient continuation with step rejection (BDF1) | `implicit ser`, `ser dt min/max`, `ser exponent`, `ser max/min growth`, `ser reject factor`, `ser max rejections` |
| fc14add | standard SA-neg production (Lodares et al. eq. 16) | `sa negative production = standard \| gn` |
| 0592029 | SA ft2 and rmax; C¹ smoothing of the LxF/upwind switches (+ Jacobians, FD-checked) | `sa ft2`, `sa rmax`, `riemann smoothing` |
| 606e440, 1d3dced | Block-SGS preconditioner in the matrix-free GMRES; anisotropic restart order | `preconditioner = "Block-SGS"`, `restart polorder i/j/k` |
| ca07a91 | fixed relative linear tolerance | `linsolver rel tol` |
| 84f9d6c | approximate BR1 neighbour Jacobian blocks | `br1 off-diagonal blocks` |
| b102993 | PETSc preconditioner on the assembled analytical Jacobian (ILU(k), ASM, …) | `preconditioner = "PETSc"`, `petsc options` |
| de5c256, 13200d4 | two-level p-multigrid preconditioner (Block-Jacobi smoother, coarse order with PETSc) | `preconditioner = "p-multigrid"`, `pmg coarse order`, `pmg pre/post smooths`, `pmg coarse petsc options` |
| 341e854 | implicit local time stepping (element pseudo time step, dt = CFL) | `implicit lts`, `lts dcfl ratio` |
| 341e854 | **analytical Jacobian of the split-form volume term** (any `averaging`, NSSA) | automatic with `inviscid discretization = split-form` |
| 341e854 | Newton update limiting (Ceze & Fidkowski) | `newton update limit` |
| d3fe827, bb7eedb | Jacobian reuse in SER (rejected steps reuse their Jacobian) | `ser jacobian every` |
| d3fe827 | GMRES per-equation scaling | `linsolver equation scaling` |
| d3fe827 | low-Mach (Turkel/Weiss–Smith) preconditioning of the pseudo-time term | `pseudo-time preconditioning`, `lmp mach cut` |

Split-form Jacobian: dR_i/dQ_m = −sharpD(i,m) ∂F#/∂Q_R(Q_i,Q_m) − δ_im Σ_l sharpD(i,l) ∂F#/∂Q_L(Q_i,Q_l)
along each direction (central differences of the two-point flux), replacing the standard inviscid volume
term in the element blocks. Check (one Newton step at dt = 0.05, 300 GMRES its, Block-Jacobi): final linear
residual 53.6 with the standard-form blocks, 33.0 with the split-form blocks, 36.0 with numerical
(colored finite-difference) blocks, which take 600 s to compute instead of ~25 s.

## 7. Bug fixes

| commit | bug | effect |
|---|---|---|
| dc8e063 | analytical viscous Jacobian: right-side face gradient derivatives used the left element's metrics | wrong Block-Jacobi blocks on non-uniform meshes |
| e70afbf | IP penalty used the laminar reference viscosity for all equations in the SA build | penalty ~1e3× too small in the boundary layer |
| 1d3dced | matrix action of the Block-Jacobi branch lost in a refactor | wrong GMRES operator |
| e1f634d | analytical Jacobian leaked the right-side metric transforms every evaluation | memory grew until the run was killed |
| 13200d4 | p-multigrid: F(Ur) not re-evaluated after the coarse Jacobian | inconsistent matrix-free products |
| d3fe827 | `InflowBC`: "Turbulence parameter theta"/"TurbIntensity" looked up in mixed case, keys stored lowercase | free-stream SA value and turbulence intensity could not be set |
| a21a38b (tools) | `stages.sh`: order change restarted with N_z = N | crash when restarting 2 → 4 |
| 323a484 (tools) | `lparse.py` read the continuity/energy columns | wrong numbers in an earlier p-multigrid comparison (corrected) |

## 8. Measured cost (one core, Block-Jacobi + SER)

| case | dofs (N = 4) | x-mom < 1e-2 | x-mom < 1e-3 | notes |
|---|---|---|---|---|
| M1, modeled, N = 1 → 2 → 4 | 2.0e5 | 4900 s | 6300 s | asymptotically one decade per 15–20 min |
| M1, modeled, N = 1 → 4 | 2.0e5 | 7060 s | – | |
| M2, modeled, N = 1 → 2 → 4 | 3.0e5 | 10 000 s | 11 800 s | |
| R1, resolved, N = 1 → 4 | 3.5e5 | 8.3 h | – | plateau at 3e-3 |

Times exclude the N = 1 explicit start-up (3000 iterations, a few minutes at N = 1).

## 9. Open items
* Wall-resolved meshes: plateau at x-momentum ≈ 3e-3 after ~10 h, unchanged by linear tolerance, local
  time stepping and Jacobian reuse. Needs a preconditioner that couples the thin wall elements.
* Accurate BR1 neighbour Jacobian blocks: the compact approximation limits every coupled preconditioner
  (Block-SGS, ILU, line-implicit, p-multigrid) at N ≥ 2. With them, implicit local time stepping (large
  CFL) should become effective.
* GPU path: Block-Jacobi + matrix-free GMRES + SER map directly to horses3d-gpu (OpenACC); the NSSA
  two-point fluxes are host routines (split form is CPU only for NSSA).
* PETSc on the GPU: possible in principle with a PETSc built with CUDA/HIP/Kokkos (the system PETSc 3.19
  used here is CPU only): `-mat_type aijcusparse -vec_type cuda` (or `aijkokkos`/`kokkos`), the matrix
  filled from device arrays with `MatSetPreallocationCOO`/`MatSetValuesCOO` and the vectors wrapped with
  `VecCUDAPlaceArray`, so that the OpenACC data never goes through the host. Preconditioners with good
  GPU implementations: point/block Jacobi, Chebyshev, `PCGAMG` and hypre BoomerAMG; ILU(k) on the GPU
  (cuSPARSE triangular solves) is slow and its quality was already insufficient on the CPU at N ≥ 2 with
  the approximate BR1 blocks (LOG 11). A GPU PETSc solver therefore only pays off once the neighbour
  blocks are accurate, e.g. as an AMG coarse solver of a p-multigrid.
