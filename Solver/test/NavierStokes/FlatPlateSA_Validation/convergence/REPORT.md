# Steady RANS (Spalart–Allmaras) with horses3d-gpu: meshing and solution strategy

Working document. It is updated as the experiments in `LOG.md` finish; the sections marked
**(provisional)** still depend on runs in progress. Evidence comes from the 2D zero-pressure-gradient
flat plate (M = 0.2, Re_L = 5e6, DGSEM N = 4, Gauss–Lobatto nodes, Lax–Friedrichs flux), both
wall-modeled (Reichardt wall model) and wall-resolved.

---------------------------------------------------------------------------------------------------

## 1. Recommendations at a glance

| item | recommendation |
|---|---|
| SA model | `sa negative production = standard` (**mandatory**: the default `gn` branch stalls every implicit solver) |
| SA kinks | `sa ft2 = .true.` and `sa rmax = 10.0` (standard SA; C¹ production at θ = 0); equal or slightly better than without |
| Flux | Lax–Friedrichs, unmodified (`riemann smoothing` tested and found harmful, Sec. 4) |
| Viscous scheme | BR1 + Gauss–Lobatto (IP diverges with GL nodes and collapses dt at N ≥ 2 with Gauss nodes) |
| Wall treatment | wall-modeled: ~5 orders of residual drop in ~2 h (1 core, 672 elements, N = 4); resolved (AR_w ≈ 4000) stalls with Block-Jacobi |
| Mesh | Sec. 2: dx_LE ≈ 1e-3 L, streamwise growth ≤ 1.2 capped at dx ≈ 0.1 L, 6–8 elements across δ99, modeled h_w⁺ ≈ 100 |
| Start-up | N = 1, explicit RK + local time stepping (CFL 0.9), ~3000 iterations (the N = 1 implicit solver stalls at dt ~ 2e-4), then 40 SER steps at N = 2 (−30 % N = 4 time, LOG 14) |
| Main solver | N = 4, BDF1 pseudo-transient, 1 Newton iteration, SER with step rejection (`implicit ser = .true.`, `ser min growth = 1.25`), initial dt 1e-3 |
| Jacobian reuse | `ser jacobian every = 5` (Block-Jacobi Jacobian rebuilt every 5 SER steps, only the shift refactorized in between; a rejected step reuses its Jacobian): 5–14× lower residual after 1 h from an intermediate M1 state (LOG 18), but from the start-up the total time is unchanged within the run-to-run spread (LOG 19). Harmless, saves Jacobian evaluations; do not combine with low-Mach preconditioning |
| Linear solver | matrix-free GMRES (restart 30, max 300) + Block-Jacobi (analytical diagonal blocks), default tolerance |
| Optional | `pseudo-time preconditioning = .true.` (low-Mach Turkel preconditioning of the pseudo-time term only; steady solution unchanged): 2–4× gain, within 2× noise of single runs. Split form (`inviscid discretization = split-form`, `averaging = Pirozzoli`) is now usable thanks to the split-form Jacobian (LOG 17, 18) and converges like the standard form |
| Robustness | `autosave interval = 20` (restartable), one run per ~3 GB of memory |
| Do not use | FAS with RK smoothers at N = 4, BIRK5, alternating FAS/JFNK, blind dt ramps, Block-SGS/ILU on the approximate BR1 neighbour blocks at N ≥ 2, two-level p-multigrid (LOG 13), long N = 2 stages, implicit local time stepping with Block-Jacobi (LOG 16), GMRES equation scaling and Newton update limiting (LOG 18) |

## 2. Meshing for DG RANS

### 2.1 Wall-normal size of the first element

For DGSEM of order N with Gauss–Lobatto nodes, the first interior node sits at a fraction ξ₁(N)
of the element height h_w:

| N | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| ξ₁ | 0.500 | 0.276 | 0.173 | 0.117 | 0.085 |
| h_w⁺ for y⁺(node 1) = 1 | 2.0 | 3.6 | 5.8 | 8.5 | 11.8 |

* **Wall-resolved:** h_w⁺ ≈ 1/ξ₁(N), i.e. h_w ≈ (1/ξ₁) ν/u_τ, with u_τ/U = (c_f/2)^½ and
  c_f ≈ 0.0576 Re_x^-0.2. Size it at the station with the largest u_τ (near the leading edge)
  or let it vary with x.
* **Wall-modeled:** the wall model takes the first element as the matching region. Put its height
  in the log layer: 50 ≲ h_w⁺ ≲ 150 (100 used here) and h_w ≲ 0.1–0.2 δ99.

`tools/meshguide.py --N 4 --Re …` evaluates these formulas.

### 2.2 Aspect ratio is set by the Reynolds number

With a streamwise spacing dx = (dx/x)·x, the wall-element aspect ratio is

    AR_w = dx / h_w = (dx/x) · Re_x · (u_τ/U) / h_w⁺   ∝ Re_x^0.9

so it cannot be chosen freely: limiting AR at high Re would need dx ∝ Re^-0.9 and an exploding
number of elements. For dx/x = 0.1 at x = 1 (N = 4):

| Re_L | Re_τ | δ99/L | h_w resolved | AR_w resolved | h_w modeled (h⁺=100) | AR_w modeled |
|---|---|---|---|---|---|---|
| 1e6 | 1.0e3 | 2.3e-2 | 1.4e-4 | 7.4e2 | 2.4e-3 | 43 |
| 5e6 | 3.1e3 | 1.7e-2 | 3.2e-5 | 3.1e3 | 5.5e-4 | 1.8e2 |
| 1e7 | 5.0e3 | 1.5e-2 | 1.7e-5 | 5.8e3 | 3.0e-4 | 3.4e2 |
| 5e7 | 1.5e4 | 1.1e-2 | 4.0e-6 | 2.5e4 | 6.9e-5 | 1.4e3 |
| 1e8 | 2.5e4 | 9.3e-3 | 2.2e-6 | 4.6e4 | 3.7e-5 | 2.7e3 |

Consequences:
* the discretization is fine with these aspect ratios (the physics is thin-layer); the
  **solver** is what suffers: element-local preconditioners (Block-Jacobi) do not see the strong
  wall-normal coupling between thin elements, and GMRES needs more iterations as AR grows;
* wall modeling divides AR_w by h⁺_model/h⁺_resolved ≈ 17 (N = 4), which is the main reason it
  converges much more easily;
* higher N increases h_w for a resolved mesh (fewer, thicker wall elements: AR_w 3.1e3 at N = 4
  vs 1.5e3 at N = 6 for Re = 5e6).

Meshes used here (Re = 5e6):

| mesh | elements | plate elements | max AR (wall) | elements in δ99 at x = 1 | h(edge)/δ99 |
|---|---|---|---|---|---|
| Modeled (old) | 476 | 26, geometric to dx 0.38 | 700 | 7 | 0.67 |
| M1 | 672 | 40, growth 1.2, dx ≤ 0.1 | 190 | 7 | 0.67 |
| M2 | 1008 | 40 | 190 | 8 | 0.34 |
| Resolved (old) | 816 | 26 | 15 000 | 15 | 0.48 |
| R1 | 1152 | 40 | 4 100 | 15 | 0.44 |

### 2.3 Streamwise distribution and boundary-layer edge

* **Leading edge:** dx ≈ 1e-3 L at the leading edge, growth ≤ 1.2.
* **Downstream:** cap dx at about 0.05–0.1 L. The old mesh, growing geometrically to dx = 0.38,
  kept an oscillation (and θ undershoots) in the last column of elements before the outlet and
  stalled there (LOG finding 5).
* **Boundary-layer edge:** SA has a sharp front at the boundary-layer edge, where the eddy
  viscosity drops to its freestream value. With N = 4 and h(edge) ≈ 0.7 δ, θ undershoots there
  (θ < 0). Keep h(edge) ≲ 0.3–0.5 δ99, i.e. ≥ 6–8 elements across δ99 for the modeled mesh;
  M2 tests the effect.
* **Normal growth:** ≤ 1.2–1.3 per element, with a cap (dy_max) in the far field.

## 3. Solution strategy

### 3.1 Why the obvious choices fail
* **FAS with explicit RK + LTS smoothers** converges at N = 1–2 but stalls at N = 4 (x-momentum
  residual ~1e2).
* **BIRK5 smoother:** only stable for CFL ≲ 0.05.
* **Alternating FAS/JFNK:** the FAS cycles undo the Newton progress.
* **JFNK with a prescribed dt ramp:** blows up as soon as GMRES (Block-Jacobi) stops converging,
  at dt ≳ 0.2 (modeled) or 0.02 (resolved), because unconverged updates are applied blindly.

### 3.2 Globalization: SER pseudo-transient continuation with step rejection
`implicit ser = .true.` (BDF1, 1 Newton iteration per step):

    dt_{n+1} = dt_n · clip( (R_n/R_{n+1})^p , min growth (if R did not grow), max growth )

A step is rejected (state restored, dt halved) when GMRES does not converge, the update or
residual is not finite, or the residual grows by more than `ser reject factor`. Settings used:
`ser max growth = 2`, `ser min growth = 1.25` (needed to recover dt after a cut), `ser reject factor = 2`.

### 3.3 Start-up (provisional)
* **SER from the uniform flow:** fails (GMRES does not converge at any dt).
* **Explicit N = 1 phase first:** RK + local time stepping at CFL 0.9. Its turbulence residual
  flattens after ~500–1000 iterations; 8000 iterations wasted most of the time. Runs in progress
  compare 500 vs 3000 iterations.
* **p-sequencing through N = 2 with SER:** a *long* N = 2 stage fails (dt collapses after ~45 steps),
  but a *short* one (40 SER steps, ~2 min, `stages.sh ... "ser:1e-3:40:2 ser:0.01:100000:4"`) cuts
  the N = 4 time by 25–30 % on the wall-modeled meshes M1 and M2 (LOG finding 14). No effect on the
  resolved R1.

### 3.4 Linear solver / preconditioning
* **Block-Jacobi** (analytical diagonal blocks, BR1) is, so far, the best option at N = 4. At dt ≈ 0.05–0.1
  (modeled) GMRES needs 40–290 iterations, which is the cost bottleneck.
* **Linear tolerance:** the default (`linsolver tol factor` = 0.5: reduce the linear residual to half of
  the nonlinear residual) is very loose. It works with Block-Jacobi, whose first iterations remove
  the local stiff error. `linsolver rel tol = 1e-2` gives better steps but costs more iterations.
* **Block symmetric Gauss–Seidel** (`preconditioner = "Block-SGS"`) and **PETSc ILU(k)/ASM**
  (`preconditioner = "PETSc"`, `petsc options = "..."`) on the full Jacobian: with BR1 they need
  `br1 off-diagonal blocks = .true.` (compact approximation of the neighbour blocks). This
  approximation is good at N = 1 (ILU(1–2) removes the N = 1 dt stall of Block-Jacobi) but too
  inaccurate at N ≥ 2: Block-SGS diverges at N = 4 and ILU is worse than Block-Jacobi at N = 2.
  The full CSR Jacobian also costs ~3.6 GB at N = 4 on 672 elements (ILU(k) 2–4× more).
* **Two-level p-multigrid** (`preconditioner = "p-multigrid"`): Block-Jacobi smoothing at N = 4,
  N = 1 coarse level with the analytical Jacobian and PETSc ILU(1). It cuts GMRES iterations by
  2–3×, but needs `linsolver rel tol = 1e-2` (with the loose default its steps are poor), each
  iteration costs 2.5× more, and in a 2-hour run from the same state it stalls at x-momentum ≈ 0.1–0.7
  while Block-Jacobi reaches x-momentum 1.7e-4 (`figs/residuals_L.png`, LOG finding 13). **Not recommended**
  in its current form; a Galerkin coarse operator (R·A·P of the exact fine blocks) would be needed.
* Build with PETSc: `make ... WITH_PETSC=YES PETSC_DIR=/usr/lib/petsc PETSC_ARCH=` (system PETSc 3.19).

### 3.5 Measured cost (provisional)
`figs/residuals_F.png`: from the N = 1 start-up, the M1 modeled case (672 elements, N = 4, 201 600
dofs) reduces the x-momentum residual from 1e3 to 1e-2 and the turbulence residual from 1e5 to 1 in
about 2.1 h on one core (BDF1 + SER, Block-Jacobi). M2 (1008 elements) is ~40 % slower. The resolved
R1 (1152 elements, AR_w ≈ 4000) sits at x-momentum ≈ 10 for ~2 h with dt ≈ 1e-2 and then converges slowly (see below).
From a partially converged M1 N = 4 state (x-momentum ≈ 2, turbulence ≈ 120), Block-Jacobi + SER
reaches x-momentum 1.7e-4 and turbulence 0.22 in a further 1.9 h (`figs/residuals_L.png`): the
asymptotic rate of the x-momentum residual is about one decade per 15–20 min on one core.
Order sequencing helps: inserting 40 SER steps at N = 2 (about 2 min) between the N = 1 start-up and
N = 4 reaches x-momentum 1e-2 in 4900 s instead of 7060 s and 1e-3 in 6300 s (LOG finding 14).
Keep the intermediate stage short; long N = 2 runs drift. On M2 the gain is ~25 %; on the resolved R1
it does not help (same plateau at x-momentum ≈ 10).
With 4 h on one core, M2 with the N = 2 stage reaches x-momentum 1e-3 (11 800 s). The resolved R1 does
converge, but slowly: x-momentum 1e-2 after 8.3 h and 3e-3 after 10.2 h, then plateaus there (11.3 h) (dt stays at 1e-3–1e-2, i.e.
the stiffness of the AR_w ≈ 4000 wall cells limits the pseudo-time step; Block-Jacobi does not couple
them in the wall-normal direction). Wall-modeled meshes are ~4–5× cheaper to converge.

## 4. Non-smooth terms (kinks) and what was changed
| term | issue | action |
|---|---|---|
| SA-neg production (θ<0) `gn` | ~5000× the standard production, very nonlinear: stall | `sa negative production = standard` (Lodares et al. eq. 16) |
| SA production slope at θ = 0 (no ft2) | dP/dθ jumps from cb1 Ω to −0.2 cb1 Ω | `sa ft2 = .true.` makes it continuous |
| r = min(·, rmax) | kink at r = rmax = 2 (standard 10) | `sa rmax = 10` |
| LxF λ = max(\|vnL\|+aL, \|vnR\|+aR) | switches where vn ≈ 0 (wall-normal faces) | `riemann smoothing = δ` available, **harmful** at δ = 0.02: leave off |
| SA upwinding by sign of the mass flux | switches at zero mass flux (wall-normal faces in the BL) | same option; leave off |
| S̃ limiter (cv2, cv3) | C¹ by design | none |
| \|ω\| at ω = 0 | freestream only | none |
| wall-function Newton tolerance 1e-10 | noise in FD Jacobian-vector products | consider 1e-14 |

All options are off by default (backward compatible). Their analytical Jacobians were checked
against finite differences (unit test `Components/AnalyticalJacobian`).

## 5. Open items
* Resolved meshes: plateau at x-momentum ≈ 3e-3 after ~10 h, unchanged by a different linear
  tolerance (LOG finding 15). Block-Jacobi converges but ~4–5× slower than wall-modeled (dt limited to 1e-3–1e-2);
  needs a preconditioner that couples the thin wall elements
  (accurate BR1 neighbour blocks, or line-implicit/p-multigrid with an exact coarse operator).
* Accurate BR1 off-diagonal Jacobian blocks (the compact approximation is the limiting factor for
  all coupled preconditioners at N ≥ 2).
* GPU path: Block-Jacobi + matrix-free GMRES maps directly to horses3d-gpu; PETSc pieces are CPU only.
