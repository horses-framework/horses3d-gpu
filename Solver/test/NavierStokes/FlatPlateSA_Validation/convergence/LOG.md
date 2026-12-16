# RANS (SA) flat plate: convergence log

Goal: an affordable strategy to converge steady RANS (Spalart–Allmaras) with horses3d-gpu.
Case: 2D zero-pressure-gradient flat plate (NASA TMR / Lodares et al. JCP 455 (2022) Sec. 7.3),
M = 0.2, Re = 5e6, DGSEM N = 4 (x, y), N = 1 (z), Gauss–Lobatto, BR1, Lax–Friedrichs.
Wall-modeled (WallModel BC, Reichardt) and wall-resolved (no-slip) meshes.

Practical note (cloud container): the container is reclaimed a few minutes after the agent session
goes idle, killing every run (happened 2026-12-05 at ~18:45 and ~20:53 UTC). Long runs need
`autosave interval = 20` and an active session; runs were relaunched from the newest autosave.

Branch: `arr/wall_model_jacobians`. Times are wall-clock on 1 core (sequential build, 4 runs
sharing a 4-core machine), so they are comparable only roughly (±20 %).

## Open items (line preconditioner)
* Repeat the frozen vs rebuilt line runs 2-3 times each: the start-up transient varies by ~10 min between equivalent runs.
* Stop the SER loop at round-off (the residual ratio stays ~0.99 and steps are rejected until the budget ends).
* Why the in-run masked assembly gain (8.0 -> 7.7 s) is smaller than in one-step tests (9.7 -> 6.7 s).
* Parallel / unstructured meshes (plan of 2026-12-15): (1) block Thomas [done, item 35]; (2) rank-local, wall-seeded lines [done, item 36;
  Jacobian weights; geometric weights still needed for a line-aware partitioner];
  (3) parallel p=0 coarse level (PETSc MPIAIJ, GAMG block size 6); (4) only if cut lines hurt: contiguous line-aware
  partitions (offline renumbering with lines contiguous + SFC split points snapped to line ends, keeps the parallel HOPR
  read) or a post-pass moving cut lines to the rank of their wall element (METIS); (5) serial vs 2/4 ranks verification; (6) batched GPU line solves.
* LAPACK-free line factorization is 6x slower (explicit inverses, naive matmul): LU solves + faster dense kernels
  (same kernels as the planned GPU batched module).
* MPI: local preallocated CSR pattern for the line Jacobian (the non-preallocated assembly is ~2.5x slower).

## Summary of findings (latest first)

### 36. LuDecomp fix; Block-Line in parallel with rank-local, wall-seeded lines (2026-12-16)
* LuDecomp (DenseMatUtilities, used whenever HAS_LAPACK is not defined) chose each pivot from the not-yet-updated
  column (row-by-row Doolittle). On 72 real flat-plate blocks (diagonal blocks and line Schur complements): element
  growth up to 8e5, solve errors 3e-5 - 0.11 (LAPACK dgetrf: <= 1.2e-9). Replaced by a right-looking LU with partial
  pivoting and the same storage/permutation convention (LUsolve unchanged): max error 1.5e-9 on the same blocks.
  * The foundation library had not been recompiled since WITH_LAPACK was introduced (make does not track macros), so
    all earlier Block-Jacobi runs used the faulty LU for the diagonal blocks. With an accurate LU one step at
    dt = 5e-2 takes 27 GMRES iterations instead of 28 (small effect; the line solvers always called LAPACK directly).
  * Build without LAPACK (clean build, no -DHAS_LAPACK): block Thomas self-test 2.3e-10 (was 3e4), 12 its as with
    LAPACK; Block-Jacobi 27 its. But the factorization takes 17.8 s vs 3.0 s (explicit inverses + naive matmul): the
    LAPACK-free path needs LU solves instead of inverses and a faster LU (column-oriented, row swaps).
* Block-Line with MPI (lines never cross ranks): the Jacobian of the line preconditioner masks out MPI faces, the CSR
  is assembled locally (non-preallocated path: the preallocated pattern uses global columns), the exact wall-model
  block is skipped when the off-wall element is on another rank. Lines: (1) every element with a no-slip/wall-model
  face starts a line through the opposite face, continued through opposite faces while the coupling across that face
  is >= `line ratio` x every lateral one ("line wall seeding", default on); (2) greedy pass for the rest, now also
  straight (a line leaves an element through the face opposite the one it entered). lines_<rank>.dat with global IDs.
* M1, one Newton step at dt = 5e-2, SFC partitioning (contiguous file numbering = horizontal layers on M1, i.e. the
  worst case: every wall column is cut, `figs/lines_ranks.png`):

  | ranks | Block-Line GMRES its | longest line per rank | Block-Jacobi its |
  |---|---|---|---|
  | 1 | 12 (319 lines, 37 of 40 wall elements start lines) | 48 | 27 |
  | 2 | 13 | 7 (wall rank) / 48 | 27 |
  | 4 | 16 | 4 (wall rank) / 4 / 22 / 48 | 27 |

  Self-test <= 1.7e-10 on every rank. Frozen lines work with MPI (3 steps on 4 ranks: 16/16/16 its). The local
  non-preallocated assembly is slow (3.3-5.2 s per rank for 168 elements vs 6.5 s for 672 serial): a local
  preallocated CSR pattern is needed.

### 35. Block Thomas line solver (2026-12-15)
* `line solver = "thomas"` (default) / `"banded"`. Block LU along each line with partial pivoting inside each Schur
  complement (LAPACK dgetrf/dgetrs, dgemm): S_1 = D_1, S_k = D_k - L_k G_{k-1}, G_k = S_k^{-1} U_k; apply = forward
  solves with S_k + back substitution with G_k. No pivoting across blocks; rank-local by construction.
* The first block Thomas (no LAPACK) failed its self-test even at dt = 1e-5. It used the built-in LuDecomp, which
  chooses each pivot from the not-yet-updated column (Doolittle by rows); with dgetrf the same algorithm passes.
* M1, N=4, BR2 state of B2W_P, one Newton step, sequential runs:

  | dt | solver | self-test error | factorization | GMRES its |
  |---|---|---|---|---|
  | 5e-2 | Thomas | 1.2e-10 | 3.00 s | 12 |
  | 5e-2 | banded | 2.8e-10 | 4.42 s | 12 |
  | 5 | Thomas | 2.2e-10 | 2.71 s | 27 |
  | 5 | banded | 7.2e-10 | 4.49 s | 27 |
  | 5e-2, p-MG line smoother | Thomas / banded | | 2.33 / 4.05 s | 5 / 5 |

  Identical iterations and residuals, slightly smaller self-test error, 1.5-1.7x faster factorization.
* The in-line off-diagonal blocks are dense at N=4 (U_k: 260 of 300 rows, all 300 columns nonzero: BR2 couples the
  neighbour's whole gradient), so the cost is dense LU + products: ~1.3e8 flop per line element.

### 34. Frozen lines with masked Jacobian assembly (2026-12-14)
* Code (8fea1444, branch arr/line_jacobi_preconditioner): `line fixed = .true.` builds the lines from the first, full
  Jacobian and then assembles only the diagonal and the in-line neighbour blocks (face mask in AnJacobian_t, per
  instance, so the p-MG coarse Jacobian is untouched; M1: 353 of 1282 interior faces); `line rebuild interval = n`
  rebuilds them every n Jacobians. CSR_Search now uses a binary search (linear fallback): the linear search over
  ~1500 entries per row cost 2.5 s per Jacobian.
* One Jacobian on M1, N=4 (phase timers, 2 runs sharing the machine): diagonal blocks 7.2 s into CSR (5.0 s into the
  block-diagonal matrix), all neighbour blocks 3.3 s, masked 0.8 s; with the binary search the diagonal blocks take 6.1 s.
  Sequential, late state: full 10.5 s (linear search) / 9.7 s (binary) / masked 6.7 s. GMRES iterations and linear
  residuals are identical with frozen lines (Block-Line and p-MG line smoother).
* 2 h reruns (B2W_LN5, B2W_PMGL5) vs the runs with lines rebuilt at every Jacobian (B2W_LN3, B2W_PMGL3):

  | run | x-mom < 1 / 1e-2 / 1e-4 / 1e-6 at [s] | mean step [s] | median N=4 Jacobian [s] | final x-mom |
  |---|---|---|---|---|
  | Block-Line, rebuilt | 2315 / 2820 / 3888 / - | 26.8 | 8.0 | 2.6e-6 |
  | Block-Line, frozen | 2632 / 3565 / 4572 / - | 24.5 | 7.7 | 1.2e-6 |
  | p-MG line, rebuilt | 2056 / 2235 / 2538 / 2848 | 33.2 | - | 3.2e-10 |
  | p-MG line, frozen | 2820 / 3011 / 3489 / 3550 | 29.8 | - | 3.1e-10 |

  Steps are 7-10 % cheaper, but the frozen runs left the start-up transient 5-13 min later (34 more steps for p-MG),
  so the time to convergence is longer in this pair. The transient varies by ~10 min between otherwise equivalent runs
  (cf. B2W_PMGL vs B2W_PMGL3), and the machine was ~8 % slower during the second pair (median line factorization
  3.7 s vs 3.45 s), so one run each does not resolve the effect of freezing. The lines change little during a run
  (318-335 lines, 274-290 single elements; frozen 320-321). After round-off (SER residual 7e-11 at 4000 s) PMGL5 spent
  the rest of the budget on rejected steps (residual ratio 0.99, GMRES cannot reduce it further); a stop at round-off
  is still missing.
* The in-run assembly gain is smaller than the one-step tests suggest; remaining costs per step: diagonal blocks
  ~6 s, line factorization ~3.5 s.

### 33. Element-line smoother: p-MG with line smoothing converges BR2 to round-off in 52 min (2026-12-13)
* Code on branch `claude/gallant-pasteur-iuy8a8` (from arr/wall_model_jacobians b19993ea), file
  MatrixFreeGMRESClass.f90 + Makefile.in:
  * `preconditioner = "Block-Line"`: assembles the N=4 Jacobian (CSR BlockA), builds element lines from the
    Jacobian coupling weights w_ij = max(|A_ij|_F/|A_ii|_F, |A_ji|_F/|A_jj|_F) (elements visited by anisotropy,
    greedy growth while a link is >= `line ratio` (2) x the others and among the neighbour's two strongest links;
    Mavriplis / Fidkowski et al. 2005), then factorizes each line. Mesh-agnostic: only the matrix is used.
    Keywords `line ratio`, `line fixed`, `line dump` (lines.dat + self-test). Serial only for now.
  * `pmg smoother = "line"` (and `pmg smoother damping`): the same line solve as the fine smoother of the p-MG preconditioner.
  * Block Thomas (no pivoting across blocks) is unstable on the near-wall lines (self-test error 3e4, O(1) even at
    dt = 1e-5); pivoted banded LU (LAPACK dgbtrf, kl = ku = 2 nb - 1) gives 3e-10. New build option `WITH_LAPACK=YES`
    (-DHAS_LAPACK, -llapack -lblas without MKL). OpenBLAS is multithreaded: set OPENBLAS_NUM_THREADS=1 (6x slower otherwise).
* Lines on M1 (ratio 2): 319 lines, 274 single elements, 22 wall-normal boundary-layer columns of 8-10 elements and two
  48-element streamwise far-field lines; ratio 1.5 / 2 / 4 give the same GMRES counts. Building lines takes 0.3 s.
* One Newton step from the BR2 Block-Jacobi state at 2 h (machine shared, timings inflated), GMRES iterations:

  | dt | Block-Jacobi | Block-Line | p-MG 4->0, BJ 1+1, AMG at p=0 | p-MG 4->0, line 1+1, AMG at p=0 |
  |---|---|---|---|---|
  | 5e-2 | 28 (18 s) | 12 (18 s) | 298 (180 s) | 3 (21 s) |
  | 0.5 | 105 (47 s) | 21 (21 s) | | 7 (25 s) |
  | 5 | >300 (94 s) | 24 (17 s) | | 9 (22 s) |

  Line-based iteration counts are almost dt-independent. Cost of a Block-Line step: CSR Jacobian assembly 9-11 s,
  line factorization 3.5-5.6 s, GMRES ~3 s; peak RSS 4.2 GB.
* 2 h runs, BR2, from the N = 1 start-up state (F1_M1_bj), protocol P, 1 core (`figs/br2_lines.png`):

  | method | x-mom | SA | drag | first time x-mom < 1e-2 / 1e-6 |
  |---|---|---|---|---|
  | Block-Jacobi, eta = 2 | 1.0e-1 | 6.7 | 2.919e-3 | - / - |
  | Block-Jacobi, eta = 6 | 3.6 | 83 | | - / - |
  | p-MG 4->0, BJ 3+3, AMG at p=0 | 0.33 | 103 | | - / - |
  | p-MG 4->0, BJ 5+5, AMG at p=0 | 0.72 | 282 | | - / - |
  | Block-Line | 6.8e-5 (6350 s) | 4.9e-3 | 2.917e-3 | 4471 s / - |
  | **p-MG 4->0, line 1+1, AMG at p=0** | **3.2e-10** | **1.2e-9** | **2.917e-3** | **2607 s / 3232 s** |
  | (BR1 Block-Jacobi, earlier) | 2.5e-4 | 0.36 | 2.918e-3 | |

  * eta = 6 is worse than eta = 2; more BJ sweeps in p-MG do not take it off the plateau.
  * p-MG with the line smoother leaves the transient at ~40 min, then SER grows dt to 7e2 (Newton) and the residual
    falls from 1 to 1e-6 in 14 min. Block-Line alone grows dt to 6 and converges linearly.
  * Both runs then lost their remaining time to rejected steps: once ||F|| is tiny the GMRES relative tolerance
    min(0.5 ||F||, 0.1) is ~1e-9, GMRES hits 300 its and SER rejected the step even though the residual dropped
    (ratio 0.07), halving dt each time (PMGL: 3232 s -> 5272 s for one accepted step; Block-Line: last 650 s).
    Fix (BDFTimeIntegrator.f90): an unconverged linear solve is accepted as an inexact Newton step when the residual
    drops below 0.5 x the previous one (4ce153cd). Reruns with the fix (dashed in the figure: before the fix):

    | run | x-mom < 1 / 1e-2 / 1e-4 / 1e-6 / 1e-9 at [s] | final x-mom, SA |
    |---|---|---|
    | Block-Line (B2W_LN3) | 2315 / 2820 / 3888 / - / - | 2.6e-6, 6.8e-4 (6876 s) |
    | p-MG line 1+1 (B2W_PMGL3) | 2056 / 2235 / 2538 / 2848 / 3139 | 3.2e-10, 6.2e-10 |

    p-MG with lines now reaches round-off in 52 min (was 90 min) and 1e-6 in 47 min. The start-up phase also differs
    (some early inexact steps are now kept), so part of the gain is a different transient. Block-Line still slows down
    below 1e-4: its dt stays at ~6 (no Newton phase), and GMRES needs >100 its per step at tight tolerances.
* Conclusion: the fine smoother was the bottleneck. With lines that capture the wall-normal coupling, the p=0 coarse
  correction works and p-MG-preconditioned JFNK becomes the fastest method by far. Next: cheaper assembly (only the
  diagonal and in-line blocks are needed), Jacobian reuse, MPI (line-aware partitioning / lines cut at ranks), GPU.

### 32. Why p-MG loses to Block-Jacobi: one smoothing sweep is far too little (2026-12-13)
* SER sets one global dt; JFNK + p-MG is one Newton step per dt with p-MG preconditioning GMRES, the coarse matrix
  carries the same I/dt shift. GMRES stops at rel. tol min(0.5 ||F||, 0.1), so the preconditioner also changes the
  nonlinear path: in the 2 h runs the p-MG runs sat at dt ~1e-4 (median 8e-5 for 4->0 LU) vs 4e-2 for Block-Jacobi,
  with fewer GMRES its per step only because dt was small.
* One Newton step at fixed dt = 5e-2 from the BR2 Block-Jacobi state at 2 h (B2W_P step 3450), 1 core (2 runs sharing 4 cores):

  | preconditioner | GMRES its | Newton step [s] |
  |---|---|---|
  | Block-Jacobi | 28 | 14 |
  | p-MG 4->0, 1+1 BJ sweeps (default), GMRES+GAMG 1e-2 at p=0 | 298 | 180 |
  | same, LU at p=0 | >300 (not converged) | |
  | 2+2 sweeps | 144 | 146 |
  | 3+3 sweeps | 23 | 40 |
  | 5+5 sweeps | 15 | 38 |

  The coarse solve is not the problem: the inner right-preconditioned GMRES+GAMG reaches 1e-2 in 2-7 its. GAMG
  hierarchy: 4032 -> 427 -> 174 -> 70 -> 27 rows (5 levels, operator complexity 1.09), plain aggregation
  (agg_nsmooths 0, threshold 0.02, sym graph), Richardson + ILU(0) 1 sweep per level, LU on 27 rows; no block size
  given (scalar aggregation of a 6-equation system).
* The restriction is the L2 projection (quadrature-weighted transpose of the prolongation), not point injection.
* With 1+1 undamped Block-Jacobi sweeps the two-level cycle is much worse than Block-Jacobi alone: the stationary BJ
  sweep does not damp the error the p=0 space cannot represent, and the coarse correction adds error. With >= 3 sweeps
  the cycle beats BJ in iterations (15-23 vs 28) but not in time: every sweep after the first needs a matrix-free
  residual evaluation, so a 5+5 cycle costs ~11 fine residual evaluations per GMRES iteration vs 1 for BJ.
* Consequence for the fine smoother: it must be cheaper per sweep (no full residual evaluation per sweep, or a stored
  operator), damped, or Krylov-accelerated; and every reported p-MG result (1+1 sweeps) is a lower bound.

### 31. BR2 (merged from arr/jacobian_jfnk_rans): Jacobian tests, a boundary fix, and all solvers rerun (2026-12-13)
* Merged origin/arr/jacobian_jfnk_rans into arr/rans_jacobians (0397a5a8, 29c5e307), then into this branch (4cf1de67). The BR2
  analytical Jacobian was compiled out with Spalart-Allmaras (`#ifndef SPALARTALMARAS` guards, also around the BR1 lifting
  terms); the guards are removed. New unit tests: NSSA_BR2, NSSA_BR2_WarpedLGL, NSSA_WallModel_BR2, P0_BR2, P0_WallModel_BR2.
  All pass: flow blocks <= 2e-7; with this branch's SA-row check the BR2 SA rows agree to 1e-7 (diagonal) and 8e-8 (off).
* Bug (7e57fa59): FreeSlipWall did not set the SA variable of the exterior FlowState (kept its initial value). BR1 is not
  affected (it uses FlowGradVars) and is bit-identical after the fix; BR2 and IP with boundary penalty change in the
  ReflectiveWall elements upstream of the plate (nu-tilde up to ~50 % near the leading edge).
* BR2 vs BR1 is a genuine scheme difference near the leading edge and the wall elements, not a bug: BR2 states restarted
  from BR1 states start with residuals 1e5 x larger (IP is larger still). Penalty eta = 2 (default) beats eta = 6.
* Restarts from BR1 states (Block-Jacobi + SER, 1 h, `figs/br2_restart.png`): R1 BR2 reaches x-mom 1.5e-3 (BR1 plateau 3.2e-3)
  with half the GMRES iterations; M1 from L_bj 0.92 (BR1 0.105). Drag M1 2.937e-3 vs 2.921e-3, R1 2.877e-3 vs 2.878e-3.
* Start-up from uniform flow (`figs/br2_startup.png`): BR2 RK at N = 1 to step 3000 costs 1204 s (BR1 1309 s); then protocol P
  reaches x-mom 0.10, drag 2.923e-3 at 2 h (BR1: 2.5e-3 at the same time). The SER-at-N = 1 and N = 0 start-ups rose to x-mom 1e2-2e3 within 5 min and were then lost to a container restart (inconclusive).
* All implicit methods from the same N = 1 start-up state (F1_M1_bj), BR2 on every level, 1 core, ~2 h (`figs/br2_methods.png`):

  | method | x-mom | SA | drag | earlier BR1/IP run |
  |---|---|---|---|---|
  | Block-Jacobi, protocol P | 1.0e-1 | 6.7 | 2.919e-3 | BR1 2.5e-4, 0.36, 2.918e-3 |
  | JFNK + p-MG 4->0, LU at p=0 | 0.81 | 288 | 3.103e-3 | IP 2.6, 281, 3.120e-3 |
  | JFNK + p-MG 4->0, GMRES+AMG (30 its, 1e-2) at p=0 | 393 | 6.4e3 | 3.458e-3 | dt collapsed to 2e-6 |
  | JFNK + p-MG 4->2->0, LU at p=0 | 10.2 | 294 | 3.005e-3 | |
  | JFNK + p-MG 4->2->0, GMRES+AMG 1e-2 | 12.7 | 297 | 3.001e-3 | |
  | JFNK + p-MG 4->2->0, GMRES+AMG 1e-4 | 0.88 | 283 | 3.107e-3 | |
  | FAS-JFNK 4->0, GAMG at p=0 | 0.70 | 156 | 2.970e-3 | IP 7.1e-2, 0.87, 2.919e-3 |

  Matching BR2 discretizations on all levels do not rescue the p-MG-preconditioned JFNK: every p-MG run (BR2 or IP, two- or
  three-level, LU or AMG at p=0) stalls with the SA residual at ~280-300 and drag 3.0-3.1e-3, i.e. the SA transient is not
  advanced. Several AMG iterations at p=0 do not help (4->0 diverged; 4->2->0 1e-4 equals LU). Block-Jacobi remains the best,
  but BR2 converges ~400 x slower than BR1 in the x-momentum residual at 2 h. Conclusion: the bottleneck is the fine-level
  smoother / the SA transient, not the coarse solve. Next: pick the scheme and improve the fine smoother.

### 30. Merge of the upstream Jacobian-residual consistency changes; impact on the report (2026-12-11)
* Merged origin/arr/rans_jacobians (72 commits) into arr/wall_model_jacobians (b8e045d; PR 181 now clean). Upstream makes the
  viscous Jacobian consistent with the solver: strong-form gradients with the metrics at the gradient node, Cartesian face-gradient
  derivatives with each element's own metrics, d(qHat - q)/dq on the faces, neighbour metrics on MPI faces, strong-form BR1 boundary
  jump; plus #171 (IP lifting factor and penalty in the GPU port, already on this branch), SRF, shock capturing.
* Resolution: QHatDerivatives kept (IP variants), shifted to d(qHat - q)/dq; SA source-gradient term uses Jac directly; this
  branch's RightSideGradJacobianToOwnMetrics removed (with the Cartesian face derivatives it applied the correction twice: the
  NonUniform unit tests failed at 3-7 %); BR1 lifting terms kept with SA (upstream c675bfa9 had turned them off). All NS and NSSA
  unit tests pass, serial and 2 processes. CI: everything passes except NS step CylinderSCWallFunction, which fails on the
  upstream base branch too.
* The NSSA residual is unchanged by the merge: only the Jacobians (preconditioners) can differ. pmg check jacobians now also
  checks the N=4 diagonal blocks (324c7be). Old vs merged code, same states:
  * M1 N=4 BJ blocks: identical (flow <= 2e-6; 24 SA entries off in both). p=0 full matrix: identical (kinks only).
  * R1 N=4 BJ blocks: old flow <= 7e-5 and SA diagonal 2e-3 at the no-slip wall (2247 entries off), merged <= 2e-6 (65).
  * M1 p=2 full matrix: old SA diagonal of the wall elements off by up to 10 % (the open item of 27), merged <= 1e-4.
  * The mesh stretching did not cause a mismatch (affine rectangles; face metrics already handled by dc8e063).
* Effect: BJ GMRES its identical (M1 9/59, R1 3/21); BJ SER M1 from L_bj 0.106 -> 0.105 after 1 h; R1 plateau unchanged
  (~3e-3, turb ~1.9); two-level p-MG (pc 0, 2) and 4->2->0 identical; AMG at N=2 and p=0 within the run-to-run spread.
  Only material difference: R1 with BJ as the multigrid smoother (4->0 IP LU, dt 1e-2): 47 -> 18 its (not in the report).
  No reported result changes.

### 29. Audit: which results the later fixes could have changed, and reruns (2026-12-11)
Fixes after the first coupled-solver results: SA source neighbour-gradient term (806f326; off-diagonal blocks only), multilevel
p-MG FD step (only that option, results already post-fix), IP scalar-penalty stale viscosities (scalar penalty unused), stale
incremental builds (all reruns from a clean build, binary horses3d.nssa.fixed), plus the usage findings of 28 (GAMG cycle not a
contraction at large dt; left-preconditioned inner GMRES). Report section "Impact of the later fixes" (sec:audit).
* Not affected: every Block-Jacobi result (diagonal blocks only); BJ linear solves reproduce 9 / 59 its exactly.
* Not rerun (BR1 neighbour blocks approximate anyway; verdict unchanged): Block-SGS / PETSc ILU on BR1 blocks, two-level p-MG with
  BR1 at N=1, FAS-JFNK and p-MG with BR1 at p=0 (their "approximate BR1 blocks" diagnosis is revised: at p=0 those blocks are only
  1e-3 off; the missing SA term and the non-contracting GAMG cycle explain more).
* Rerun (scripts rr_lin.sh, rr_lin_br1.sh, rr_petsc.sh, rr_nl.sh; run dirs RL_*, RZ_*, RN_*, R*_Lbj, R*_M1):
  * Jacobian validation (unit test controls, SA rows now checked): all IP cases 1e-7 or better in NS and SA rows (before 806f326
    SA neighbour rows 1e-2..1e-1); BR1 p=0 1.2e-3 (approximate blocks). Test fix 63dc391 (0/0 in the pointwise check, IIPG p=0).
  * Two-level p-MG linear: IP coarse within one iteration (e.g. 12/300, 11/93, 7/47, 4/14, 7/53, 5/19); BR1: p=0 GAMG 18 -> 14,
    p=1 LU at dt 5e-2 201 -> 91.
  * p=0 PETSc table (14 configurations) and N=2 table (7): within a few iterations.
  * Multilevel: within two iterations (L5 GAMG 7/300).
  * Nonlinear from L_bj (1 h): pc0 GAMG 1.2 (1.2), pc1 ILU 3.0 (3.7), pc2 ILU 0.055 (0.043), FAS-JFNK 1.8 (1.7).
    Whole runs (2 h): pc0 GAMG 2.8 (1.5), pc2 ILU 0.77 (200: now through the start-up), FAS-JFNK 0.066 (0.075; 24 of 70 fine
    corrections accepted). P (BJ): 2.4e-4. Conclusions unchanged.

### 28. Galerkin R A P coarse operator and multiple AMG cycles (2026-12-10)
* `pmg galerkin coarse = .true.`: coarsest matrix = R A P of the parent level's matrix-free operator, by probing
  (18 colours, 108 probes on M1). ||(RAP - A_r) v|| / ||A_r v|| = 0.26–0.34 (2 levels; smooth and oscillatory v alike).
* One Newton step from L_bj, GMRES its (BJ 9 / 59):

  | levels, coarse solve                 | dt = 1e-2 | dt = 5e-2 |
  |--------------------------------------|-----------|-----------|
  | 4->0 rediscretized, LU               | 11        | 93        |
  | 4->0 Galerkin, LU                    | 11        | 89        |
  | 4->2->0 rediscretized, LU            | 6         | 35        |
  | 4->2->0 Galerkin, LU                 | 7         | 33        |
  | 1 / 3 / 5 GAMG cycles (Richardson)   | 7 / 8 / - | 300       |
  | GMRES-GAMG, rtol 1e-2 (left prec.)   |           | 300       |
  | GMRES-GAMG, right prec., rtol 1e-2   |           | 39        |
  | GMRES-GAMG, right prec., rtol 1e-4   |           | 35        |
  | GMRES-ILU(0), right prec., rtol 1e-2 |           | 38        |

* The coarse-operator mismatch is not the limitation: the exact Galerkin coarse correction changes little, and with
  2 levels it still loses to Block-Jacobi (89 vs 59): p = 0 is too coarse a space for the error left by one BJ sweep
  at N = 4. With the p = 2 level in between the V-cycle beats BJ (33–35 vs 59 its), but not in wall time (34–37 s vs
  27 s per Newton step).
* One GAMG V-cycle on the p = 0 system at dt = 5e-2 amplifies the residual by 3e4–1e5 (-ksp_monitor_true_residual):
  it is not a contraction, so more cycles cannot help, and every earlier "GAMG at p = 0" result at large dt used a
  divergent coarse solve. At dt = 1e-2 it contracts. As a Krylov preconditioner GAMG still works, but the inner
  GMRES must be right-preconditioned (-ksp_pc_side right): PETSc's default left preconditioning stops on the
  preconditioned residual, which an exploding GAMG cycle makes meaningless (the "rtol 1e-2" run failed for that
  reason).

### 27. Coarse-level Jacobians validated on the flat plate; SA source neighbour-gradient term was missing (2026-12-10)
* `pmg check jacobians = .true.`: each coarse level's analytical Jacobian vs forward/backward finite differences
  of that level's residual at the restricted L_bj state (M1, wall model, SA-neg/ft2/rmax, IP SIPG on the coarse
  levels), per equation pair, with |Jf - Jb| as kink indicator.
* Bug: the SA source term depends on the lifted gradient, i.e. on the neighbours through qHat; only the element's
  own part was in the Jacobian. SA row of the wall elements vs the element above: 100 % error (analytical ~1 vs
  FD ~3e4 at p = 0). Fixed in the off-diagonal blocks: p = 0 now 6e-6 / 3e-5 / 5e-4 (cols rho, rhou, rhov),
  p = 2 4e-3 / 2e-3 / 2e-2 (comparable to the kinks). Remaining large entries are kinks (|w| at w = 0 in this
  2D case). Open: SA-row diagonal entries of wall elements at p = 2 off by 0.2–2.4 % (no kink; LGL wall nodes?).
* The unit test only reported the SA row; it is now checked with its own scale. Without the fix the NSSA IP tests
  fail (6–15 %), with it they pass at 1e-8.
* BR1 must not be used on coarse levels: its off-diagonal blocks are a compact approximation (1e-3 at p = 0,
  0.15–0.5 in the unit tests), dropped from the study. Each level is rediscretized (no R A P), same dt on all levels.
* Linear study with the corrected Jacobian: unchanged (4->0 IP LU 11/93; 4->2->0 IP LU 6/35, GAMG 7/300; BJ 9/59).
  The missing term was real but not the cause of the large-dt behaviour: with a validated coarse matrix, an exact
  p = 0 solve still loses to Block-Jacobi at dt = 5e-2 (93 vs 59), so the limit is the coarse operator (p = 0
  rediscretized IP vs N = 4 BR1 fine operator, non-Galerkin) and the single-GAMG-cycle coarse solve.

### 26. Multilevel linear p-multigrid preconditioner (LinearMultigridSolverClass revived), CI fixes (2026-12-10)
* `preconditioner = "multilevel p-multigrid"`: V-cycle of the (previously unmaintained) linear multigrid class as the
  right preconditioner of matrix-free GMRES. Levels from `multigrid levels` + `define levels x/y/z`; Block-Jacobi
  smoothing (`pre/post smooths`, default 1) with analytical diagonal blocks only on all levels but the coarsest, which
  gets the full CSR Jacobian and a PETSc solve (`pmg coarse petsc options`, prefix `pmgc_`).
  `pmg matrix-based coarse levels = .false.` keeps every level matrix-free (BJ also on the coarsest; no PETSc needed).
  `coarse viscous discretization = "IP"` applies to all coarse levels.
* Bug found (the cause of "BJ alone converges, BJ + coarse full matrix fails"): the class's matrix-free J·v used
  `MF_JacVecMul` with eps = 1e-8(1+|x|), i.e. a round-off-dominated finite difference (R·A·P vs A_c differed by
  56 % (IP) / 79 % (BR1), while R·P = I to 1e-16 and the coarse evaluations leave no state behind). Replaced by the
  Walker–Pernice step used by the outer GMRES, with Ur and F(Ur) cached per level. It was not the BR1/IP switch.
* Linear study from L_bj (GMRES its / solve time; BJ 9 / 15 s and 59 / 27 s):

  | levels (coarse solve)        | dt = 1e-2   | dt = 5e-2    |
  |------------------------------|-------------|--------------|
  | 4 -> 0 IP (LU)               | 11 / 24 s   | 93 / 119 s   |
  | 4 -> 0 BR1 (LU)              | 14 / 30 s   | 300          |
  | 4 -> 2 -> 0 IP (GAMG)        | 7 / 26 s    | 300          |
  | 4 -> 2 -> 0 IP (LU)          | 6 / 24 s    | 33 / 66 s    |
  | 4 -> 2 -> 0 BR1 (GAMG)       | 20 / 41 s   | 300          |
  | 4 -> 3 -> 2 -> 1 -> 0 IP (GAMG) | 6 / 34 s | 300          |

  The 2-level case reproduces the old two-level preconditioner (11 / 94), which validates the class. Three levels with
  IP lower the iterations (6–7 vs 9; 33 vs 59) but one V-cycle with a single BJ sweep per level costs more than the saved
  iterations; at large dt one GAMG V-cycle on p = 0 is too weak (the exact LU converges). The two-level p_c = 2 + ILU(0)
  (5 / 19 its) is still the strongest per iteration.
* CI on PR 181: all failures were compile errors (IP/SA symbols in NS builds, IRHO/IRHOE in iNS/MU builds) -> guarded.
  The NSSA IP unit test failed (3e-4): the scalar-penalty Jacobian read the face viscosities `mu_NS`, which hold the
  last residual evaluation's state (the test deliberately leaves stale faces); now computed from the current face states.
  New unit-test controls: `AnalyticalJacobian_NSSA_P0_IP`, `AnalyticalJacobian_NSSA_P0_WallModel` (p = 0, 8e-8).
  New regression control: `CylinderIP_BDF2_MLPMG.control` (multilevel p-MG N = 3 -> 2 -> 1, matrix-free levels, no
  PETSc): 2–10 GMRES its per Newton step vs 8–45 with Block-Jacobi.
* CylinderIP_BDF2 references reset to this branch's CI values and tolerances relaxed from 1e-11 to 1e-6 (residual) /
  1e-8 (monitors): the Block-Jacobi run changes with the corrected Jacobian, the matrix-free runs differ by round-off
  amplified by long GMRES solves, and the base branch already failed its own Block-Jacobi reference in CI.
* Linear multigrid input: `pre/post smooths` accept one value or a list; level orders default to N - 1 per level.
* CI on 70846c3d: all jobs pass (NS, iNS, MU ×2, tools, horses2plt, mergeStatistics); only codecov/patch fails.

### 25. IP on the coarse level (per-mesh viscous scheme), exact IP Jacobian, p-MG as JFNK preconditioner (2026-12-10)
* Per-mesh viscous scheme (commit 6b76fcb): `coarse viscous discretization = "IP"` on the p-MG coarse sem and the
  coarsest FAS level; BR1 on the fine level.
* Jacobian validation (TestAnalyticalJacobian, Box27): IP p = 0 had 2.8e-2 / 1.2e-2 (diag / neighbour) errors: the
  tensor-penalty Jacobian froze dF/dgradQ at the side state and missed dF/dQbar. Fixed (viscosities at Qbar):
  7.6e-8 / 2.3e-8 (also with wall model; NIPG/IIPG identical at p = 0); p = 2 Gauss 1e-7. BR1 p = 0: 7.8e-8 / 1.2e-3.
  The p = 0 test state is shifted off element centres (equal LxF wave speeds -> kinks).
* Linear study from L_bj (GMRES its, dt 1e-2 / 5e-2): BJ 9/59; p-MG pc=0 BR1/IP GAMG 18/300, 13/300; exact LU pc=0 BR1/IP
  14/300, 11/94; pc=1 9/201, 7/48; pc=2 IP 4/14; pc=2 IP + ILU(0) 5/19; GAMG at pc=1,2 fails. IP >> BR1 on the coarse level;
  p = 0 too coarse from N = 4.
* Nonlinear, from L_bj (1 h): BJ 0.11; p-MG pc=2 IP ILU 0.043 (but turb 82, dt 3–8e-3 after many "residual increased"
  rejections); pc=0 IP GAMG 1.2; pc=1 IP ILU 3.7; FAS-JFNK IP 1.7.
* Whole runs (2 h): P 2.4e-4; F1 1.6e-2; FAS-JFNK with IP at p = 0: 0.075 (16/65 fine corrections accepted; BR1 at
  p = 0 stalled at 0.5); p-MG pc=0 IP 1.5; p-MG pc=2 IP ILU 200 (stuck in the start-up).
* Next: 3-level linear p-MG 4 -> 2 (IP, ILU/BJ) -> 0 (IP, GAMG); FAS-JFNK with IP on all coarse levels.

### 24. FAS 4 -> 0 with JFNK smoother, and p-multigrid preconditioner with p = 0 + GAMG (2026-12-10)
`mg smoother = JFNK` (commits 6df328c, 4d7ee42): own GMRES per level, one BDF1 Newton step per sweep, Block-Jacobi,
PETSc GAMG-ILU at p = 0, SER control per V-cycle, residual refreshed after each sweep, coarse-correction safeguard.
* Whole runs from the N = 1 start (M1): all variants (direct, after N = 2 stage, coarse dt scaled) stall at x-mom ~1,
  turb ~300 for > 1.5 h (P: leaves the plateau at 0.9 h, 1e-3 at 1.74 h). Fine-level coarse corrections rejected in
  almost every cycle (37/38, 9/9). Cycle cost 45–80 s (small dt) to ~250 s (dt 0.1–0.3: BJ GMRES 300 its on N=2–4).
* From L_bj (3 runs on 3 cores): BJ (new binary) 0.11 after 0.9 h (= F_base); FAS-JFNK 1.9 after 0.49 h (7 cycles);
  SER + p-multigrid preconditioner (BJ + p = 0 GAMG) 0.70 after 1 h.
* p-multigrid (p = 0 + GAMG) cuts GMRES its 5–25x at equal dt (177 -> 7.5 at dt 1e-2–3e-2, 43 s -> 14 s per solve),
  but at large dt its updates fail (GMRES 300 its, or residual ratio 5–180) and dt collapses 0.08 -> 5e-4.
* Diagnosis: inconsistent coarse operator (rediscretized BR1 with approximate neighbour blocks at p = 0). Next:
  Galerkin R A P coarse operator, or IP at p = 0.
* Infrastructure notes: OpenMPI binds 1-rank runs to core 0 -> use `--bind-to none`; do not rebuild while runs use
  the build tree's problem-file library (private copy bin2/libm).

### 23. AMG works with plain aggregation and a strong smoother (2026-12-09)
PETSc on the p = 0 system (finding 22) and on the N = 2 IP system, GMRES its per SER step:
* default GAMG (smoothed aggregation), BoomerAMG (nodal, AIR): 30–300 its, 10–15 rejected steps, also at p = 0
  → the failure is not the high order but the anisotropic, convection-dominated boundary-layer system.
* GAMG plain aggregation + 1 bjacobi/ILU(0) sweep per level (`-pc_type gamg -pc_gamg_sym_graph true
  -pc_gamg_agg_nsmooths 0 -pc_gamg_threshold 0.02 -mg_levels_ksp_type richardson -mg_levels_ksp_max_it 1
  -mg_levels_pc_type bjacobi -mg_levels_sub_pc_type ilu`): p = 0: 4–17 / 3–8 / 3–12 its on 1 / 2 / 4 ranks
  (bjacobi+ILU(0): 4–14 / 4–18 / 5–29). N = 2 IP: not robust – 1 rank several 300-its steps (7 rejected),
  2 ranks 3–17, 4 ranks 8–41 (bjacobi+ILU(0): 3–15 / 9–72); ILU-free smoother 23–300. AMG belongs on p = 0.
* ILU-free (GPU-capable) smoother `-mg_levels_ksp_type gmres -mg_levels_ksp_max_it 4 -mg_levels_pc_type
  pbjacobi`: p = 0, 2 ranks: 3–20 its. SOR smoother 3–11; BoomerAMG + Euclid smoother 3–12; Euclid alone 3–10.
* smoothed aggregation + ILU smoother: erratic (many 300-its steps).
Scripts: scratch `mp_p0.sh`, `mp_p0b.sh`, `mp_p0c.sh`, `mp_n2*.sh`; runs Z*, MS_*.

### 22. Polynomial order 0 (commit 051ea2e)
Geometry of order-0 elements/faces built at order max(N,1) and L2-projected (exact volumes and face area
vectors for (bi/tri)linear maps → free-stream preserved: continuity residual 1.6e-15). Also: nodal storage
always up to order 1, time-step estimate with element size for N = 0, BR1 lifting Jacobian face list (6
faces per node at p = 0), `mg minimum order` (FAS down to p = 0; a 5-level 4→0 FAS cycle runs).
p = 0 SER from the M1 N = 1 state: Block-Jacobi (= point Jacobi) 45–140 GMRES its, 125 steps to x-mom 1e-5;
PETSc ILU(0) on the full p = 0 Jacobian: x-mom 1.6e3 → 5e-6 in 16 steps (4–14 its, 9 s). BR1 (approximate
neighbour blocks) and IP (exact) behave the same at p = 0.

### 21. Old vs new options over whole runs (figure old_vs_new.png)
Only the 40-step N = 2 stage is a clear gain, with a wall model (M1 x-mom 1e-3 at 1.74 h vs 2.59 h; M2
converges). On R1 every new option (N = 2 stage, Jacobian reuse, split form) stalls at x-mom 3–7, while the
old direct N = 1 → 4 run reaches 1e-2 at 8.3 h. Final split-form chains (5.3 h): M1 1e-3 at 3.02 h (standard
1.74 h), same final level 2e-5; R1 stalls at 2.7 (standard with N = 2 stage: 3.6).

### 20. Fair IP comparison with the corrected q-hat Jacobian (2026-12-09)
M1, N = 2 from the N = 1 start-up, sigma = 10, tensor + boundary penalty, Block-Jacobi, SER, 200 steps/1500 s,
SIPG/NIPG/IIPG × Gauss/GL (runs IPq_*). No variant converges: x-mom drops to 3–20 in ~25 steps, then drifts up
(Gauss) or stays flat (NIPG/IIPG with GL, x-mom 3.7–6.5); SIPG blows up in the turbulence equation with both
node sets. GL needs more GMRES its per step; the SER dt is the same (3.3–3.7e-3) for both node sets – in
pseudo-transient runs dt is set by the globalization, not by a stability limit. The earlier "IP stable at
N = 2" (30–100 steps) does not hold over 200 steps.

### 19. Full runs from the N = 1 start with Jacobian reuse (2026-12-08): no clear gain
Same protocol as finding 14 (N = 1 start-up state → 40 SER steps at N = 2 → N = 4), now with
`ser jacobian every = 5` (and, on M1, also low-Mach preconditioning); 4 runs on 4 cores, two
restarted segments of 55 min. Time [s] to reach x-momentum < 1 / 0.1 / 0.01 / 0.001, and residuals
(x-mom / turb.) at 6500 s:

| case | < 1 | < 0.1 | < 0.01 | < 0.001 | at 6500 s |
|---|---|---|---|---|---|
| M1, Jacobian every step (P, finding 14) | 2855 | 4244 | 4905 | 6278 | 4.0e-4 / 0.48 |
| M1, every 5 | 3408 | 4754 | 5495 | 6561 | 1.5e-3 / 0.54 |
| M1, every 5 + low Mach | 4189 | – | – | – | 0.25 / 45 |
| M2, every step (P) | 4700 | 8422 | 10039 | 11765 | 0.89 / 21 |
| M2, every 5 | 4782 | – | – | – | 0.40 / 12 |
| R1, every step (P) | – | – | – | – | 11 / 254 |
| R1, every 5 | – | – | – | – | 7.0 / 219 |

From the start-up, Jacobian reuse is within the run-to-run spread (M1 ~10 % slower, M2 ~2× lower
residual at 6500 s). The 5–14× gain of finding 18 was measured from one intermediate state and does
not carry over to the whole run. Low-Mach preconditioning combined with Jacobian reuse is worse (the
lagged blocks keep an old mass matrix): use low Mach only with the Jacobian rebuilt every step.

### 18. Clean comparison (4 runs on 4 cores) of the new options, M1 from the L_bj state (2026-12-08)
Runs of 1 h started together, one core each (an earlier batch with 5–6 runs on 4 cores is not
comparable in wall time and is discarded). Container restart stopped them at ~3150 s.
x-momentum / turbulence residual vs wall time:

| run | 900 s | 1800 s | 2700 s | 3100 s | steps | GMRES its |
|---|---|---|---|---|---|---|
| baseline (Block-Jacobi + SER, standard form) | 1.3 / 110 | 1.7 / 51 | 0.23 / 14 | 0.15 / 7.1 | 73 | 11 225 |
| L_bj (same setup, earlier run) | 1.3 / 110 | 1.4 / 44 | 0.18 / 10 | 0.13 / 4.7 | | |
| `ser jacobian every = 3` | 2.7 / 92 | 1.1 / 32 | 0.13 / 6.7 | **0.061 / 3.1** | 91 | 11 734 |
| `pseudo-time preconditioning` (low Mach) | 2.6 / 92 | 0.50 / 33 | 0.16 / 9.0 | 0.087 / 4.2 | 61 | 11 599 |
| split form (Pirozzoli) + split-form Jacobian | 1.6 / 110 | 1.3 / 45 | 0.26 / 13 | 0.27 / 7.6 | 190 | 6 419 |

Second batch (same protocol):

| run | 900 s | 1800 s | 2700 s | 3100 s | steps | GMRES its |
|---|---|---|---|---|---|---|
| `ser jacobian every = 5` | 2.6 / 62 | 0.21 / 12 | 0.037 / 1.9 | **0.011 / 1.3** | 98 | 14 839 |
| low Mach (Jacobian every step; replicate of the run above) | 2.4 / 72 | 0.33 / 20 | 0.059 / 2.9 | 0.041 / 1.5 | 71 | 14 492 |
| split form + split-form Jacobian, every 3 | 1.7 / 73 | 0.62 / 21 | 0.19 / 8.8 | 0.077 / 6.3 | 309 | 8 484 |
| R1, every 3 (vs Q_R1_ref 4.8e-3 / 2.3) | 3.5e-3 / 2.4 | 4.6e-3 / 2.3 | 4.4e-3 / 2.1 | 4.9e-3 / 2.0 | 64 | 8 412 |

Third batch: `ser jacobian every = 5` replicate 0.028 / 1.5 at 3100 s (95 steps); every 10: 0.076 / 1.8;
every 20: 0.032 / 1.8; split form + split-form Jacobian every 5: 0.029 / 3.8 (256 steps). Five steps
is the best interval; split form with lagging matches the standard form in x-momentum.

The two low-Mach runs differ by 2× at 3100 s: run-to-run differences below ~2× are noise. Jacobian
lagging with 5 steps is 14× better than the baseline at 3100 s. The R1 plateau is unchanged.

* Jacobian lagging (3 steps) gives the largest gain: same progress per step, ~25 % more steps per
  hour, x-momentum 2.5× lower at 3100 s.
* Low-Mach pseudo-time preconditioning: ~1.7× lower at 3100 s; fewer but better steps.
* Split form with the split-form Jacobian now converges at almost the rate of the standard form
  (turbulence residual identical at 3100 s; with the standard-form Jacobian it stayed at x-mom 1.3,
  turbulence 116 after 1 h, finding 17). Its dt stays at ~7e-3 (vs 9e-2): cheaper, smaller steps.
* Not useful: GMRES equation scaling (expensive steps; turbulence residual stuck; on R1 the linear
  solves fail and dt collapses), `newton update limit = 0.1` (never active: ρ, ρE change < 10 %),
  free-stream SA value 5ν instead of 3ν on R1 (large transient, dt → 4e-5).
* Bug fixed: `InflowBC` looked up "Turbulence parameter theta"/"TurbIntensity" in mixed case but the
  BC reader lowercases keys, so the free-stream SA value could not be set (commit d3fe827).

### 17. Split-form volume Jacobian (commit 341e854)
With `inviscid discretization = split-form` the analytical Jacobian now contains the Jacobian of the
two-point volume term, dR_i/dQ_m = −sharpD(i,m) ∂F#/∂Q_R(Q_i,Q_m) − δ_im Σ_l sharpD(i,l) ∂F#/∂Q_L(Q_i,Q_l)
(central differences of `TwoPointFlux_Selector`, any averaging), in the same element blocks.
Check (M1, Pirozzoli, one Newton step at dt = 0.05, `linsolver rel tol = 1e-6`, 300 GMRES its,
Block-Jacobi): final linear residual 53.6 with the standard-form blocks, **33.0 with the split-form
blocks**, 36.0 with the numerical (colored finite-difference) blocks, which take 600 s to compute.
* Split form itself (1 h from the same M1 state as L_bj, standard-form blocks, runs S_pir/S_chd): the
  standard-form converged state has a split-form residual ~100× larger (x-mom 205 vs 2.3), the first
  9 steps are rejected (residual increase) and dt then stays at 1e-4–1e-3 (vs 2e-2 standard), with only
  4–7 GMRES its per step: the limit is nonlinear, not the preconditioner. After 1 h: x-mom 1.3
  (Pirozzoli), 4.0 (Chandrasekar) vs 0.075 for the standard form.

### 16. Local time stepping in the implicit solver (commit 341e854)
`implicit lts = .true.`: element pseudo time step dt·Δt_e^expl(CFL 1), dt = CFL number driven by SER
(`lts dcfl ratio` = viscous/advective CFL ratio; 1 = min(advective, viscous), 1e6 = advective only).
1 h from the same states as the global-dt references:

| case | CFL reached | x-mom / turb. after 1 h | global dt reference |
|---|---|---|---|
| M1, LTS adv.+visc. | 5e4 | 0.81 / 44 | 0.056 / 2.3 (L_bj) |
| M1, LTS adv. only | 1.4e3 | 0.20 / 6.9 | 0.073 / 2.8 |
| R1, LTS adv. only | 0.15 (falls) | 1.5e-3 / 2.4 | 4.6e-3 / 2.2 (Q_R1_ref) |

On M1 the CFL grows by orders of magnitude but the steps cost 300 GMRES its (Block-Jacobi cannot
solve the large-CFL systems) and the residual falls slower than with one global dt. LTS with a
Block-Jacobi preconditioner is not a win; it needs a stronger linear solver.

### 15. Resolved R1 plateau (x-mom ≈ 3e-3) is not a linear-tolerance issue
Two 7000 s continuations from the same R1 state (Hc3 autosave 3680, x-mom 3e-3, turb. 2.5):

| linear tolerance | steps (rejected) | GMRES its | x-mom (min) | turbulence |
|---|---|---|---|---|
| default (`linsolver tol factor` 0.5) | 110 (4) | 13 446 | 2.7e-3 (1.9e-3) | 1.8 |
| `linsolver rel tol = 1e-2` | 237 (9) | 8 871 | 6.2e-3 (2.9e-3) | 1.1 |

Neither breaks the plateau; dt stays at 1.5–5e-3. (The rel-tol run takes fewer GMRES iterations per
step early on, so this key is not uniformly "tighter" than the default when ‖R‖ is small.) The R1
plateau is attributed to the missing wall-normal coupling in the Block-Jacobi preconditioner and/or a
local non-smooth feature; it needs a coupled preconditioner (REPORT §5).

### 14. Order sequencing N = 1 → 2 → 4 cuts the N = 4 cost by 25–30 % on wall-modeled meshes
From the same N = 1 start-up state as F1 (`stages.sh ... "ser:1e-3:40:2 ser:0.01:100000:4"`, run P):

| run | x-mom < 1 | < 1e-1 | < 1e-2 | < 1e-3 | after 7000 s (x-mom / turb.) |
|---|---|---|---|---|---|
| F1: N = 1 → 4 | 3881 s | 5963 s | 7059 s | – | 1e-2 / 1.5 |
| P: N = 1 → 2 (40 steps, 106 s) → 4 | 2855 s | 4244 s | 4905 s | 6278 s | 2.4e-4 / 0.34 |

Same test on the other meshes (after 7000 s of N = 4 + N = 2 time; x-momentum / turbulence):

| mesh | direct N = 1 → 4 | with 40 steps at N = 2 |
|---|---|---|
| M2 (modeled, 1008 el.) | x-mom < 1 at 6148 s; 0.67 / 49 | x-mom < 1 at 4700 s; 0.45 / 15 |
| R1 (resolved, 1152 el.) | x-mom < 10 at 7537 s; 12 / 270 | x-mom < 10 at 1874 s; 10 / 240 |

On M2 the gain is ~25 %; on R1 the N = 2 stage gets through the initial transient faster but the
run then sits on the same plateau (x-mom ≈ 10, dt ≈ 1e-2) as H, so the resolved stall is not a
start-up issue.
Final (4 h runs): P_M2 reaches x-mom 1e-2 at 10 040 s and 1e-3 at 11 770 s (G never got below 6e-2 in
10 350 s). P_R1 is at x-mom 3.7 after 14 200 s. The direct R1 chain (H → Hc → Hc2 → Hc3, 4
restarts) reaches x-mom 1 at 4.6 h, 1e-2 at 8.3 h and 3e-3 at 10.2 h, with dt 1e-3–1e-2 throughout.
  The last 3 h restart (Hc3, to 11.3 h) stays at x-mom 2–3e-3, turbulence ≈ 2.5, dt falling to ~1e-3:
  a second plateau.

* The N = 2 stage must be **short**: a first attempt with 200 N = 2 steps reached residual 0.06 after
  ~40 steps and then drifted to residual ≈ 6 with dt ≈ 5e-5 (the N = 2 solution on these
  wall-modeled meshes is not well behaved; it only serves to transfer a smoother start to N = 4).
* `stages.sh` restarts with a different order now set `restart polorder k = 1` (commit a21a38b):
  without it the 2 → 4 restart read the file as Nz = 2 and stopped.
* One sample only: the run-to-run variability of the N = 4 transient is large (compare L_bj vs F1c,
  which continue similar F1 states at very different rates).

### 13. Two-level p-multigrid preconditioner and linear tolerance (commit de5c256)
`preconditioner = "p-multigrid"`: fine Block-Jacobi smoothing, coarse N = 1 child sem with the
analytical Jacobian incl. (approximate BR1) neighbour blocks, PETSc ILU(1) coarse solve.
* The "# ksp iter" column of the Newton output is the number of GMRES iterations. With the default
  tolerance (`linsolver tol factor` 0.5 × residual norm) the N = 1 solves take 1 iteration: the
  N = 1 dt stall (dt ≈ 2e-4) is nonlinear (step rejections), not a linear-solver limit
  (`linsolver rel tol` 1e-1/1e-2 change nothing at N = 1).
* N = 2, 30 SER steps from the same state:

| preconditioner | linear tol | final dt | residual | GMRES its/step | wall |
|---|---|---|---|---|---|
| Block-Jacobi | default | 1.4e-2 | 0.063 | 5–26 | 237 s |
| p-multigrid (1 pre, 1 post) | default | 5.4e-3 | 0.16 | 1–11 | 138 s |
| Block-Jacobi | rel 1e-2 | 1.1e-2 | 0.035 | 3–154 | 414 s |
| p-multigrid (1 pre, 1 post) | rel 1e-2 | 1.2e-2 | 0.038 | 2–99 | 455 s |

  With equal linear tolerance both reach the same state; p-multigrid needs ~2.5× fewer GMRES
  iterations but each costs ~3 residual evaluations, so the wall time is similar at N = 2.
  A tighter linear tolerance gives a better residual for the same number of steps.
* N = 4 (M1, from an F1 state at dt 0.08, default linear tolerance unless noted):

| preconditioner | steps | dt range | residual (normalized at restart) | GMRES its/step | wall |
|---|---|---|---|---|---|
| Block-Jacobi | 12 (2 rejected) | 0.04–0.09 | 0.84 → 0.74 | 38–291 | 1328 s |
| p-multigrid, 1 pre / 0 post | 17 (5 rejected) | 1.5–3e-3 | 1.3 → 1.4 | 4–11 | 1366 s |
| p-multigrid, 1/0, coarse N = 2 | 12 (8 rejected) | 6–9e-4 | 1.4 → 0.6 | 2–87 | 1707 s |
| p-multigrid, 1 pre / 1 post | 9 (4 rejected) | 6e-3–2e-2 | 1.0 → 1.2 | 7–28 | 955 s |
| p-multigrid, 1/1, `linsolver rel tol = 1e-2` | 11 (3 rejected) | 1.6–4.2e-2 | 0.59 → 0.62 | 25–145 | 928 s |

  With the default (loose, 0.5·‖R‖) tolerance the p-multigrid steps increase the residual
  although GMRES converges: a few p-multigrid iterations remove the smooth error but leave the
  local (stiff) part that Block-Jacobi removes first. With `linsolver rel tol = 1e-2` the steps are
  good.
* (Corrected 2026-12-07: the first version of this entry and of `figs/residuals_L.png` read the
  continuity and energy columns as x-momentum and turbulence, a bug in `tools/lparse.py`; the
  verdict is unchanged.)
* **2-hour comparison from the same M1 N = 4 state** (L_bj vs L_pmg, `figs/residuals_L.png`,
  `tools/cmpplotL.py`): Block-Jacobi (default tol.) takes x-momentum 2.3 → 1.7e-4 and turbulence
  119 → 0.22 in 1.9 h (131 steps, 26 550 GMRES its). p-multigrid (1/1, rel tol 1e-2) stalls at
  x-momentum ≈ 0.1–0.7, turbulence ≈ 100–170 (105 steps, 10 041 GMRES its, 0.65 s/it vs 0.26 s/it,
  frequent "linear solver did not converge" rejections at 300 its). Per GMRES iteration the two are
  similar up to residual 0.1 (right panel), but p-multigrid is 2.5× more expensive per iteration and
  its steps stay small. **Verdict: the two-level p-multigrid with the approximate N = 1 coarse
  Jacobian does not pay off; Block-Jacobi + SER remains the recommendation.** Probable reasons:
  the coarse operator (approximate BR1 neighbour blocks, re-discretised at N = 1) is not consistent
  with the Galerkin projection of the N = 4 operator, and a Block-Jacobi smoother is weak for the
  stretched wall cells.
* Re-evaluating F(Ur) after the coarse Jacobian (commit 13200d4) did not change this.

### 12. Block-SGS with approximate BR1 neighbour blocks diverges at N = 4
F2_M1_sgs (M1, N = 4, Block-SGS + `br1 off-diagonal blocks`, ft2, rmax 10) vs F1_M1_bj (same, Block-Jacobi):
after 1800 s F1 has residual 1.1e-2 at dt 0.07; F2 after 4500 s has residual ~5 with dt 1e-4 and
rising (stopped). Together with the N = 2 ILU result (finding 11) this shows that the compact
approximation of the BR1 neighbour blocks is too inaccurate for N ≥ 2: preconditioners that use
it (SGS, ILU, line-implicit) are worse than Block-Jacobi. It is only useful at N = 1.
Consequence: for N = 4 keep Block-Jacobi and accelerate it with a low-order (N = 1) coarse
correction (p-multigrid), where the N = 1 Jacobian with neighbour blocks + ILU(1) works.

### 11. PETSc preconditioner (ILU(k), ASM, ...) inside the matrix-free GMRES (commit b102993)
`preconditioner = "PETSc"`, `petsc options = "..."` (build `WITH_PETSC=YES PETSC_DIR=/usr/lib/petsc`;
the Debian PETSc 3.19 works with the sequential build). Smoke tests on M1 from the same N = 1
state, BR1 + GL with `br1 off-diagonal blocks`, 40 (N = 1) / 30 (N = 2) SER steps:

| N | preconditioner | final dt | residual | rejections | wall | peak RSS |
|---|---|---|---|---|---|---|
| 1 | Block-Jacobi | 1.9e-4 | 0.80 | 9 | 106 s | 243 MB |
| 1 | Block-SGS | 1.9e-4 | 0.67 | – | 148 s | 328 MB |
| 1 | ILU(0) (any ordering: natural/rcm/nd/qmd) | 0.7–1.9e-3 | 2.5–3.2 | 1–2 | 135–188 s | 400 MB |
| 1 | ILU(1) | 2.3e-2 | 0.39 | 0 | 188 s | 458 MB |
| 1 | ILU(2) | 3.9e-2 | 0.41 | 0 | 266 s | 511 MB |
| 2 | Block-Jacobi | 1.4e-2 | 0.063 | 2 | 237 s | 512 MB |
| 2 | ILU(0) | 5.6e-4 | 1.7 | 3 | 216 s | 938 MB |
| 2 | ILU(1) | 5.3e-3 | 0.12 | 1 | – | – |

* At N = 1 ILU(k ≥ 1) removes the dt stall of Block-Jacobi; at N = 2 Block-Jacobi is better:
  the approximate BR1 neighbour blocks are good enough for ILU at N = 1 but not at N = 2.
  ILU(0) (= block ILU(0) for dense DG blocks) is poor at any ordering.
* Memory: the full CSR Jacobian at N = 4 on M1 is ~3.6 GB; ILU(k) at N = 4 would need 2–4× more.
  PETSc ILU is therefore a candidate only for the coarse (N = 1) level of a p-multigrid.
* IP + Gauss at N = 2 collapses dt to 1e-6 with every preconditioner (Block-Jacobi, ILU(0), ILU(1)):
  the IP path is not usable for RANS here.
* E7_M1_ft2 (Block-Jacobi + ft2 + rmax 10) reached residual 3.6e-4 at dt ≈ 0.09 after 6000 s, then
  was killed by the memory limit (leaky binary, no autosave): rerun as F1_M1_bj.

### 10. Memory leak in the analytical Jacobian (fixed, commit e1f634d)
RSS grew by ~12.5 MB per SER step (N = 4, M1), independent of the GMRES iterations; long runs were
killed by the 15 GB limit (A_M1 at 5.3 GB). valgrind: `RightSideGradJacobianToOwnMetrics`
(finding 2) rebuilt the right element's face geometry at every Jacobian evaluation and the
temporaries were never freed. The transform T = G_R G_L⁻¹ is now computed once per face and cached;
residual histories are bit-identical. (A one-off leak of ~10 MB in the face-geometry construction
at start-up remains; harmless.)

### 9. Kink options: results on M1 (N = 4, from A_M1's N = 1 start-up)
* `riemann smoothing = 0.02` (with ft2, rmax 10): **harmful**. dt collapsed to 3e-4 and the
  residual stayed at ~2 (vs 5e-3 for the baseline at the same wall time). The smoothed |·| and
  max add dissipation where vn ≈ 0 and λ ≈ a, which changes the solution (the smoothing is not a
  small perturbation in the boundary layer: δ·ā ≈ 0.02 a is comparable to the wall-normal velocity)
  and the Jacobian conditioning. Keep it off.
* `sa ft2 = .true.`, `sa rmax = 10` (Block-Jacobi, BR1): equal or slightly better than the
  baseline: dt 0.06–0.09 and residual 2e-3 after 4600 s (A_M1 baseline: 5e-3 at 4400 s). Recommended.

### 8. IP for RANS: penalty bug fixed, but IP is unstable with Gauss–Lobatto nodes
* The SA build defines NAVIERSTOKES, so the IP penalty used the reference (laminar) viscosity 1/Re
  for all equations: ~1e3 times too small in the boundary layer. Fixed: total viscosity mu + mu_t
  for the flow equations and the SA diffusivity eta for the turbulence variable (residual, device
  kernel and analytical Jacobian, the latter with frozen viscosities).
* Even with the fix, IP + Gauss–Lobatto diverges on the flat plate, also explicitly (RK+LTS at
  N = 1: turbulence residual 1e4 -> NaN in ~500 iterations), while IP + Gauss nodes is stable
  (same behaviour as BR1). The IP + GL analytical-Jacobian unit test also fails (one diagonal
  entry, 1e-2): IP + GL is not usable; use IP with Gauss nodes.
* At N = 1, IP + Gauss with SER grows dt to 1e-2 (BR1 + GL stalls at dt ~2e-4).

### 7. Block-SGS preconditioner (needs the full Jacobian -> IP)
`preconditioner = "Block-SGS"` in the matrix-free GMRES: symmetric block Gauss–Seidel with the
analytical CSR Jacobian (diagonal blocks LU). The analytical Jacobian has neighbour blocks only for
IP. Memory at N = 4 on M1 (672 elements, 300 dofs/element): ~3.8 GB (CSR with 5 dense blocks per
block row) vs ~2.5 GB for Block-Jacobi.

### 6. Kink removal options (commit 0592029)
`riemann smoothing`, `sa ft2`, `sa rmax` (see REPORT.md Sec. 4); Jacobians verified vs FD.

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
| 0592029 | SA `sa ft2`, `sa rmax`; LxF `riemann smoothing` (kink removal), Jacobians vs FD |
| e70afbf | IP penalty with total viscosity (RANS) |
| 606e440, 1d3dced | Block-SGS preconditioner (matrix-free GMRES), anisotropic restart order; Block-Jacobi fix |
| ca07a91 | `linsolver rel tol` |
| 84f9d6c | `br1 off-diagonal blocks` (approximate BR1 neighbour blocks, for Block-SGS) |
| e1f634d | memory leak in the analytical Jacobian fixed |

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
Results:
* B_M1_pseq: the N = 1 SER stage stalled at dt ~1e-4 (residual ~1); at N = 2 the residual first
  dropped to 0.09 and then drifted up to 5 with dt collapsing to 2e-6 (slow divergence accepted
  step by step); the N = 4 restart failed (restart polorder applies to z too -> added
  `restart polorder j/k`). p-sequencing through N = 2 with BR1 is not useful.
* A_M1, C_R1, D_M2: running.

### E7: kink options and IP/Block-SGS on M1 (from A_M1's N = 1 start-up), 2026-12-05
* E7_M1_smooth: BR1, Block-Jacobi + `riemann smoothing = 0.02`, `sa ft2`, `sa rmax = 10`
* E7_M1_ipG_sgs: IP (SIPG, Gauss nodes), Block-SGS
* E7_M1_ipG_bj: IP (Gauss), Block-Jacobi (to run when memory allows)
* smoke tests (N = 1, 40 SER steps, from B's N = 1 state): see finding 8.

### F/G/H: leak-free runs (2026-12-05 evening), all with ft2 + rmax 10 + SA-neg standard
* F2_M1_sgs: M1, Block-SGS + `br1 off-diagonal blocks` (compare with E7_M1_ft2, Block-Jacobi)
* G_M2_bj: M2 (8 elements across δ99), Block-Jacobi
* H_R1_bj: R1 resolved, Block-Jacobi (queued)
