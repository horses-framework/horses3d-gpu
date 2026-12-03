# Spalart-Allmaras flat plate: wall-resolved vs. wall-modeled

Validation of the wall model of the Spalart-Allmaras (RANS) solver on the 2D zero-pressure-gradient
flat plate (NASA Turbulence Modeling Resource; Lodares et al., J. Comput. Phys. 455 (2022) 110998,
Sec. 7.3). It is not run in CI.

The same flow is computed twice:

| Case       | Mesh                                   | Near-wall resolution                                      |
| ---------- | -------------------------------------- | --------------------------------------------------------- |
| `resolved` | 34 x 24 elements, `FlatPlateResolved`  | y+ ~ 1 at the first LGL node above the wall (N = 4)       |
| `modeled`  | 34 x 14 elements, `FlatPlateModeled`   | wall model; matching point (top of the first cell) at y+ ~ 100 around x = 1 |

Flow conditions as in the paper: M = 0.2, Re = 5e6 per unit length, T_ref = 300 K (540 R),
nu_tilde = 3 nu at the inflow, Pirozzoli split form with the Lax-Friedrichs flux, BR1, steady state
with FAS multigrid and local time stepping. In the `modeled` case the plate is a `WallModel`
boundary (slip for the inviscid flux and the gradients, wall shear stress from the Reichardt wall
model, `wall function = standard`); a `NoSlipWall` would impose no-slip on the unresolved
near-wall layer and underpredict the wall shear stress.

Each case runs in two stages: the boundary layer is developed with N = 1 (`<case>_N1.control`), and
the solution is then restarted with N = 4 in x and y (N = 1 in the span, `<case>_N4.control`,
`restart polorder = 1`).

## Running

Requirements: an MPI build of `horses3d.nssa`, a clone of
[horses3d-meshes](https://github.com/horses-framework/horses3d-meshes) (mesh generator in
`flat-plate/`), and Python 3 with numpy and matplotlib for the plots.

```bash
export HORSES3D_MESHES_DIR=/path/to/horses3d-meshes
export MAKE_OPTS="MODE=RELEASE COMPILER=gfortran COMM=PARALLEL WITH_METIS=YES"   # as for the solver
./run_validation.sh 32          # number of MPI ranks
```

Other options (environment variables): `MPIRUN` (launcher, default `mpiexec -n NP`), `CASES`
(default `"resolved modeled"`), `STAGES` (default `"1 4"`; `STAGES=4` restarts from an existing
`RESULTS/<case>_N1.hsol`), `PYTHON`.

Each stage runs 20000 iterations (`Number of time steps` in the control files); check the residuals
and the drag in `RESULTS/<case>_N<N>.log` and adjust if needed. The solution of each stage is
`RESULTS/<case>_N<N>.hsol`.

## Output

- `RESULTS/<case>_N<N>/cf_*.dat`: x, cf from the velocity gradient, cf of the wall model
  (2 rho u_tau^2) on the plate.
- `RESULTS/<case>_N<N>/prof_*.dat`: x, y, u, rho, nu_tilde/nu_inf, mu_t/mu_inf at the nodes with
  0.9 < x < 1.05.
- `postprocess.py [N]` writes `RESULTS/flatplate_validation.png` (cf along the plate, law of the wall
  and mu_t at x = 0.97008) and prints cf and the y+ of the first LGL node above the wall.

For the wall-modeled case, the cf to compare is the one of the wall model; the cf from the velocity
gradient on the coarse mesh is also plotted, to show that it is not resolved. The surface monitors
(e.g. `drag`) use the wall shear stress of the wall model on wall-model boundaries.
