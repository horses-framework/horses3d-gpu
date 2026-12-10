title: Verification with manufactured solutions
---

[TOC]

# MMS convergence tests

`Solver/test/MMS` is a convergence study by the method of manufactured solutions (MMS)
for the compressible Navier-Stokes (`NS`, `horses3d.ns`) and multiphase (`MU`,
`horses3d.mu`) solvers. For each case, a smooth periodic solution is imposed with a
source term in the problem file, the solver runs on periodic cube meshes of N x N x N
elements, and the L2 error at the final time gives the order of convergence under mesh
refinement. The source term is a host routine of the problem file, so the tests run on
CPU builds (gfortran, single-threaded): with OpenACC, the time derivatives that the tests
use do not call it. The same suite, with more equation sets, is in horses3d.

By default NS runs P = 2 to 5 on meshes with N = 4, 8 and 16, to t = 0.5, and MU P = 3
to 5 on meshes with N = 4 and 8, to t = 0.05. Their errors are compared with the
reference errors of horses3d (for MU, those of before horses3d#429, until this
repository has that change of the multiphase solver). Run it to check that a change to
the code keeps the errors and the orders of convergence of these cases.

## Running on GitHub

The workflow *MMS convergence* (`mms.yml`) runs by hand. GitHub shows its Run workflow
button (Actions > MMS convergence > Run workflow) only for workflows on the default
branch, `main`. On another branch, such as `develop`, use the GitHub CLI:

```bash
gh workflow run mms.yml --ref <branch>               # NS and MU
gh workflow run mms.yml --ref <branch> -f case=NS    # NS only
```

By default it runs the default sweep of each selected case, the same runs as `run.py`
without `--P` and `--meshes`. Its inputs are the case (`NS`, `MU` or `all`), the
polynomial orders and the meshes (which replace those of the default sweeps), changes to
the control file (e.g. `Reynolds number = 100`) and whether to compare with the reference
errors, which is the default. Each run, one order on one mesh, has its own job, and so
the whole 6-hour limit of a GitHub job. A final job per case writes the errors, the
orders of convergence between consecutive meshes and the result of the comparison to its
summary, and uploads the errors, a convergence plot and the control files and logs of
the runs. The workflow builds without OpenMP, and it hasn't run yet in this form: if it
fails, run the cases locally.

## Running locally

Build the solver of each case with gfortran and without OpenMP, in `Solver`:
`./configure && make ns COMPILER=gfortran ENABLE_THREADS=NO` for NS and
`make mu COMPILER=gfortran ENABLE_THREADS=NO` for MU. Then, in `Solver/test/MMS`:

```bash
pip install sympy==1.14.0 gmsh==4.15.2 matplotlib   # the versions of the workflow
python3 run.py NS --check                           # default sweep, compared with NS/reference.csv (about 3.7 h)
python3 run.py MU --check                           # the same for MU (about 1.6 h)
python3 run.py NS --P 3 4 --meshes 4 8              # a short run
python3 plot.py NS                                  # NS/convergence.png
```

Where pip refuses to install packages for the system Python (e.g. Ubuntu 24.04), install
venv with `sudo apt install python3-venv`, create a virtual environment with
`python3 -m venv ~/mms && . ~/mms/bin/activate`, and run the `pip` command again. The
README lists the system libraries that gmsh needs.

`run.py` generates and builds the problem file of the case, makes the meshes with Gmsh,
runs the solver for every mesh and order with the control file of the case and prints
the errors and orders. It needs Linux, since the problem file is built as a shared
library.

## Reading the results

* The comparison fails if an error differs by more than a relative 1e-3 from the
  reference error of the same mesh and order, or if a run of the default sweep has no
  reference error. A run that diverges, stops early or writes no errors fails too.
* NS: between meshes 8 and 16, the orders of the total error at t = 0.5 are 2.91, 3.30,
  5.51 and 5.17 for P = 2 to 5. Those at P = 3 and 5 have settled; those at P = 2 and 4
  still change slightly with the final time.
* MU: between meshes 4 and 8, the orders of the total error at t = 0.05 are 3.11, 4.24
  and 5.48 for P = 3 to 5, but the runs haven't reached the asymptotic regime: the MU
  sweep checks that the solver gives the errors of horses3d, not its convergence rates.
  It stops at mesh 8, because the Cahn-Hilliard limit of the time step would make mesh 16
  take more than a day.
* OpenMP isn't maintained in this repository: with more than one thread, the MU errors
  change with the number of threads. Build without it, as above.
* The reference errors come from horses3d (for MU, for now, from before horses3d#429).
  After a change that alters the errors on purpose, change the case in both repositories
  and regenerate the reference there.

The [README](https://github.com/horses-framework/horses3d-gpu/blob/main/Solver/test/MMS/README.md)
of `Solver/test/MMS` gives the orders of each case, the assumptions and what the cases do
not test.
