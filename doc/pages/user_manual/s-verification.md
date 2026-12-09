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

By default NS runs P = 2 to 5 on meshes with N = 4, 8 and 16, and MU P = 3 to 5 on meshes
with N = 4 and 8. Their errors are compared with the reference errors of horses3d (for MU,
those of before horses3d#429, until this repository has that change of the multiphase
solver). Run it to check that a change to the code keeps the errors and the orders of
convergence of these cases.

## Running on GitHub

Each case has a workflow that runs by hand: Actions > MMS NS (or MMS MU) > Run workflow,
a button that GitHub shows only for workflows on the default branch. On another branch,
once the workflow has run in the repository, use the GitHub CLI:

```bash
gh workflow run mms_NS.yml --ref <branch>
gh workflow run mms_MU.yml --ref <branch>
```

By default a workflow runs the default sweep of its case, the same runs as `run.py`
without `--P` and `--meshes`. Its inputs are the polynomial orders and the meshes (which
replace those of the default sweep), changes to the control file (e.g.
`Reynolds number = 100`) and whether to compare with the reference errors, which is the
default. Each run, one order on one mesh, has its own job, and so the whole 6-hour limit
of a GitHub job. A final job writes the errors, the orders of convergence between
consecutive meshes and the result of the comparison to its summary, and uploads the
errors, a convergence plot and the control files and logs of the runs.

## Running locally

Build the solver of the case, e.g. `./configure && make ns COMPILER=gfortran
ENABLE_THREADS=NO` in `Solver`, and then, in `Solver/test/MMS`:

```bash
pip install sympy==1.14.0 gmsh==4.15.2 matplotlib   # the versions of the workflow
python3 run.py NS --check                           # default sweep, compared with NS/reference.csv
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
* The orders are those of short runs between two meshes, not asymptotic rates. Between
  meshes 8 and 16 the order of the total error is between P and P + 1 (3.96 in MU at
  P = 4), and every variable converges at order P - 0.1 or higher, except some in MU.
* The reference errors come from horses3d (for MU, for now, from before horses3d#429).
  After a change that alters the errors on purpose, change the case in both repositories
  and regenerate the reference there.

The [README](https://github.com/horses-framework/horses3d-gpu/blob/main/Solver/test/MMS/README.md)
of `Solver/test/MMS` gives the orders of each case, the assumptions and what the cases do
not test.
