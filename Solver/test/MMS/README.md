# MMS convergence tests

Method of manufactured solutions for the compressible Navier-Stokes (`NS`) and
multiphase (`MU`) solvers. A smooth periodic solution is imposed with a source term, and
the L2 error at the final time gives the order of convergence under h-refinement.

The user source term is a host routine, so the tests run on CPU builds (gfortran,
single-threaded): with OpenACC, the NS and MU time derivatives that the tests use do not
call it. The scripts are the same as in horses3d, where the other equation sets have
cases too.

## Step by step: using MMS in your development

Follow these steps to run a convergence study from a fresh checkout. The examples use the
NS case; for MU, replace `NS` with `MU`. Step 1 starts at the top of the repository, and
all other commands run from `Solver/test/MMS`.

> **Compile the solver without OpenACC.** The tests check only the CPU code of the NS and
> MU solvers. The source term that imposes the manufactured solution is a host routine of
> the problem file, and with OpenACC the NS and MU time derivatives that the tests use
> don't call it: a run of an OpenACC build has no source term, so its errors and orders
> mean nothing. Build with gfortran, as in step 1. With nvfortran, the solver is always
> compiled with OpenACC (`-acc`).

### Before you begin

You need:

* Linux, because `run.py` builds the problem file as a shared library (`.so`).
* gfortran, to build the solver without OpenACC (see step 1).
* Python 3 with sympy, gmsh and matplotlib.
* Internet access the first time you run `run.py`, which downloads the mesh generator of
  horses3d-meshes.

To install the Python packages, run:

```bash
pip install sympy==1.14.0 gmsh==4.15.2 matplotlib   # the versions that the MMS workflow uses
```

If pip isn't installed, or refuses to install packages for the system Python, as on
Ubuntu 24.04, do one of the following:

* On Ubuntu 24.04 or later, install the system packages with
  `sudo apt install python3-sympy python3-gmsh python3-matplotlib`. These versions are
  older, but they work. The mesh generator needs gmsh 4.10 or later, so on Ubuntu 22.04
  (gmsh 4.8) use a virtual environment instead.
* Install venv with `sudo apt install python3-venv`, create a virtual environment with
  `python3 -m venv ~/mms && . ~/mms/bin/activate`, and then run the `pip` command above.

With pip, gmsh also needs the system libraries that the workflow installs:
`sudo apt install libglu1-mesa libgl1 libxcursor1 libxft2 libxinerama1 libfontconfig1`.

### The scripts and their options

The guide uses three scripts in `Solver/test/MMS`:

* `run.py` runs a case. It generates and compiles the problem file, makes the meshes,
  runs the solver for each polynomial order P and each mesh, and prints the errors and the
  orders of convergence.
* `plot.py` draws the errors of the last runs of a case. With `--history`, it draws instead
  the errors against time of every `<case>/CONTROL/N<N>_P<P>.history.csv`, including those
  left by earlier `--history` runs of other meshes or orders.
* `generate.py` writes the problem file of a case without running it (step 4).

You call `run.py` with the name of a case, `NS` or `MU`, and these options:

| Option | What it does |
|---|---|
| `--P 3 4` | Runs these polynomial orders. By default, it runs the orders of the case in `sweeps.json`: 2 to 5 for NS, 3 to 5 for MU. |
| `--meshes 4 8` | Runs these meshes, given by the number N of elements per side of the N x N x N cube. By default, it runs the meshes of the case in `sweeps.json`: 4, 8 and 16 for NS, 4 and 8 for MU. |
| `--check` | Compares the errors with `<case>/reference.csv`, and fails if one differs by more than a relative 1e-3. |
| `--set "KEY = VALUE"` | Changes a key of the control file for this run. Separate several keys with `;`. |
| `--force` | Runs again the runs that `<case>/errors.csv` already has for the same solver, problem file, control file and build settings. Without it, `run.py` skips them. |
| `--keep` | Keeps the solution files of the runs that it makes, in `<case>/RESULTS`. |
| `--history K` | Also writes the L2 error every K time steps, and at the final time, to `<case>/CONTROL/N<N>_P<P>.history.csv`, to check that the runs reach the asymptotic regime (see step 7). Runs again the runs already in `<case>/errors.csv`. |
| `--write-reference` | Writes `<case>/reference.csv` from the errors of the default sweep. Don't use it in this repository (see step 8). |
| `--merge FILE ...` | Doesn't run the solver: replaces `<case>/errors.csv` with the rows of these files, such as the `errors.csv` of a GitHub run, and reports them. Of each file it takes the rows of its last build, and of a mesh and order in several files, the row of the last file. Give it the `--P`, `--meshes` and `--set` of those runs. |
| `--home DIR` | Uses the HORSES3D `Solver` directory DIR instead of the one in this checkout. |
| `-h`, `--help` | Lists the options and exits. |

For each mesh N and order P, `run.py` writes the control file that it runs and the
solver log to `<case>/CONTROL/`, as `N<N>_P<P>.control` and `N<N>_P<P>.log`, and adds the
errors to `<case>/errors.csv`. `plot.py` and `generate.py` take the name of the case, as
in `python3 plot.py NS`, and `plot.py` also takes `--history`.

`run.py` also reads these environment variables:

| Variable | What it does |
|---|---|
| `COMPILER`, `MODE`, `COMM`, `ENABLE_THREADS`, `PLATFORM`, `EXTRA_FFLAGS` | Build settings of the problem file. Give them the values you built the solver with (see step 1). |
| `HORSES3D_MESHES_DIR` | A local clone of horses3d-meshes, whose mesh generator `run.py` then uses instead of downloading it. |
| `GMSH_PYTHON` | The Python interpreter, with gmsh, that runs the mesh generator, if it isn't the one that runs `run.py`. |

### 1. Build the solver

`run.py` runs the solver executable from `Solver/bin`, so you need to build the solver for
your case first: `ns` for NS, or `mu` for MU. Build it with gfortran and without OpenMP
(`ENABLE_THREADS=NO`), as the MMS workflow does. Only builds without OpenACC call the user
source term in the NS and MU time derivatives that the tests use, so don't use nvfortran:
with it, the solver is always compiled with OpenACC (`-acc`). OpenMP isn't maintained in
this repository: with more than one thread, the multiphase solver gives wrong results (its
errors change with the number of threads).

```bash
cd Solver
./configure      # once per checkout, and again after a pull that changes Makefile.in
make ns COMPILER=gfortran ENABLE_THREADS=NO
```

Build without MPI, the default (`COMM=SEQUENTIAL`). `run.py` starts the solver as a single
process, and the problem file sums the error only over the elements of its own process,
so the suite doesn't support MPI runs.

`make` takes the options below. `run.py` compiles the problem file with the first six,
which it reads from the environment and from `Solver/make.inc`. If you build the solver
with non-default values of these six, give `run.py` the same values.

| Option | Values, default first | Give it to `run.py` too |
|---|---|---|
| `COMPILER` | `gfortran`, `ifort`, `nvfortran` (always OpenACC, which the tests don't cover) | yes |
| `MODE` | `RELEASE`, `DEBUG`, `HPC` | yes |
| `COMM` | `SEQUENTIAL`, `PARALLEL` (MPI, which the suite doesn't support) | yes |
| `ENABLE_THREADS` | `NO`, `YES` (OpenMP, not maintained in this repository) | yes |
| `PLATFORM` | `LINUX`, `MACOSX` (the suite needs Linux) | yes |
| `EXTRA_FFLAGS` | extra compiler flags, none by default | yes |
| `WITH_MKL` | `NO`, `YES` | no |
| `WITH_METIS` | `NO`, `YES` | no |
| `WITH_HDF5` | `NO`, `YES` | no |
| `WITH_PETSC` | `NO`, `YES` | no |

Make doesn't track compiler options, so run `make clean` before you build with other
options. For example, for a debug build:

```bash
make clean
make ns COMPILER=gfortran ENABLE_THREADS=NO MODE=DEBUG
cd test/MMS
MODE=DEBUG python3 run.py NS --P 3 --meshes 4 8
```

To go back to the default build, run `make clean` and the `make` command above again in
`Solver`.

### 2. Choose the manufactured solution

Each case imposes a known solution, called the manufactured solution, through a source
term. `generate.py` substitutes the solution into the equations that the solver
discretizes, and uses what is left over as the source term. The solution is then exact,
so the error of a run measures the error of the scheme.

The default solution makes every term of the equations active from the first time step.
For most changes to the solver, you can keep it. `FLOW` and `cells` in `generate.py`
define it, and it's periodic on the cube $[-1,1]^3$:

$$
\begin{aligned}
\rho &= 1 + 0.2\sin(\pi x)\cos(\pi y)\sin(\pi z)\cos(t) \\
(u, v, w) &= \cos(t)\ \big[(0.3\sin(\pi z),\ 0.3\cos(\pi z),\ 0) + 0.03\mathbf{A} + 0.15\mathbf{B}\big] \\
p &= 1 + 0.1\sin(\pi x)\sin(\pi y)\sin(\pi z)\cos(t)
\end{aligned}
$$

where

$$
\mathbf{A} = \begin{pmatrix}
\sin(\pi x)\cos(\pi y)\cos(\pi z) \\
\cos(\pi x)\sin(\pi y)\cos(\pi z) \\
-2\cos(\pi x)\cos(\pi y)\sin(\pi z)
\end{pmatrix},
\qquad
\mathbf{B} = \begin{pmatrix}
\sin(\pi x)\cos(\pi y)\cos(\pi z) \\
\cos(\pi x)\sin(\pi y)\cos(\pi z) \\
\cos(\pi x)\cos(\pi y)\sin(\pi z)
\end{pmatrix}
$$

$\mathbf{A}$ is divergence-free and makes the vorticity vary. $\mathbf{B}$ is irrotational
and compresses the flow. The shear term $(0.3\sin(\pi z),\ 0.3\cos(\pi z),\ 0)$ keeps
$\lvert\boldsymbol{\omega}\rvert \gt 0$ everywhere,
which keeps the source term of the Spalart-Allmaras case of horses3d smooth.

| Case | Fields | Where in `generate.py` |
|---|---|---|
| `NS` | $\rho$, $(u, v, w)$ and $p$ above | `FLOW`, `cells` |
| `MU` | $c = 0.5\big[1 + 0.8\cos(\pi x)\cos(\pi y)\cos(\pi z)\cos(t)\big]$, between 0.1 and 0.9, with $(u, v, w)$ and $p$ above; the density is the mixture $c\rho_1 + (1 - c)\rho_2$ of the two fluids in the control file | `multiphase` |

To use a different solution, edit these expressions in `generate.py`. The source term,
the initial condition and the error computation all follow from them. A new solution
must meet these conditions:

* It's smooth. The source term contains derivatives of the solution, up to the fourth
  derivative of $c$ in MU. A jump would make the source term infinite, and the order of
  convergence would mean nothing. To model a shock, use a steep but smooth front, as in
  the example below.
* It's periodic with period 2 in $x$, $y$ and $z$, because the meshes are periodic cubes
  $[-1,1]^3$. Build it from $\sin(\pi x)$, $\cos(\pi x)$ and so on.
* It's physically valid: $\rho \gt 0$ and $p \gt 0$ in NS, and $c \in [0, 1]$ in MU (the
  solver clips $c$ to this range).
* It's stable with the time step of the control file. A faster flow might need a smaller
  `dt` (see step 5).
* It keeps every term active. A term that vanishes for your solution isn't tested.

#### Example: add a moving density front

This example replaces the density with a front that moves in x. The front is steep, like a
shock, but smooth. In `generate.py`, replace the first line of `FLOW`:

```python
FLOW = dict(rho=1 + 0.2*sp.sin(pi*x)*sp.cos(pi*y)*sp.sin(pi*z)*sp.cos(t),
```

with these two lines:

```python
delta = 0.3                    # width of the front: smaller is steeper
FLOW = dict(rho=1 + 0.2*sp.tanh(sp.sin(pi*(x - t))/delta),
```

The function $\tanh\big(\sin(\pi(x - t))/\delta\big)$, where $\delta$ is `delta`, is close
to 1 or $-1$. It jumps smoothly wherever $\sin(\pi(x - t))$ changes sign: up at $x = t$
and down at $x = t \pm 1$. The jumps move in $x$ at speed 1, and their width is
proportional to $\delta$. NS takes its density from `FLOW`; MU
computes its own from $c$.

Run the case without `--check`, because the reference errors are for the default
solution. The orders below are for short runs to t = 0.02, 200 steps of 1.0e-4, which
`--set` selects; they weren't measured at the default final time, t = 0.5, by which the
front has moved 25 times as far:

```bash
python3 run.py NS --P 3 --meshes 4 8 16 --set "dt = 1.0e-4; Number of time steps = 200"
```

With $\delta = 0.3$, the order of the total error at P = 3 is 0.6 between meshes 4 and 8,
and 2.4 between meshes 8 and 16. The total is mostly the energy error, though: the
density, which carries the front, converges at only about order 1 between meshes 8 and
16, because mesh 16 only starts to resolve the front. With $\delta = 0.1$, the order of the
total between meshes 8 and 16 is 0.2, so a steeper front needs finer meshes.

Undo the change before you go on, or the `--check` runs of step 6 fail:

```bash
git checkout generate.py
```

### 3. Change the problem file (optional)

All cases use one problem file template, `ProblemFile.f90.in`. On every run,
`generate.py` inserts the solution (`MMS_State`) and the source term (`MMS_Source`) into
the template, and saves the result as `<case>/SETUP/ProblemFile.f90`. To change what the
problem file does, edit the template. If you edit `SETUP/ProblemFile.f90` instead, the
next run overwrites your change.

These routines in the template do the MMS work:

* `UserDefinedInitialCondition` sets the exact solution at t = 0.
* `UserDefinedSourceTermNS` adds the source term.
* `MMS_Errors`, in the module `MMS_ErrorsModule`, integrates the squared error of each
  variable over the mesh, with the quadrature of the nodes.
* `UserDefinedFinalize` computes the L2 error of each variable at the final time with
  `MMS_Errors`, prints it to the log and writes it to `mms_l2_error.dat`, which `run.py`
  reads.
* `UserDefinedPeriodicOperation`, which the solver calls before every time step, writes
  the L2 errors to `mms_history.dat` every K steps when `run.py --history K` sets
  `MMS_HISTORY_EVERY=K`. `run.py` moves them to `CONTROL/N<N>_P<P>.history.csv`.

Keep the arguments of these routines the same as in
`Solver/src/libs/problemfile/ProblemFile.f90`, the solver's own problem file.

#### Example: print the largest nodal error

To print the largest nodal error of each variable as well, edit `MMS_Errors` in
`ProblemFile.f90.in`. Change the line marked `! changed`, and add the three lines marked
`! new`:

```fortran
      real(kind=RP) :: Qex(NCONS), wq, emax(NCONS)                       ! changed
      ...
      sq   = 0.0_RP
      emax = 0.0_RP                                                      ! new
      ...
            sq  = sq + wq * (Qex - e % storage % Q(:,i,j,k))**2
            emax = max(emax, abs(Qex - e % storage % Q(:,i,j,k)))        ! new
         end do ; end do ; end do
         end associate
      end do
      print *, "MMS max error vars : ", emax                             ! new
```

Then run a case and open its log, `NS/CONTROL/N4_P3.log`:

```bash
python3 run.py NS --P 3 --meshes 4
```

The log has a line that starts with `MMS max error vars :`, followed by the largest error
of each variable at the final time (with `--history K`, also every K steps). This change
doesn't alter the L2 errors. To undo it, run `git checkout ProblemFile.f90.in`.

### 4. Generate the problem file (optional)

`run.py` generates and compiles the problem file on every run, so you don't need to do it
yourself. To read the Fortran code that `generate.py` writes, for example to check the
source term of a new solution before you run it, run `generate.py` with the name of a
case (`NS` or `MU`):

```bash
python3 generate.py NS          # writes NS/SETUP/ProblemFile.f90
```

### 5. Set up the run

The control file of each case, `<case>/control_template.control`, sets everything else:
the physical parameters, the scheme, `dt` and the number of time steps. `run.py` fills in
the mesh, the solution file and the polynomial order, which appear in the file as
`{MESH_FILE}`, `{SOLUTION_FILE}` and `{P}`.

Use a fixed time step: `run.py` stops at once if the control file has no `dt`. If you add
`cfl`, for example with `--set`, HORSES3D uses it instead of `dt` and the runs fail: NS
stops at start-up unless `dcfl` is also set, and with both the runs stop at another time,
which `run.py` reports as a failure.

To change a case permanently, edit its control file, and then update its reference (see
step 8). For example, `NS/control_template.control` contains these lines:

```
                         Reynolds number = 10.0
                    Discretization nodes = Gauss-Lobatto
                          Riemann solver = Matrix dissipation
                 Inviscid discretization = Split-form
                                      dt = 4.0e-4
                    Number of time steps = 1250
```

To change keys for one run only, use `--set`:

```bash
python3 run.py NS --P 3 --meshes 4 --set "Reynolds number = 100"
python3 run.py NS --P 3 --meshes 4 --set "dt = 2.0e-4; Number of time steps = 2500"
```

The first command changes the error: the L2 error is 1.9099e-03 instead of 1.7010e-03. The
second halves the time step and keeps the final time. Its error changes by less than 1e-9
relative, which shows that the time-integration error is negligible.

If you set a key that isn't in the control file, `run.py` adds it and prints a warning,
because HORSES3D ignores keys that it doesn't read. Check the spelling of the key,
including any units in its name, such as `interface width (m)` in MU.

### 6. Run the case

`run.py` runs the case for each polynomial order that you give with `--P`, on each mesh of
N x N x N elements that you give with `--meshes`. It prints the L2 error of each run, and
then a table of errors and orders of convergence. If you leave out `--P` and `--meshes`,
`run.py` runs the default sweep in `sweeps.json`: P = 2 to 5 on meshes 4, 8 and 16 for NS,
and P = 3 to 5 on meshes 4 and 8 for MU (see Results). On one thread of a 2.3 GHz Xeon,
the NS sweep takes about 3.7 hours, 1.5 of them for mesh 16 at P = 5, and the MU sweep
about 1.6 hours.

`run.py` skips the runs that it has already done with the same solver, problem file,
control file and build settings. To run them again, use `--force`. `--keep` keeps the
solution files only of the runs that `run.py` makes, so combine it with `--force` for
runs already done. Only one `run.py` at a time can work on a case.

These are the most common commands:

```bash
python3 run.py NS --P 3 4 --meshes 4 8              # a short run
python3 run.py NS --P 3 4 --meshes 4 8 --check      # the same, compared with NS/reference.csv
python3 run.py NS --check                           # default sweep, compared with NS/reference.csv
python3 run.py NS --P 3 --meshes 4 8 --force        # run again the runs already in NS/errors.csv
python3 run.py NS --P 3 --meshes 4 --keep --force   # run again, keeping the solution files in NS/RESULTS
python3 run.py MU --P 3 4 --meshes 4 8 --check      # the MU case (build horses3d.mu first)
python3 plot.py NS                                  # draw NS/convergence.png
python3 run.py NS --P 3 --meshes 4 8 --history 25   # also write the error every 25 steps
python3 plot.py NS --history                        # draw it in NS/history.png
python3 run.py --help                               # list every option
```

To run the cases on GitHub instead, use the workflow `mms.yml` (see Checking a change and
Run on GitHub). The commands below need the GitHub CLI, logged in with `gh auth login`, and
your branch pushed. Running a workflow needs write access to the repository. Without it,
run the cases locally (see Checking a change), or use your fork: enable Actions there,
add `mms.yml` to the fork's default branch, since `gh workflow run` finds a workflow in
the fork only once it is there, push your branch, and add `-R <your-user>/horses3d-gpu`
to the commands.

```bash
gh workflow run mms.yml --ref <your-branch>                                       # default sweeps of NS and MU, compared with the references
gh workflow run mms.yml --ref <your-branch> -f case=NS                            # NS only
gh workflow run mms.yml --ref <your-branch> -f case=NS -f P="3 4" -f meshes="4 8" # fewer runs
gh workflow run mms.yml --ref <your-branch> -f case=NS -f set="Reynolds number = 100"
```

The workflow takes these inputs, each given as `-f NAME=VALUE`:

| Input | Values | Default |
|---|---|---|
| `case` | `all`, `NS` or `MU` | `all` |
| `P` | polynomial orders, such as `"3 4"`, instead of those of the default sweep of each case | those of the case in `sweeps.json` |
| `meshes` | elements per side, such as `"4 8"`, instead of those of the default sweep of each case | those of the case in `sweeps.json` |
| `set` | control-file changes for every selected case, as with `--set` | none |
| `check` | `true` or `false`: compare the errors with the reference | `true` |

### 7. Read the results

After the runs, `run.py` prints a table for the case. For each P, the table lists every
mesh with:

* its number of degrees of freedom (NDOF)
* its total L2 error
* the order of convergence against the previous mesh, for the total error, for the
  variable with the lowest order (named in parentheses) and for each variable

Compare the orders between the two finest meshes with those in Results. With
`--check`, the last lines show how many runs `run.py` compared with the reference,
followed by `PASS` or `FAILED`.

For example, on a fresh checkout, `python3 run.py NS --P 3 4 --meshes 4 8 --check` prints
the following; the run times in brackets depend on the machine. Before the first run on
each new mesh, the mesh generator also prints a line that starts with `Mesh with`. If you
ran the short run first, the first four lines say instead that the runs were skipped.

```
NS N=4 P=3: L2 = 1.7010e-03 (30 s)
NS N=8 P=3: L2 = 1.7276e-04 (255 s)
NS N=4 P=4: L2 = 3.0292e-04 (51 s)
NS N=8 P=4: L2 = 8.8547e-06 (453 s)

MMS NS: dt = 0.0004, t_final = 0.5

| P | N | NDOF | L2 total | order total | lowest order | order rho | order rhou | order rhov | order rhow | order rhoe |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 4 | 4096 | 1.7010e-03 |  |  |  |  |  |  |  |
| 3 | 8 | 32768 | 1.7276e-04 | 3.30 | 2.89 (rhou) | 3.20 | 2.89 | 3.44 | 3.77 | 3.39 |
| 4 | 4 | 8000 | 3.0292e-04 |  |  |  |  |  |  |  |
| 4 | 8 | 64000 | 8.8547e-06 | 5.10 | 4.66 (rhov) | 4.90 | 5.38 | 4.66 | 5.62 | 5.17 |

Compared 4 of 4 runs with reference.csv, relative tolerance 0.001
PASS
```

`run.py` also writes these files:

* `NS/errors.csv`: the results of every run
* `NS/CONTROL/`: the control file and the log of each run

`python3 plot.py NS` draws the results of the last runs in `NS/convergence.png`.

#### Check that the runs are asymptotic

The initial condition is exact, so the error starts at zero. During an initial
transient it grows, as the truncation error of the scheme accumulates, until the
dissipation of the scheme balances it; after that it follows the time dependence of the
solution. Only past this transient do the orders measure the convergence of the scheme
rather than how fast the truncation error builds up. The NS runs end at t = 0.5, past
the transient at P = 3 and 5 between meshes 8 and 16, and close to its end at P = 2 and 4
and between meshes 4 and 8. The MU runs end at t = 0.05, still inside it (see Results).
After a change to the solution, the control file or the scheme, check where the
transient ends:

```bash
python3 run.py NS --P 3 4 --meshes 4 8 --history 25
python3 plot.py NS --history
```

For each P, `NS/history.png` shows the L2 error against time on each mesh (top) and the
order between consecutive meshes against time (bottom). The transient is over when the
errors stop growing and the orders settle. In this example, the errors on mesh 8 grow
until about t = 0.4, and change by at most 3% after it. On mesh 4 at P = 4 the error
still grows at t = 0.5, so the order between meshes 4 and 8 is still rising there (see
Results). If the errors on the
finer meshes still grow at the final time, run longer by raising
`Number of time steps`.

### 8. Update the reference

`<case>/reference.csv` contains the errors of the default sweep of horses3d for the
committed case, so the check also compares this solver with horses3d. If a deliberate
change to the solution, the problem file or the control file changes the errors of a
case, `--check` fails until the reference changes too.

To update the reference, do the following:

1. Make the same change in horses3d, where the scripts and the NS and MU cases are the
   same files.
2. Write the new reference there, as its README describes.
3. Copy `NS/reference.csv` or `MU/reference.csv` from horses3d to this repository. For
   now MU is an exception: see Maintaining the suite.

Don't write the reference with `--write-reference` in this repository: the check would
then compare this solver with itself instead of with horses3d.

## Checking a change

Run the default sweep of each case that the change can affect, compared with its
reference:

```bash
python3 run.py NS --check     # about 3.7 hours on one thread
python3 run.py MU --check     # about 1.6 hours on one thread
```

`run.py` fails if a run fails or if an error differs from `<case>/reference.csv` by more
than a relative 1e-3. The references are those of horses3d, so this also compares the two
solvers. If a change to a case is intended, check that its orders are still those of the
Results section, and update its reference (see step 8). The workflow `mms.yml` runs the
same sweeps on GitHub (see Run on GitHub).

## Run on GitHub

The workflow `mms.yml` (MMS convergence) runs the default sweeps of NS, MU or both on
GitHub, the same runs as `run.py <case> --check`. Optionally, give the polynomial orders
and the meshes, which replace those of the default sweeps, and changes to the control
file (e.g. `Reynolds number = 100; Riemann solver = Roe` for NS; MU has no Roe solver).
Step 6 lists its inputs.

GitHub shows the Run workflow button (Actions > MMS convergence > Run workflow) only for
workflows on the default branch, `main`. On any other branch, such as `develop`, use the
GitHub CLI:

```
gh workflow run mms.yml --ref <branch> -f case=NS -f P="2 3 4" -f meshes="4 8 16" -f set="Reynolds number = 100"
```

Each run, one order on one mesh, has its own job, so every run has the 6-hour limit of a
GitHub job to itself. The jobs run in parallel, as many at a time as GitHub allows the
repository; for each case, the largest mesh and the highest order are listed first. The
longest is NS on mesh 16 at P = 5, about 1.5 hours on one thread of the Xeon of step 6.
A final Report job for each case merges its runs, writes the table of errors
and orders and the result of the comparison to the job summary, fails if a run has no
result or, with `check`, if the comparison fails, and uploads `errors.csv`,
`convergence.png` and the control files, logs and problem files of the runs. Before you
add a run that is longer than the longest default run, for instance on a finer mesh,
check that it fits in the 6-hour limit of a job.

Limitations:

* The workflow builds without OpenMP, so each job runs on one thread.
* It hasn't run yet in this form, one workflow for both cases with one job per run: only
  an earlier version of `mms.yml` has run in the repository, which is what lets
  `gh workflow run` find it on other branches. If it fails, run the cases locally,
  which is the reference procedure (see Checking a change).

## Run locally

The step-by-step guide above shows how to install the Python packages, build the solver
and run the cases; steps 5 and 6 cover the control file, `--set`, skipped runs and
`--force`. In more detail, `run.py` generates `<case>/SETUP/ProblemFile.f90`, builds it
with the HORSES3D build settings (`COMPILER`, `ENABLE_THREADS`, ... from the environment
and `Solver/make.inc`), and runs every mesh and P with `<case>/control_template.control`,
filling in the mesh, the solution file and the order. Results go to `<case>/errors.csv`.
`run.py` exits with an error if a run fails and, with `--check`, if an error differs by
more than a relative 1e-3 from the row of the same mesh and P in `<case>/reference.csv`,
or if a run of the default sweep has no row there. Runs with `--set`, and meshes or
orders outside the default sweep, are not compared; the last lines of the output say how
many runs were.

The meshes are periodic cubes $[-1,1]^3$ with $N^3$ elements, made by the cartesian-box
generator of [horses3d-meshes](https://github.com/horses-framework/horses3d-meshes)
(Gmsh Python API). `run.py` downloads the script at a fixed commit into `MESH/`, or uses
`$HORSES3D_MESHES_DIR/cartesian-box/` if that variable points to a clone, and runs it
with `$GMSH_PYTHON` if set. The meshes are kept in `MESH/` and reused: after changing the
generator, delete `MESH/` and run with `--force`, since the skipped pairs do not depend on
the meshes. No mesh files are kept in this repository.

## Files

* `generate.py`: manufactured solutions and equations of each case. The solutions are at
  full amplitude from t = 0, with a variable density (concentration in MU) and a velocity
  that is neither divergence-free nor irrotational, so that the terms of the equations
  are active from the first step. The source term is the residual of the solution,
  emitted without symbolic simplification. The physical parameters are read from the
  solver at run time, except the Sutherland constants of NS, which must keep their
  defaults (see Assumptions).
* `ProblemFile.f90.in`: problem file template. It sets the initial condition, adds the
  source term and writes `mms_l2_error.dat` with the total and per-variable L2 errors,
  normalised by the mesh volume (integral of 1), and with `run.py --history K` the same
  errors every K time steps to `mms_history.dat`.
* `<case>/control_template.control`: control file of each case.
* `sweeps.json`: default orders and meshes of each case, used by `run.py` and by the
  workflow. It also has those of the cases that only horses3d has, so that the file is
  the same in both repositories.
* `.github/workflows/mms.yml`: the workflow that runs the cases on GitHub (see Run on
  GitHub).
* `<case>/reference.csv`: written by `run.py --write-reference` from local runs of
  horses3d (gfortran, RELEASE, without OpenMP). `NS/reference.csv` is the same file as in
  horses3d. `MU/reference.csv` comes from horses3d before horses3d#429 (691afd671; see
  Maintaining the suite). The runs of this repository match them to about 1e-10
  (relative), far inside the tolerance of the check.

## Results

Orders of convergence of the default sweeps at their final times, gfortran, the same as
in horses3d (for MU, horses3d before horses3d#429: see Maintaining the suite). Each cell
gives the order of the total error between the two meshes and, in brackets, the lowest
order of any single variable. The table that `run.py` prints gives the order of every
variable.

| P | NS, meshes 4 to 8 | NS, meshes 8 to 16 | MU, meshes 4 to 8 |
|---|---|---|---|
| 2 | 2.50 (2.34) | 2.91 (2.75) | |
| 3 | 3.30 (2.89) | 3.30 (3.14) | 3.11 (3.09) |
| 4 | 5.10 (4.66) | 5.51 (5.32) | 4.24 (2.59) |
| 5 | 5.41 (4.71) | 5.17 (5.13) | 5.48 (5.00) |

* NS runs to t = 0.5 (1250 steps of 4e-4), and MU to t = 0.05 (4000 steps of 1.25e-5),
  whose explicit time step is limited by Cahn-Hilliard. Doubling the NS time step changes
  the errors on mesh 16 at P = 2 to 4 by at most 1.3e-7 (relative), so the errors are
  those of the spatial discretization.
* NS between meshes 8 and 16, at P = 3 and 5: the orders have settled. They change by
  at most 0.01 between t = 0.4 and 0.5.
* NS at P = 2 and 4, and between meshes 4 and 8: the orders haven't fully settled at
  t = 0.5. Between t = 0.4 and 0.5, the orders of the total error still change by up to
  0.07 between meshes 8 and 16 and by up to 0.12 between meshes 4 and 8, and the lowest
  order at P = 4 between meshes 4 and 8 (4.66) by 0.19. At P = 4, the error on mesh 4
  still grows at t = 0.5. Read these orders as close to, but not yet, their asymptotic
  values.
* MU isn't in the asymptotic regime at t = 0.05. Between t = 0.04 and 0.05, the order of
  its total error changes by -0.14, -0.07 and -0.06 at P = 3, 4 and 5. In longer runs,
  the error of c on mesh 4 keeps growing up to t = 0.25: from t = 0.05 to 0.25 it grows
  4.2 times at P = 3, almost linearly, and 2.8 and 3.2 times at P = 4 and 5. The MU sweep
  checks that the multiphase solver gives the same errors as horses3d: its orders aren't
  convergence rates.
* In MU the total is mostly the pressure error (92 to 96% of the squared total), so the
  order of the total is that of the pressure. c converges slowest at P = 4 (2.59).
* MU runs only on meshes 4 and 8. Its time-step limit scales like $h^4$, so mesh 16
  needs a much smaller step: at P = 5, 2e-5 diverges within 20 steps, and with 1e-5,
  below the step of the sweep, the error grows 160-fold between steps 40 and 60. With
  one step small enough for mesh 16, the MU sweep would take more than a day on one
  thread.
* NS runs at Re = 10, so that the viscous terms are about a fifth of the momentum source.
  The two MU fluids have different densities, viscosities and sound speeds, so that the
  mixture laws, which weight each property by the concentration, are exercised.
* Not tested: Riemann solvers other than matrix dissipation in NS and the exact one in
  MU; two-point fluxes other than Chandrasekar; BR2 and IP; gradient variables other than
  the state; Gauss nodes; time integrators other than RK3; non-periodic boundary
  conditions; meshes other than uniform Cartesian ones (all elements are equal cubes
  with the same orientation, so the metric terms are constant and diagonal),
  non-conforming meshes, and orders that differ between elements or directions (mortars,
  p-adaptation); LES, SVV and shock capturing; the clipping of c in MU (c stays in
  [0.1, 0.9]); gravity; MPI; OpenMP; the OpenACC paths of this repository.

## Assumptions

* NS uses the default Sutherland constants, so do not set `sutherland temperature` or
  `sutherland reference temperature`. Gravity is not included.
* The NS time step is stable up to P = 5 on mesh 16, the finest pair of the default
  sweep, where twice the step is still stable. Higher orders or finer meshes may need a
  smaller `dt`, with more steps to keep the final time.
* The MU time step is stable up to P = 5 on mesh 8, both in this repository and in
  horses3d after horses3d#429. The explicit step of MU is limited by Cahn-Hilliard: the
  limit scales like $h^4$, falls steeply with P and grows with the chemical
  characteristic time.
* The MU sweep starts at P = 3: at P = 2 the truncation error of the MU momentum does
  not converge.
* The error sums are rank-local, so run without MPI.
* Build without OpenMP (`ENABLE_THREADS=NO`). OpenMP isn't maintained in this
  repository, and with more than one thread the MU errors change with the number of
  threads.

## Maintaining the suite

`generate.py`, `run.py`, `plot.py`, `ProblemFile.f90.in`, `sweeps.json`, `.gitignore` and
the NS and MU control files are the same files as in horses3d, whose README explains how
the suite works, how to change or add a case and what to watch for. Change them in both
repositories, regenerate the references in horses3d and copy them here. Only this README,
`doc/pages/user_manual/s-verification.md`, the workflow `mms.yml` (cases, thread and
library settings, and one job per mesh and order of each case, where horses3d has one per
case and order) and, for now, `MU/reference.csv` differ.

For now, the MU reference is that of horses3d before
[horses3d#429](https://github.com/horses-framework/horses3d/pull/429), although the MU
control file is the same. That pull request moved the BR1 interface penalty of the
Cahn-Hilliard equation from c to the chemical potential, which changes the MU errors and
lowers the stable time step: on mesh 8 at P = 5, 2.5e-5 is stable and 5e-5 diverges,
against 1e-4 and 1.6e-4 before it. The multiphase solver of this repository doesn't have
that change yet, so its runs match the errors of horses3d before it. The MU time step,
1.25e-5, is stable in both. When the change is ported, copy `MU/reference.csv` from
horses3d.

NS calls the user source term in `TimeDerivative_ComputeQDot` and MU in
`ComputeNSTimeDerivative` only in CPU builds (under `#ifndef _OPENACC`); the NS routines
of p-adaptation and tau estimation (`TimeDerivative_ComputeQDotHO` and
`TimeDerivative_ComputeQDotIsolated`) call it in every build, as before. Unlike horses3d,
MU here uses the exact Riemann solver when the control file does not name one.
