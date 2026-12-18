title: Monitors
---

[TOC]

The monitors are specified individually as blocks in the control file.
The only general keyword that can be specified is explained in the table below:

| Keyword                 | Description                                                                                   | Default value |
|-------------------------|-----------------------------------------------------------------------------------------------|---------------|
| monitors flush interval | *INTEGER*: Iteration interval to flush the monitor information to the monitor files.          | 100           |


## Residual Monitors

## Statistics Monitor 

```markdown
#define statistics
   initial time      = 1.d0
   initial iteration = 10
   sampling interval = 10
   dump interval     = 20
   @start
#end
```

By default, the statistic monitor will average following variables:

<div class="multicol">
    <div style="float: left; width: 33.33%;">
        <ul>
            <li>u</li>
            <li>v</li>
            <li>w</li>
        </ul>
    </div>
    <div style="float: left; width: 33.33%;">
        <ul>
            <li>uu</li>
            <li>vv</li>
            <li>ww</li>
        </ul>
    </div>
    <div style="float: left; width: 33.33%;">
        <ul>
            <li>uv</li>
            <li>uw</li>
            <li>vw</li>
        </ul>
    </div>
    <div style="clear: both;"></div>
</div>



The `averaging` keyword (optional) selects which second-order moments are accumulated:

```markdown
#define statistics
   initial time      = 1.d0
   dump interval     = 20
   averaging         = Reynolds, Favre
#end
```

| Value               | Accumulated moments                                                                                          |
|---------------------|--------------------------------------------------------------------------------------------------------------|
| `Reynolds` (default)| uu, vv, ww, uv, uw, vw (Reynolds averages)                                                                    |
| `Favre`             | \((\rho u)^2/\rho\), \((\rho v)^2/\rho\), \((\rho w)^2/\rho\), \((\rho u)(\rho v)/\rho\), \((\rho u)(\rho w)/\rho\), \((\rho v)(\rho w)/\rho\) (density-weighted) |
| `Reynolds, Favre`   | Both sets                                                                                                     |
| `sgs` (added to the above) | LES only: \(k_{sgs}\), \(\rho\,k_{sgs}\) and \(\mu_{sgs}\), the modelled (subgrid-scale) kinetic energy and eddy viscosity |

The mean conservative variables are always stored. From the Favre moments, horses2plt computes the Favre stresses \(\overline{\rho u_i'' u_j''} = \overline{(\rho u_i)(\rho u_j)/\rho} - \overline{\rho u_i}\,\overline{\rho u_j}/\overline{\rho}\), exported as `Fxx`, `Fyy`, `Fzz`, `Fxy`, `Fxz`, `Fyz` (see [Statistics Files](#statistics-files-statshsol)). The keyword is case-insensitive; an unrecognized value falls back to `Reynolds`.

With an LES model, adding `sgs` (e.g. `averaging = Reynolds, Favre, sgs`) also averages the modelled kinetic energy of the subgrid scales, used by horses2plt to compute the TKE ratio, a quality indicator of the LES (see [Statistics Files](s-postprocessing.html#statistics-files-statshsol)). It is estimated from the eddy viscosity of the model, \(\nu_{sgs} = L_s\,u_s\), as \(k_{sgs} = (\nu_{sgs}/L_s)^2 = \left(\mu_{sgs}/(\rho L_s)\right)^2\), with the length scale \(L_s\) of each model and its constant (`LES model intensity`): \(L_s = C\Delta\) for Smagorinsky (limited by the wall model, if any) and WALE, and \(L_s = \sqrt{C}\,\Delta\) for Vreman, with \(\Delta\) the filter width of the element. The average of \(k_{sgs}\) itself is taken, not \(k_{sgs}\) of the mean eddy viscosity. Without an LES model the solver warns and these averages are zero.

A keyword preceded by @ is used in real-time to signalize the solver what it must do with the statistics computation:

<div class="multicol">
    <ul>
        <li>@start</li>
        <li>@pause</li>
        <li>@stop</li>
        <li>@reset</li>
        <li>@dump</li>
    </ul>
</div>

After reading the keyword, the solver performs the desired action and marks it with a star, e.g. @start*.

@note 
Real-time keywords may not work in parallel MPI computations. It depends on how the system is configured.
@endnote

## Probes

```markdown
#define probe 1
   name     = SomeName
   variable = SomeVariable
   position = [0.d0, 0.d0, 0.d0]
#end
```

| Keyword   | Description                                                 | Default value       |
|-----------|-------------------------------------------------------------|---------------------|
| name      | *CHARACTER*: Name of the monitor.                           | **Mandatory Keyword** |
| variable  | *CHARACTER*: Variable to be monitored. Implemented options are: pressure, velocity, u, v, w, mach, k, rho. | **Mandatory Keyword** |
| position  | *REAL(3)*: Coordinates of the point to be monitored.        | **Mandatory Keyword** |

Each probe writes its results to a dedicated `<solution_file>.<name>.probe` file, whose
header reports the monitor name, the selected variable and the probe coordinates:

```
Monitor name:       wake_u
Selected variable:  u
       x coordinate:         0.0000000000E+00
       y coordinate:         2.0000000000E+00
       z coordinate:         4.0000000000E+00
```

### Probes from a file

Instead of (or in addition to) defining probes one-by-one with `#define probe` blocks,
a set of probes can be defined in bulk through a plain text `.dat` file, each line
holding the coordinates of a point. The same list of variables is sampled at every
probe in the file, and the probes-file block is defined like any other monitor block:

```markdown
#define probe file
   file                = MyProbes.dat
   variables           = pressure u v
   probe save timestep = 1.4285714E-03
   output format       = ASCII
   resume              = .false.
#end
```

| Keyword             | Description                                                          | Default value          |
|---------------------|-----------------------------------------------------------------------|-------------------------|
| file                | *CHARACTER*: Path to the `.dat` file defining the probes' coordinates. May optionally be wrapped in quotes (`"..."` or `'...'`); case is preserved. | **Mandatory Keyword** |
| variables           | *CHARACTER*: Whitespace-separated list of variables to sample at every probe in the file. | **Mandatory Keyword** |
| probe save timestep | *REAL*: Minimum physical-time interval between consecutive writes. If omitted or set to zero, data is written every iteration. | 0 (every iteration) |
| output format       | *CHARACTER*: Output format for the probe data. `ASCII` writes one `.probe` text file per probe. `HDF5` writes a single `<solution>.probes.h5` file containing all probes (requires compilation with `HAS_HDF5`). | `ASCII` |
| resume              | *LOGICAL*: Only for `output format = HDF5`. If `.true.` and the `<solution>.probes.h5` file already exists, it is opened and extended instead of overwritten; see [Resuming a simulation](#resuming-a-simulation). | `.false.` |

For Navier-Stokes, the variables that can be sampled are `pressure`, `velocity`, `u`,
`v`, `w`, `rho`, `mach`, `k` and the Cartesian gradients
`u_x u_y u_z v_x v_y v_z w_x w_y w_z p_x p_y p_z rho_x rho_y rho_z`.

```
# x       y      z
0.5d0     0.d0   0.d0
1.0d0     0.d0   0.d0
2.0d0     1.d0   0.d0
```

Lines that are empty or start with `#` are ignored, as are lines with fewer than three
values; every remaining line holds the `x y z` coordinates of one probe (separated by
spaces or tabs). For each of these probes a dedicated output file
`<solution_file>.probe_N.probe` is created (`N` being the probe's position in the
file), with one column per variable (as listed in `variables`) and one row per saved
time step (in addition to the `Iteration` and `Time` columns). File-probe output
(ASCII and HDF5) is written to a `probes/` subdirectory next to the solution files;
the inline `#define probe N` monitors keep their usual location.

Variable names, the `output format` value and the `resume` value are case-insensitive.
An unknown variable stops the run at startup. The gradient variables (`u_x` ... `rho_z`)
require the gradients to be computed (Navier-Stokes, or `compute gradients = .true.`)
with `gradient variables = state` (the default). File probes cannot be combined with
p-adaptation yet.

To keep the per-iteration screen log readable when many probes are defined this way,
file-based probes are excluded from it; their output files are still written normally.
Instead, a summary of the probes-file monitor (file path, number of probes, sampled
variables, and output format) is printed once in the startup log, right after the
"Time integrator" section.

### ASCII output (default)

Each probe writes to a dedicated `<solution_file>.probe_N.probe` text file, one row
per saved time step, with `Iteration`, `Time`, and one column per variable.

### HDF5 output

When `output format = HDF5` is set (requires `HAS_HDF5` at compile time), all probes
are written to a single `<solution_file>.probes.h5` file with the following structure:

| Dataset        | Shape                    | Description                            |
|----------------|--------------------------|----------------------------------------|
| `coordinates`  | `(3, nProbes)`           | x, y, z of each probe (fixed at init)  |
| `time`         | `(nTimesteps,)`          | Physical time of each saved step       |
| `iteration`    | `(nTimesteps,)`          | Iteration number of each saved step    |
| `<varname>`    | `(nProbes, nTimesteps)`  | One dataset per sampled variable       |

All variable datasets are extendible — data is appended every time the monitor buffer
is flushed. This format is recommended for large probe sets (thousands or more) because
it avoids the overhead of opening and closing a separate file for every probe.

### Resuming a simulation

A restarted simulation normally goes back to a time earlier than the last step stored
in the probe file. With `resume = .true.` (HDF5 output only) the existing
`<solution>.probes.h5` is kept and extended as follows:

1. The file is opened in read/write mode; `coordinates` and the existing datasets are
   not recreated.
2. Once the restart file has been read, every stored step with `time > t_restart` is
   removed from `time`, `iteration` and all the variable datasets; these steps are
   recomputed by the new run. The steps up to `t_restart` are kept. A line in the
   startup log reports how many steps were kept.
3. No sample is saved at `t_restart` itself, and the `probe save timestep` filter
   continues from the last kept step. The sampling grid is therefore the same as in an
   uninterrupted run, and the file never contains duplicated or out-of-order steps.
4. New steps are appended after the last kept one.

If the file does not exist, or cannot be opened, it is created from scratch. The probes
file (coordinates and variables) must be the same as in the previous run. Without a
restart (`restart = .false.`) the initial time is zero, so `resume = .true.` empties
the datasets: use it only together with `restart = .true.`. With `output format = ASCII`
the keyword has no effect.


## Surface Monitors

```markdown
#define surface monitor 1
   name              = SomeName
   marker            = NameOfBoundary
   variable          = SomeVariable
   reference surface = 1.d0
   direction         = [1.d0, 0.d0, 0.d0]
   gauge pressure    = .false.
#end
```
| Keyword           | Description                                                                                      | Default value       |
|-------------------|--------------------------------------------------------------------------------------------------|---------------------|
| name              | *CHARACTER*: Name of the monitor.                                                                | **Mandatory Keyword** |
| marker            | *CHARACTER*: Name of the boundary where a variable will be monitored.                             | **Mandatory Keyword** |
| variable          | *CHARACTER*: Variable to be monitored. Implemented options are: mass-flow, flow, pressure-force, viscous-force, force, lift, drag, pressure-average. | **Mandatory Keyword** |
| reference surface | *REAL*: Reference surface [area] for the monitor. Needed for "lift" and "drag" computations.    | --                  |
| direction         | *REAL(3)*: Direction in which the force is going to be measured. Needed for "pressure-force", "viscous-force" and "force". Can be specified for "lift" (default [0.d0,1.d0,0.d0]) and "drag" (default [1.d0,0.d0,0.d0]). | --                  |
| gauge pressure    | *LOGICAL*: If .true., the monitor integrates the gauge pressure p - p_inf instead of the absolute pressure p, with p_inf = 1/(gamma M^2) the freestream pressure of the nondimensionalization. Applies to "pressure-force", "force", "lift", "drag" and "pressure-average". | .false.             |

## Volume monitors

Volume monitors compute the average of a quantity in the whole domain. They can be scalars(s) or vectors(v).

```markdown
#define volume monitor 1
   name     = SomeName
   variable = SomeVariable
#end
```

| Keyword  | Description                                                                                                    | Default value       |
|----------|----------------------------------------------------------------------------------------------------------------|---------------------|
| name     | *CHARACTER*: Name of the monitor.                                                                              | **Mandatory Keyword** |
| variable | *CHARACTER*: Variable to be monitored. The variable can be scalar (s) or vectorial (v). Implemented options are: kinetic energy (s), kinetic energy rate (s), enstrophy (s), entropy (s), entropy rate (s), mean velocity (s), velocity (v), momentum (v), source (v). | **Mandatory Keyword** |


## Load Balancing Monitors

Load balancing monitors compute the DOF in each partition of the mesh to check the unbalance. 

```markdown
#define load balancing monitor 1
   name     = SomeName
   variable = SomeVariable
#end
```

| Keyword  | Description                                                                                                     | Default value       |
|----------|-----------------------------------------------------------------------------------------------------------------|---------------------|
| name     | *CHARACTER*: Name of the monitor.                                                                               | **Mandatory Keyword** |
| variable | *CHARACTER*: Variable to be monitored. Implemented options are: max dof per partition, min dof per partition, avg dof per partition, absolute dof unbalancing, relative dof unbalancing. | **Mandatory Keyword** |


The variable *absolute dof unbalancing* is computed as follows:

\[
\text{absolute dof unbalancing} = \text{max dof per partition} - \text{min dof per partition}
\]

The variable *relative dof unbalancing* is computed as follows:

\[
\text{relative dof unbalancing} = \frac{100 \times \text{absolute dof unbalancing}}{\text{avg dof per partition}}
\]


