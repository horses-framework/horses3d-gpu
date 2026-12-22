# Profiling the GPU solver with the Taylor–Green vortex

This case is a short Taylor–Green vortex run for profiling the GPU version of HORSES3D. It uses the same numerics as `../TaylorGreenPerformance` (Roe, split form with Chandrasekar averaging, BR1, Gauss–Lobatto nodes) on the same 32³ mesh, but runs 50 time steps at polynomial order 3 instead of 10,000 steps at order 7. It needs about 4 GB of GPU memory.

Follow the sections in order. They go from a plain run to a timeline of the GPU with Nsight Systems and a close look at single kernels with Nsight Compute. You will see which kernels take the time, when the GPU sits idle, and which memory transfers and allocations happen inside the time loop. The last sections explain how to compare two versions and how to use a language model to read the results.

## What you need

You need an NVIDIA GPU and the NVIDIA HPC SDK. The SDK installs `nvfortran` and the two profilers used here, `nsys` (Nsight Systems) and `ncu` (Nsight Compute), in the same `bin` folder. Check that all three are on your path:

```bash
module load nvhpc          # or however your system provides the HPC SDK
nvfortran --version
nsys --version
ncu --version
```

The commands below work with Nsight Systems 2024.6, which comes with NVHPC 24.11 (the version used by the CI), and with newer releases. On a V100 (Volta) GPU, use the profilers of NVHPC 24.11 or another older SDK: Nsight Systems 2025.4 and newer, and recent versions of Nsight Compute, no longer support Volta.

Nsight Compute reads the GPU performance counters, and many systems allow that for administrators only. If `ncu` stops with `ERR_NVGPUCTRPERM`, ask your administrator to enable counter access for users; NVIDIA explains how at https://developer.nvidia.com/ERR_NVGPUCTRPERM. The Nsight Systems commands in this guide do not need this permission.

Both profilers have a desktop application, `nsys-ui` and `ncu-ui`. You can also install them on your own computer and copy the reports there, as long as the desktop version is the same as the profiler that recorded the report or newer. The timeline view, the Source page and the baseline comparison need the desktop applications; everything else works from the terminal.

## 1. Build the solver for profiling

From the `Solver` folder:

```bash
./configure
make allclean
make ns COMPILER=nvfortran PROFILE=YES 2>&1 | tee build_profile.log
```

`PROFILE=YES` adds `-gopt -gpu=lineinfo` to the nvfortran flags. These add debug symbols and GPU line information and do not change the optimization level, so you profile the same code you normally run. With the line information, Nsight Compute can show which Fortran line a slow instruction comes from. Without `PROFILE=YES` the build is unchanged. `make profile-help` prints a short summary of the commands in this guide.

Run `make allclean` every time you switch `PROFILE` on or off. The Makefiles do not keep track of compiler flags, so old object files would otherwise be reused. For MPI, add `COMM=PARALLEL` (and `WITH_METIS=YES` if you use METIS) as you normally would.

Keep `build_profile.log`. For every OpenACC loop, nvfortran prints a `-Minfo=accel` message that says how the loop was spread over gangs and vector lanes and which arrays are copied implicitly. The `ptxas info` lines, which come from `-gpu=ptxinfo` in the nvfortran flags, give the registers and spills of each kernel. Both explain much of what the profilers show later.

## 2. Run the case once without a profiler

`configure` has already prepared this case folder with `SETUP/Makefile`, `RESULTS` and the `horses3d.ns` link. From the `Solver` folder, build the problem file with the same `COMPILER` and `COMM` options you used for the solver, then run the case:

```bash
cd test/NavierStokes/TaylorGreenProfiling/SETUP
make ns COMPILER=nvfortran
cd ..
./horses3d.ns TaylorGreenProfiling.control | tee baseline.log
```

All the remaining commands run from this case folder. At the end of the run, the solver prints its statistics. The line to note is `Solver efficiency`, the cost in seconds per million degrees of freedom per iteration. Use it as the reference when you compare builds, GPUs or code changes. Run the case two or three times to see how much it varies. Also compare it once with a build without `PROFILE=YES`; the two should agree within that variation.

The case is small on purpose. To change it, edit `TaylorGreenProfiling.control`:

- `Polynomial order = 7` gives the configuration of the GPU performance test. It needs about 32 GB of GPU memory, mostly for the two-point fluxes that the split-form scheme stores for every element. The CI runs it on two GPUs with MPI. Order 5 needs about 13 GB.
- `Number of time steps` sets the length of the run. Each time step repeats the same pattern, so 50 steps are enough. Longer runs only make the reports bigger and slower to open.
- `Output Interval` sets how often the residuals are printed.

## 3. A quick look with the OpenACC runtime

The NVIDIA OpenACC runtime has a simple built-in timer. It needs no extra tools:

```bash
NVCOMPILER_ACC_TIME=1 ./horses3d.ns TaylorGreenProfiling.control > acc_time.log 2>&1
```

When the run ends, it prints a summary for each routine with OpenACC code. The summary lists the source line of every compute and data region, how many times it ran, and the time spent in its kernels and transfers. Look first at the regions with the largest times. Then look for data transfers in routines that run every time step: data should stay on the GPU during the time loop.

Do not combine `NVCOMPILER_ACC_TIME` with `nsys` or `ncu`, because they use the same profiling interface.

To log individual events instead, set `NVCOMPILER_ACC_NOTIFY`. It is a bit mask:

| Value | Prints |
|---|---|
| 1 | kernel launches |
| 2 | data transfers |
| 16 | device allocations and frees |

For example, `NVCOMPILER_ACC_NOTIFY=18` prints transfers and allocations. The messages go to standard error, one line per event. At start-up the solver copies the arrays of every element separately, so the output is very long. Redirect it to a file, for example with `2> notify.log`.

## 4. The timeline with Nsight Systems

Nsight Systems records what the CPU and the GPU do over time:

```bash
nsys profile -o tgv \
     --trace=cuda,openacc,osrt \
     --capture-range=cudaProfilerApi --capture-range-end=stop \
     --force-overwrite=true \
     ./horses3d.ns TaylorGreenProfiling.control
```

What the options do:

- `--trace` records CUDA kernels and memory copies, OpenACC regions with their source file and line, and operating-system calls such as file I/O.
- The solver calls `cudaProfilerStart` just before the time loop and `cudaProfilerStop` right after it (see `main.f90`). `--capture-range=cudaProfilerApi` starts recording at the first call, so mesh reading and set-up stay out of the report. `--capture-range-end=stop` stops recording at the second call and lets the solver finish. Without it, nsys would end the session there and stop the solver before it prints its statistics.
- `--force-overwrite=true` replaces an older report with the same name.

The result is `tgv.nsys-rep`.

### Text summary

```bash
nsys stats --force-export=true \
     -r cuda_gpu_kern_sum,cuda_gpu_mem_time_sum,cuda_gpu_mem_size_sum,cuda_api_sum,openacc_sum \
     tgv.nsys-rep > tgv_stats.txt
```

This writes the tables below to `tgv_stats.txt`. It also exports the report to `tgv.sqlite`, which `nsys analyze` reads too. `--force-export=true` rebuilds that file every time; without it, a `tgv.sqlite` left over from an earlier report with the same name would be used.

- **CUDA GPU Kernel Summary** lists every kernel, sorted by total time. The `Time` column is the share of total kernel time, not of the whole run. The kernels at the top are where optimization pays off. nvfortran names each kernel after its routine and the line where `-Minfo=accel` reports `Generating NVIDIA GPU code`, for example `main_20_gpu`. A loop with a reduction adds a second kernel whose name ends in `red`.
- **CUDA GPU MemOps Summary**, by time and by size, lists host-to-device and device-to-host copies and memsets. In a well-ported time loop these are small. Large or frequent copies mean that some data travels between host and device every step.
- **CUDA API Summary** shows the time the CPU spends in CUDA calls. A large share in synchronization calls such as `cuStreamSynchronize` means the CPU often waits for the GPU before it can continue.
- **OpenACC Summary** lists the OpenACC events by source line, as `<event>@<file>:<line>`, with times measured on the CPU. The `Enqueue Upload` and `Enqueue Download` rows show which directive causes each transfer.

### GPU idle time

```bash
nsys analyze -r gpu_gaps:gap=1,gpu_time_util tgv.nsys-rep > tgv_analyze.txt
```

The `gpu_gaps` rule lists periods longer than 1 ms in which the GPU did nothing. Its default threshold is 500 ms, too coarse for a solver. The `gpu_time_util` rule splits the run into chunks and reports those in which the GPU was busy less than half of the time. Shorter gaps, such as the launch overhead between consecutive kernels, are easier to see in the timeline view.

### Timeline view

Open the report with `nsys-ui tgv.nsys-rep`, or copy it to a computer with the Nsight Systems desktop application. Expand the row of your GPU:

1. The kernels row shows when the GPU is busy; empty space is idle time.
2. Zoom into one time step. You will see the same sequence of kernels three times, once for each stage of the Runge–Kutta scheme.
3. The memory row underneath shows the copies between host and device.
4. Find the main thread of `horses3d.ns` in the rows on the left. Its OpenACC row tells you which source line launched each kernel or copy, and its CUDA API row shows where the CPU waits.

To explain a gap, look at what that thread is doing at the same moment.

### Options

- **GPU memory.** Record a separate run with a memory graph, without the capture range:

  ```bash
  NVCOMPILER_ACC_MEM_MANAGE=0 nsys profile -o tgv_mem \
       --trace=cuda,openacc,osrt --cuda-memory-usage=true \
       --force-overwrite=true \
       ./horses3d.ns TaylorGreenProfiling.control
  ```

  The report covers the whole run, so you also see the allocations and the many small host-to-device copies made while the mesh is set up. HORSES3D allocates its arrays before the time loop, so ideally the graph stays flat during the loop. A graph that rises and falls every step points to temporary arrays created inside the loop. `NVCOMPILER_ACC_MEM_MANAGE=0` makes those visible: by default, the OpenACC runtime keeps freed device memory and reuses it without asking CUDA. NVIDIA warns that `--cuda-memory-usage` can slow the run considerably, so do not use this run for timings.
- **MPI.** Give each rank its own report:

  ```bash
  mpirun -np 2 nsys profile -o tgv_rank%q{OMPI_COMM_WORLD_RANK} \
       --trace=cuda,openacc,osrt,mpi \
       --capture-range=cudaProfilerApi --capture-range-end=stop \
       --force-overwrite=true \
       ./horses3d.ns TaylorGreenProfiling.control
  ```

  With MPICH, use `%q{PMI_RANK}` and add `--mpi-impl=mpich`. With `srun`, use `%q{SLURM_PROCID}`. Tracing `mpi` shows how long each rank waits for the others, which is a common cause of idle GPUs. Remember to build the problem file with `COMM=PARALLEL` as well.

## 5. One kernel in depth with Nsight Compute

Nsight Systems tells you which kernels matter. Nsight Compute tells you why one of them is slow. It replays each profiled kernel many times to read the hardware counters, so restrict it to a single launch of one kernel. Take a kernel name from the kernel summary and run:

```bash
ncu --profile-from-start off \
    -k <kernel name> --launch-skip 10 --launch-count 1 \
    --set full --import-source yes \
    -o kernel -f \
    ./horses3d.ns TaylorGreenProfiling.control
```

What the options do:

- `--profile-from-start off` waits for `cudaProfilerStart`, as in the timeline.
- `-k` selects the kernel by its exact name, as `nsys stats` prints it.
- `--launch-skip 10 --launch-count 1` skips the first ten launches of that kernel and profiles the next one.
- `--set full` collects the largest predefined set of sections. The default set leaves out the warp states and source counters used below.
- `--import-source yes` stores the Fortran source in the report, using the line information from `PROFILE=YES`.

To read the result, write it to a text file with `ncu --import kernel.ncu-rep > kernel_details.txt`, or open it with `ncu-ui kernel.ncu-rep`. Go through the sections in this order:

1. **GPU Speed Of Light Throughput** gives compute and memory throughput as a percentage of the hardware peak. If one is high, the kernel is limited by that resource. If both are low, it is limited by latency: too few threads, or threads that wait too much.
2. **Launch Statistics** and **Occupancy** show the grid and block sizes, the registers per thread, and achieved versus theoretical occupancy. HORSES3D caps kernels at 128 registers per thread (`maxregcount:128`). A kernel at the cap may spill registers to local memory.
3. **Memory Workload Analysis** shows the traffic to device memory, the cache hit rates, and any local-memory traffic from spills.
4. **Warp State Statistics** shows why warps stall. "Long scoreboard" means waiting for data from global or local memory. "Barrier" means waiting for the other warps of the block.
5. The **Source** page in `ncu-ui` shows the stalls next to each Fortran line.

Nsight Compute adds short recommendations under each section. They are usually worth reading.

## Comparing two versions

Profile both versions with the same case, number of steps, GPU and build options. Give each version its own report names, for example `-o tgv_old` and `-o tgv_new`, and write their `nsys stats` output to separate files. Compare `Solver efficiency` first, then put the two kernel summaries side by side. Differences of a few percent are usually noise, so repeat the runs before you draw conclusions. In `ncu-ui`, open both reports, show the old result and choose Compare > Add Baseline on the Details page. The new result then shows every metric next to the baseline.

## Using a language model to read the results

Language models are good at reading profiler tables and linking them to the code. They are poor at noticing missing information, and they sometimes invent numbers. Give them small, complete inputs and check what they tell you.

A good input set for this case:

- `tgv_stats.txt` and `tgv_analyze.txt`;
- `kernel_details.txt` for one or two of the most expensive kernels;
- the `-Minfo=accel` messages for the source files involved, taken from `build_profile.log`;
- the source of the routines named by those kernels;
- one line of context: GPU model, NVHPC version, polynomial order, mesh, number of steps, MPI ranks and `Solver efficiency`.

Do not paste the `.nsys-rep` file or the full `.sqlite` file into a chat; they are large and mostly noise. With a coding agent that runs on your own machine, you can do better: point it at `tgv.sqlite` and the source tree and let it run its own queries. Ask it to write down every query it used, so you can repeat them. Recent Nsight Systems releases include a skill file for such agents, `skills/nsight-systems/SKILL.md` in the installation folder (NVIDIA calls it a preview feature). Point the agent to it as well.

Check your institution's rules before you send unpublished code or data to an external service.

Start from this prompt and adapt it to your run:

```text
I am profiling HORSES3D, a high-order discontinuous Galerkin solver written in Fortran
with OpenACC and compiled with nvfortran. The run is a Taylor-Green vortex on a 32^3 mesh
at polynomial order <N>, 50 time steps, on <GPU model> with NVHPC <version> and
<number> MPI rank(s). Solver efficiency: <value> s per million DOF and iteration.
Only the time loop was recorded.

Attached: the Nsight Systems summary tables, the nsys analyze output, Nsight Compute
details for the most expensive kernels, the -Minfo=accel messages and the source of
the routines involved.

1. How does the GPU time split between kernels, memory copies and idle time?
2. Rank the kernels by how much there is to gain, and map each one to its source line.
3. Explain the largest idle periods: what is the CPU doing at those moments?
4. List any host-device copies or allocations inside the time loop and the OpenACC
   directive responsible for each.
5. Suggest at most five changes, ordered by expected gain and effort. For each, say
   how I can confirm the effect in the next profile.

Keep what the data shows apart from what you infer. If you need more data, tell me
which command to run.
```

Treat the answer as a list of hypotheses. Check every number against the tables, and open the source lines it mentions. Change one thing at a time, profile again, and keep a change only if `Solver efficiency` improves and the results stay the same.

## All measurements in one go

`profile_case.sh` runs the steps of this guide one after the other and collects the results in one folder, with the versions, GPUs and commit they come from:

```bash
./profile_case.sh --np 2 TaylorGreenProfiling.control
```

| Mode | What it gives |
|---|---|
| `info` | `info.txt`: commit, compiler and profiler versions, GPUs (`nvidia-smi`), Slurm job, whether users may read the GPU performance counters; the build log if `Solver/build_profile.log` exists, and from it `build_ptxas_kernels.tsv`: registers, stack and spills of every kernel for the GPUs of the node |
| `efficiency` | `--repeats` plain runs: `Solver efficiency`, preprocessing and simulation time; then one more run with `nvidia-smi` sampling GPU memory and load every 0.5 s, with the peak per GPU. That run's timing is kept apart (run `sampled`): sampling every 0.2 s slowed the time loop 2.2 times |
| `timeline` | the Nsight Systems report of every rank, its SQLite export, CSV tables (kernels, transfers by time and size, CUDA API, OpenACC, every kernel and copy of the loop, MPI, NVTX ranges if the build has them) and the analysis rules (GPU gaps of 1 ms and more, GPU utilization, synchronous copies); `tgv_rank<r>_kernels.tsv` lists every kernel of the time loop by total time, with its launches, average, minimum and maximum time, share of the GPU time, launch configuration (grid, block, registers, shared memory) and its spills from the build |
| `acctime` | the `NVCOMPILER_ACC_TIME` summary of every rank |
| `kernels` | Nsight Compute (`--set full`) on rank 0 for the `--top-kernels` most expensive kernels of the timeline |
| `memory` | the run with the GPU memory graph (whole run, `NVCOMPILER_ACC_MEM_MANAGE=0`) |
| `gpumetrics` | SM, memory bandwidth and other hardware metrics of all GPUs over the time loop, as a report and an SQLite file; needs counter access, like `ncu` |

The modes run in the order of this table, the most useful first, so a run that is stopped early still has them. `--modes timeline,kernels` runs some of them; `--dry-run` prints the commands. Every run is listed in `steps.tsv` with its exit status, and a failing one does not stop the others, except the first plain run: if it fails there is nothing to profile. The logs of every rank are in `logs/`. Each run has a time limit (`--step-timeout`, 60 minutes by default); two minutes before it, `logs/<run>_stacks.txt` records what every solver process is doing (with `gdb`, if it is installed), so a hang can be told apart from a slow run. `./profile_case.sh --help` lists all options.

At the end, `summarize_profile.py` (Python 3, standard library only) writes `REPORT.md` in the results folder: every result in one file, with the kernels of the time loop, their launch configuration and the occupancy their registers allow, the transfers, OpenACC regions and MPI, the Nsight Compute metrics and findings, and the GPU metrics. Run it again on any results folder with `python3 summarize_profile.py <folder>`.

Nsight Compute and the GPU metrics need the GPU performance counters. As root, `profile_case.sh` adds `--allow-run-as-root` to `mpirun`. On nibbler, where the counters are for administrators only, [ADMIN.md](ADMIN.md) explains what to ask an administrator; `nibbler_profile.sh` builds, submits and collects everything in one command for them. It also works without root, for everything except those two modes, and then does not hold the CI runner. With `--reg-caps 64,255` it also builds and times the solver with other limits of registers per thread (make variable `GPU_MAXREGCOUNT`, 128 by default), and `REPORT.md` compares every kernel.

On nibbler, the workflow `.github/workflows/Profiling_parallel_GPU.yml` does all of this: it builds with `PROFILE=YES`, writes a control file with the requested order and number of steps (by default the performance-test configuration, order 7 on two GPUs, with 5 steps), runs `profile_case.sh` in one Slurm job on a whole GPU node (`--exclusive`, so that other jobs do not disturb the timings), prints the text results in the job log and uploads the folder as a workflow artifact. The job can wait days for a free node: the workflow waits up to 96 hours, and holds the nibbler runner meanwhile. The results are also copied to `~/horses3d_profiling/` of the CI account on nibbler, because after 24 hours the job's token has expired and the artifact upload may fail. Start it from the Actions page, or by pushing a branch named `profiling/<name>` while the workflow is not yet on the default branch (a commit message with `[skip ci]` does not start it). Download the results with `gh run download <run id>`; the run's summary page shows `REPORT.md`.

With the input `collect` (a folder name of `~/horses3d_profiling/` of the CI account, or `latest`), the workflow builds and profiles nothing: it shows and uploads results that are already there, for example those of an administrator's run with `nibbler_profile.sh --owner <CI account>`. Without `--owner`, that script leaves the results with whoever ran it, with a small `<run>_send.tar.gz` to pass on.

## Troubleshooting

- **The Nsight Systems report has no CUDA data.** Recording never started. Check that the solver was built with `COMPILER=nvfortran`, because the `cudaProfilerStart` call exists only in the GPU build. You can also remove the `--capture-range` options.
- **`NVCOMPILER_ACC_TIME` prints `libcupti.so not found`.** Add the CUPTI folder of the SDK to the library path, for example `export LD_LIBRARY_PATH=$NVHPC_ROOT/cuda/12.6/extras/CUPTI/lib64:$LD_LIBRARY_PATH` with NVHPC 24.11.
- **`ncu` profiles no kernels.** The name given to `-k` does not match, or `--launch-skip` is larger than the number of launches. Nsight Compute names nvfortran kernels without the `_gpu` suffix that `nsys stats` prints: `-k regex:'^name(_gpu)?$'` matches both. `profile_case.sh` does this.
- **`ERR_NVGPUCTRPERM`.** You have no access to the performance counters; see [What you need](#what-you-need).
- **A report or rule name is rejected.** Your Nsight Systems is older than 2024.6. `nsys stats --help-reports` and `nsys analyze --help-rules` list the names it knows.
- **No source lines in Nsight Compute.** The solver was not built with `PROFILE=YES`, or it was not cleaned with `make allclean` before rebuilding. If the lines are there but the source text is missing, add `--source-folders <path to Solver/src>` to the `ncu` command.
- **Out of memory at a higher polynomial order.** Lower the order, or split the mesh over more GPUs with MPI.
