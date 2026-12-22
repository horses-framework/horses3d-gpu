# Profiling HORSES3D on nibbler: what we need from an administrator

## In short

We profile the HORSES3D GPU solver (Taylor-Green vortex, order 7, 2 GPUs) on
**n001**. Most of it already works from our GitHub workflow, which runs as the
account `a.ballout`. Two measurements need the **GPU performance counters**,
which the driver on n001 only gives to administrators
(`RmProfilingAdminOnly: 1` in `/proc/driver/nvidia/params`, driver 590.48.01):

- **Nsight Compute** (`ncu`): per-kernel occupancy, memory and compute
  throughput, stall reasons, source-line hot spots.
- **GPU metrics** in Nsight Systems: SM and DRAM use over time.

Without them both fail with `ERR_NVGPUCTRPERM`. We ask for **one** of the two
options below. Option A changes nothing on the node; option B changes a driver
setting.

**Cost:** one SLURM job with the whole of n001 (all 4 GPUs) for about one hour
once it starts, plus about 15 minutes of compiling on the login node before
it. Last time the same job without counters took 37 minutes.

Everything is on the branch `profiling/tgv-p7-5steps` of
<https://github.com/horses-framework/horses3d-gpu>, in
`Solver/test/NavierStokes/TaylorGreenProfiling/`.

---

## Option A: run our script once as root (no driver change)

The script `nibbler_profile.sh` does everything: it loads the same modules as
our CI (`hpc_sdk`, `nvhpc/24.11`), builds METIS and the solver with profiling
flags, submits one `--exclusive` SLURM job on partition `gpu` and returns. The
job runs all the measurements, writes a report (`REPORT.md`), and copies the
results to `/home/a.ballout/horses3d_profiling/`, owned by `a.ballout`.

1. Get the code, as `a.ballout` (or in any folder that is shared with n001 and
   that root can write on n001):

   ```bash
   sudo -u a.ballout git clone --branch profiling/tgv-p7-5steps \
        https://github.com/horses-framework/horses3d-gpu /home/a.ballout/horses3d_profiling/src
   ```

2. Build and submit, as root:

   ```bash
   cd /home/a.ballout/horses3d_profiling/src
   sudo Solver/test/NavierStokes/TaylorGreenProfiling/nibbler_profile.sh --owner a.ballout
   ```

   It prints the job id and returns after submitting (about 15 minutes, all
   of it compiling; the build log is `Solver/build_profile.log`). Add
   `--wait` to keep it until the job ends. If you would rather not wait for
   n001 to empty, create a short reservation on n001 and add
   `--reservation <name>`.

3. Follow the job (it needs the whole node, so it may wait for running jobs):

   ```bash
   squeue -j <job id>
   tail -f /home/a.ballout/horses3d_profiling/src/Solver/test/NavierStokes/TaylorGreenProfiling/slurm-<job id>.out
   ```

4. When it has finished, check that the counters were used: in the report,
   the section *Kernel metrics (Nsight Compute)* has a table of metrics, and
   the section *Run* says `runs as: root`.

   ```bash
   ls /home/a.ballout/horses3d_profiling/
   less /home/a.ballout/horses3d_profiling/profile_*_root_*/REPORT.md
   ```

5. Clean up the build (it contains files owned by root):

   ```bash
   sudo rm -rf /home/a.ballout/horses3d_profiling/src
   ```

That is all: tell us when the job has finished. We read the results from
`/home/a.ballout/horses3d_profiling/` through our GitHub workflow.

### What runs as root

Only `nibbler_profile.sh` and the SLURM job it submits: `nvfortran` and `make`
for the build, then `mpirun --allow-run-as-root` with the solver under
`nsys` and `ncu`, about 12 runs of 3 to 5 minutes each. The job writes only
in the clone and in `--dest`. You can read every command first: the script
writes the job to `Solver/test/NavierStokes/TaylorGreenProfiling/nibbler_profile_job.sh`
before submitting it.

### If something goes wrong

| What you see | What to do |
|---|---|
| `sbatch` refuses root (`DisableRootJobs`) | Use option B. |
| The build fails | See `Solver/build_profile.log`; run the script again. Add `--skip-build` to reuse a finished build. |
| `could not copy the results to ...` at the end of the job output | `/home` is probably root-squashed on n001: the results are in the case folder of the clone (`profile_*` folder and `REPORT.md`); copy them to `/home/a.ballout/horses3d_profiling/` and give them to `a.ballout`. To avoid it, clone into a shared folder that root can write on n001 and use `--dest` there. |
| The report still says `ERR_NVGPUCTRPERM` | Check the section *Run* of `REPORT.md`: `runs as` must be `root`. |
| The job waits for a long time | It needs all of n001: `squeue -j <job id> -o '%T %R'` shows why. A reservation (step 2) avoids the wait. |

---

## Option B: let all users read the counters on n001 (driver setting)

With this, our normal CI account can run everything and you do not need to
run anything for us. NVIDIA restricts the counters to administrators by
default since its November 2018 security notice on GPU side channels; you may
prefer to enable them only for a while and restore the default afterwards.

From NVIDIA's instructions (https://developer.nvidia.com/ERR_NVGPUCTRPERM),
for this driver (590.x, older than R610):

1. On n001, as root, create `/etc/modprobe.d/nvidia-profiling.conf` with this
   line:

   ```
   options nvidia NVreg_RestrictProfilingToAdminUsers=0
   ```

2. Rebuild the initrd and reboot n001 (drain it first):

   ```bash
   dracut --regenerate-all -f
   reboot
   ```

   Or, without a reboot, when no process uses the GPUs (`lsof /dev/nvidia*`
   shows nothing; stop `nvidia-persistenced` and similar services first):

   ```bash
   modprobe -rf nvidia_uvm nvidia_drm nvidia_modeset nvidia
   modprobe nvidia NVreg_RestrictProfilingToAdminUsers=0
   ```

3. Check: `grep RmProfilingAdminOnly /proc/driver/nvidia/params` must print
   `RmProfilingAdminOnly: 0`.

4. Tell us; we start the profiling ourselves. To restore the default
   afterwards, use `NVreg_RestrictProfilingToAdminUsers=1` (or remove the
   file) and repeat step 2.

---

## What we get back

`/home/a.ballout/horses3d_profiling/<run>/` with:

- `REPORT.md`: every result in one file (timings, kernels with their launch
  configuration and occupancy, transfers, OpenACC regions, MPI, Nsight
  Compute metrics and findings, GPU memory, GPU metrics).
- The Nsight Systems and Nsight Compute reports (`*.nsys-rep`, `*.ncu-rep`)
  for the GUIs.
- `<run>.tar.gz` (everything, about 1.5 GB) and `<run>_text.tar.gz` (text
  results only, a few MB).

You don't need to send anything: we collect the results from nibbler with
our GitHub workflow (input `collect`).
