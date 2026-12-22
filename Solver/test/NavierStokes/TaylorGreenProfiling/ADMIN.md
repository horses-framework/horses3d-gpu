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

## Without sudo: everything except the counters

Anyone with an account on nibbler can run this. It measures everything but
Nsight Compute and the GPU metrics, and also times every kernel with other
limits of registers per thread (64 and 255; the normal build uses 128), which
shows without counters whether that limit holds the solver back.

```bash
git clone --depth 1 --branch profiling/tgv-p7-5steps https://github.com/horses-framework/horses3d-gpu horses3d-profiling
cd horses3d-profiling
Solver/test/NavierStokes/TaylorGreenProfiling/nibbler_profile.sh --reg-caps 64,255
```

It compiles three times (about 45 minutes, so use `tmux` or keep the terminal
open), submits one SLURM job for the whole of n001 (a bit over an hour once it
starts) and returns. Then send us `~/horses3d_profiling/*_send.tar.gz`, as in
step 3 below. Errors about `ERR_NVGPUCTRPERM` are expected.

---

## Option A: run our script once as root (no driver change)

Run it from your own account with `sudo`. The script `nibbler_profile.sh`
loads the same modules as our CI (`hpc_sdk`, `nvhpc/24.11`), builds METIS and
the solver with profiling flags, submits one `--exclusive` SLURM job on
partition `gpu` and returns. The job runs all the measurements, writes a
report (`REPORT.md`) and leaves the results in `~/horses3d_profiling/` of your
account.

1. On the login node, in a folder that n001 also sees (your home is fine):

   ```bash
   git clone --depth 1 --branch profiling/tgv-p7-5steps https://github.com/horses-framework/horses3d-gpu
   cd horses3d-gpu
   sudo Solver/test/NavierStokes/TaylorGreenProfiling/nibbler_profile.sh
   ```

   It compiles for about 15 minutes (build log: `Solver/build_profile.log`),
   submits the job, and prints the job id and the name of the file to send.
   Add `--wait` to keep it until the job ends. If you would rather not wait
   for n001 to empty, create a short reservation on it and add
   `--reservation <name>`.

2. Follow the job if you like (it needs the whole node, so it may wait for
   running jobs):

   ```bash
   squeue -j <job id>
   tail -f Solver/test/NavierStokes/TaylorGreenProfiling/slurm-<job id>.out
   ```

3. When it has finished, send us this file:

   ```bash
   ls ~/horses3d_profiling/*_send.tar.gz
   ```

   It has the report, tables, logs and Nsight Compute reports. Please keep
   the rest of `~/horses3d_profiling/` for a few days: the large timeline
   files (more than 1 GB) are only there.

4. Clean up the build (it has files owned by root):

   ```bash
   cd .. && sudo rm -rf horses3d-gpu
   ```

### What runs as root

Only `nibbler_profile.sh` and the SLURM job it submits: `nvfortran` and `make`
for the build, then `mpirun --allow-run-as-root` with the solver under
`nsys` and `ncu`, about 12 runs of 3 to 5 minutes each. The job writes only
in the clone and in `--dest`. The commands are all in `nibbler_profile.sh` and
`profile_case.sh`, in `Solver/test/NavierStokes/TaylorGreenProfiling/`.

### If something goes wrong

| What you see | What to do |
|---|---|
| `sbatch` refuses root (`DisableRootJobs`) | Use option B. |
| The build fails | See `Solver/build_profile.log`; run the script again. Add `--skip-build` to reuse a finished build. |
| The job ends at once without output, or says `could not copy the results to ...` | Root probably cannot write to `/home` from n001 (root squash). Clone into a shared folder that root can write on n001 and add `--dest <folder there>`. |
| The report still says `ERR_NVGPUCTRPERM` | Check the section *Run* of `REPORT.md`: `runs as` must be `root`. |
| The job waits for a long time | It needs all of n001: `squeue -j <job id> -o '%T %R'` shows why. A reservation (step 1) avoids the wait. |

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

## What the job leaves

In `~/horses3d_profiling/` of the account that ran the script (`--owner` and
`--dest` change it):

- `<run>/REPORT.md`: every result in one file (timings, kernels with their
  launch configuration and occupancy, transfers, OpenACC regions, MPI, Nsight
  Compute metrics and findings, GPU memory, GPU metrics).
- `<run>/`: the tables, the logs, and the Nsight Systems and Nsight Compute
  reports (`*.nsys-rep`, `*.ncu-rep`) for the GUIs.
- `<run>_send.tar.gz`: the file to send us, without the large timelines.
- `<run>.tar.gz`: everything (more than 1 GB).
