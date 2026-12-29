# Running the GPU CI on nibbler by hand

`run_gpu_ci_slurm.py` runs the GPU CI workflows of horses3d-gpu
(`.github/workflows/CI_serial_GPU.yml` and `CI_parallel_GPU.yml`) from your own
account on nibbler, **in a single SLURM job**, without going through GitHub
Actions. Use it to check a branch before opening or merging a pull request, to
reproduce a CI failure, or to rerun a few test cases.

The script reads the workflow YAML files of the commit under test and runs
their steps as they are written, so it stays in step with the CI: when a test
is added to a workflow, the script runs it too. Nothing needs to be edited here.

## What it does

1. **On the login node** (where you launch it):
   - makes a clean copy of the repository for each workflow (serial and
     parallel need different builds), at your current `HEAD` plus your
     uncommitted changes and untracked files, or at the ref given with `--ref`;
   - runs the setup steps of the workflow as the CI does (checkout of
     `horses3d-meshes`, Gmsh, METIS, configure, `ci_env.sh`,
     `ci_run_slurm_test.sh`) and, by default, every `Build ...` and
     `Generate ... mesh` step. A compilation error is therefore reported
     before anything is queued;
   - submits **one** batch job with the largest resources that the workflows
     ask for (partition `gpu`, 2 GPUs, 2 tasks, 32 GB for the parallel
     workflow).
2. **Inside the job**, the remaining steps (the tests) run in CI order.
   `sbatch`, `squeue`, `sacct` and `scancel` are replaced by local stand-ins
   that run each "test job" at once in the current allocation, with the time
   limit of its `#SBATCH --time`. `ci_run_slurm_test.sh` and the inline
   `sbatch` blocks of the workflows work unchanged.
3. A **summary** (`summary.txt`, `summary.csv`) is written in the run
   directory and updated after every step, so it is useful even if the job
   reaches its time limit.

GitHub semantics reproduced: workflow/job/step `env`, `defaults.run.shell`,
`working-directory`, `$GITHUB_ENV`, `$GITHUB_PATH`, `$RUNNER_TEMP`,
`if: '!cancelled()'` (the step runs even after a failure) versus no `if`
(skipped after a failure), `continue-on-error` and `timeout-minutes`.
`sudo chown ...` is a no-op (everything runs as you), and the workflow's
`HOME` (the CI account's home directory) is ignored.

## Requirements

- An account on nibbler with access to the `gpu` partition.
- `python3` (3.6 or newer) on the login node and on the compute nodes.
- PyYAML on the login node only. If it is missing, the script installs it in
  a private virtual environment (`~/.cache/run_gpu_ci_slurm/pyyaml-venv`),
  which needs internet access from the login node the first time.
- Internet access from the login node, to clone `horses3d-meshes` and
  download Gmsh/METIS as the workflows do.
- Disk space in your home directory: each run keeps a full build of each
  workflow (a few GB). Remove old runs from `~/horses-ci/` from time to time.

The compilers and libraries (`module load hpc_sdk`, `nvhpc/24.11`, ...) are
loaded by the workflows themselves through `ci_env.sh`; you do not need to load
anything before launching.

## Quick start

On the nibbler login node:

```bash
git clone https://github.com/horses-framework/horses3d-gpu.git
cd horses3d-gpu
git checkout <your-branch>
python3 utils/GPU_CI/run_gpu_ci_slurm.py
```

The script builds everything on the login node (this takes a while), submits
the job and prints where to follow it:

```
[run_gpu_ci_slurm 10:42:13] submitted SLURM job 12345
[run_gpu_ci_slurm 10:42:13] follow it with:   tail -f ~/horses-ci/20261218-104012-c7aac6a/job-12345.out
[run_gpu_ci_slurm 10:42:13] summary (updated after every step):   ~/horses-ci/20261218-104012-c7aac6a/summary.txt
```

Since the login phase can take long, it is a good idea to launch it inside
`tmux` or `screen`, so that it survives a dropped SSH connection.

## Common uses

Run both workflows on your working tree (`HEAD` plus local changes):

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py
```

Only the serial or only the parallel workflow:

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py --workflows serial
```

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py --workflows parallel
```

Test another branch or commit without checking it out (fetch it first):

```bash
git fetch origin develop
python3 utils/GPU_CI/run_gpu_ci_slurm.py --ref origin/develop
```

Run only some test cases (a regular expression on the step names; the setup
steps always run):

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py --filter 'GMM|LimiterTest'
```

Change the time limit and get an e-mail when the job ends:

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py --time 03:00:00 --sbatch-arg=--mail-type=END --sbatch-arg=--mail-user=you@upm.es
```

Stay until the job ends, with its output in your terminal (cancelling with
Ctrl-C also cancels the SLURM job). The exit code is 0 only if every step
passed, so it can be used in your own scripts:

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py --wait --max-queue-wait 4:00:00
```

Prepare everything but do not submit (then submit `job.sbatch` yourself):

```bash
python3 utils/GPU_CI/run_gpu_ci_slurm.py --no-submit
```

## Options

| Option | Default | Meaning |
|---|---|---|
| `--workflows` | `serial,parallel` | Comma-separated: `serial`, `parallel`, or paths of workflow files. |
| `--source` | the repository of the current directory | Clone of horses3d-gpu to test. |
| `--ref` | `HEAD` + local changes | Branch, tag or commit to test instead. |
| `--workdir` | `~/horses-ci/<date>-<commit>` | Run directory (must not exist or be empty). |
| `--filter` | all | Regex: only the test steps whose name matches. |
| `--login-steps` | `^(Build\|Generate)\b` | Regex: steps that do not use the GPU and run on the login node before submitting. `''` runs them inside the job, in CI order. |
| `--time` | sum of the workflows' `timeout-minutes` | Time limit of the job. |
| `--partition` | `gpu` (from the workflows) | SLURM partition. |
| `--gpus`, `--ntasks`, `--mem` | largest request in the workflows | Resources of the job. |
| `--job-name` | `horses-gpu-ci` | SLURM job name. |
| `--sbatch-arg` | — | Extra `sbatch` argument (repeatable), e.g. `--sbatch-arg=--exclude=n001`. |
| `--python` | the `python3` running the script | Python to use on the compute node. |
| `--no-submit` | — | Write `job.sbatch` but do not submit it. |
| `--wait` | — | Stay until the job ends, streaming its output; cancel the job on Ctrl-C or SIGTERM. At the end, print a summary in colour (progress bar per workflow, every GPU test with its result in each workflow side by side, failed steps with their log). Exit code 0 only if every step passed. |
| `--max-queue-wait` | no limit | With `--wait`: cancel the job if it is still pending after this time (SLURM format, e.g. `8:00:00`). |
| `--github` | — | GitHub Actions output: a log group per step, the result table in `$GITHUB_STEP_SUMMARY`, an error annotation per failed step. |
| `--job-user` | — | Run the job as this account (`chown -R` of the run directory, then `sbatch --uid`). Only for the CI runner, which runs as root. |
| `--cache-dir` | `~/.cache/run_gpu_ci_slurm` | Where PyYAML is installed if it is missing. |

## From GitHub Actions

`.github/workflows/CI_GPU_single_job.yml` (**CI GPU (single SLURM job)** in
the Actions tab, manual trigger) runs this same script on the self-hosted
nibbler runner:

```
python3 utils/GPU_CI/run_gpu_ci_slurm.py --ref HEAD --workdir $GITHUB_WORKSPACE/.gpu-ci-run \
    --job-user $CI_USER --wait --max-queue-wait <input> --github [--filter <input>]
```

- The builds run on the login node as the other GPU workflows do, then the run
  directory is handed to the cluster account and **one** SLURM job is
  submitted for all the tests, so the run waits in the queue once.
- The job's output is streamed to the Actions log, one collapsible group per
  step.
- The run page shows the overall result, a progress bar per workflow, the
  failed steps with their result in each workflow (✅ / ❌) and their log, and,
  folded, every GPU test side by side for serial and parallel and every step
  of each workflow. Every failed step gets an error annotation, and the
  summary files and step logs are uploaded as the `gpu-ci-logs` artifact.
- Inputs: `workflows` (`serial,parallel` by default), `filter` (regex on the
  test names) and `max_queue_wait` (`8:00:00` by default: the job is cancelled
  if it has not started by then). Cancelling the GitHub run cancels the SLURM
  job.

`CI_serial_GPU.yml` and `CI_parallel_GPU.yml` stay the definition of the
tests: a test added there is run by the script, by hand and from GitHub, with
no change here.

## Output

The run directory (default `~/horses-ci/<date>-<commit>`) contains:

| Path | Content |
|---|---|
| `summary.txt` | Overall result (`PASSED`, `FAILED` or `INCOMPLETE`) and the status of every step: `PASS`, `FAIL`, `SKIP` or `NOT RUN`, with its time. The failed steps are listed at the end with their log file. |
| `summary.csv` | The same, one row per step. |
| `job-<id>.out` | Full output of the SLURM job. |
| `<workflow>/logs/NNN_<step>.log` | Output of each step. |
| `<workflow>/horses3d-gpu/` | The copy of the repository that was built and tested (with the `slurm-*.out` of each test case in its test directory). |
| `job.sbatch` | The job script that was submitted. |
| `run_gpu_ci_slurm.py` | Frozen copy of the script used by the job. |

`KIND` in the summary tells where each step ran: `login` (login node),
`gpu` (a test, inside the job) or `host` (inside the job, without a test).

## Notes and troubleshooting

- **A setup or build step fails:** the tests of that workflow are not queued.
  Look at the log listed in `summary.txt`.
- **`INCOMPLETE`:** some steps never ran, usually because the job reached its
  time limit. The step that was running is marked `FAIL` with
  `interrupted (signal 15, job time limit?)`. Rerun with a longer `--time`,
  or only the missing tests with `--filter`.
- **Warning "the login profile resets PATH":** your `~/.bashrc` or
  `~/.bash_profile` overwrites `PATH`, so the tests might call the real
  `sacct` instead of the stand-in. Append to `PATH` instead of overwriting it.
- **A broken node:** exclude it with `--sbatch-arg=--exclude=<node>`.
- Each run uses a new directory, so several runs (for example two branches)
  can be in the queue at the same time.
- Only `actions/checkout` is supported among the GitHub actions; any other
  `uses:` step is skipped with a warning. Expressions other than
  `${{ github.workspace }}`, `${{ runner.temp }}` and `${{ env.X }}` are
  replaced by an empty string, also with a warning.
