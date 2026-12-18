#!/usr/bin/env python3
"""
Run the GPU CI workflows of horses3d-gpu (CI_serial_GPU.yml, CI_parallel_GPU.yml)
inside ONE SLURM job, instead of one SLURM job per test case.

How it works
------------
1. On the login node (where you launch this script):
   - a clean copy of the repository is made for each workflow (serial and parallel
     need different builds, so they cannot share a tree);
   - the workflow YAML is read, and every step up to the first test that needs a
     GPU is run here, exactly as the CI does: checkout of horses3d-meshes, Gmsh,
     METIS, configure, compilation, creation of ci_env.sh / ci_run_slurm_test.sh.
     A compilation error is therefore reported before anything is queued;
   - a single batch job is submitted.
2. Inside that job, the remaining steps run in the same order as in the CI.
   The steps of the workflow are not modified: the commands sbatch, squeue,
   sacct and scancel are replaced by local stand-ins that run each "test job"
   at once in the current allocation (with the time limit of its #SBATCH --time),
   so ci_run_slurm_test.sh and the inline sbatch blocks work unchanged.
3. A summary (summary.txt and summary.csv) is written in the run directory and
   updated after every step, so it is useful even if the job hits its time limit.

The GitHub semantics that the workflows use are reproduced: job/step "env",
defaults.run.shell ("bash -l -e {0}"), working-directory, $GITHUB_ENV,
$GITHUB_PATH, $RUNNER_TEMP, "if: '!cancelled()'" (run even after a failure)
versus no "if" (skipped after a failure), continue-on-error, timeout-minutes.
"sudo chown ..." (ownership for the CI account) is a no-op here: everything
runs as you. By default the "Build ..." and "Generate ... mesh" steps are also
run on the login node before submitting (they do not depend on the runs), so
the GPU allocation is used only for the tests; see --login-steps.

Usage (from a clone of horses3d-gpu, on the nibbler login node)
---------------------------------------------------------------
    python3 run_gpu_ci_slurm.py                       # both workflows, current HEAD + local changes
    python3 run_gpu_ci_slurm.py --workflows serial    # only CI_serial_GPU.yml
    python3 run_gpu_ci_slurm.py --ref origin/develop  # test a branch/commit (git fetch first)
    python3 run_gpu_ci_slurm.py --filter 'GMM|LimiterTest'   # only steps whose name matches (setup steps always run)
    python3 run_gpu_ci_slurm.py --time 03:00:00 --sbatch-arg=--mail-type=END --sbatch-arg=--mail-user=you@upm.es
    python3 run_gpu_ci_slurm.py --no-submit           # prepare and write the job script, do not submit
    python3 run_gpu_ci_slurm.py --wait                # stay until the job ends; exit code 0 only if all passed

From GitHub Actions (.github/workflows/CI_GPU_single_job.yml) the same script
runs with --wait --github --job-user <account>: the runner waits for the job,
streams its output to the Actions log, writes the result table to the run page
and annotates every failed step. See utils/GPU_CI/README.md.

The run directory (default ~/horses-ci/<date>-<commit>) contains:
    summary.txt / summary.csv     result of every step (PASS / FAIL / SKIP / NOT RUN)
    job-<id>.out                  full output of the SLURM job
    <workflow>/logs/NNN_<step>.log  output of each step
    <workflow>/horses3d-gpu/      the copy of the repository that was built and tested

Requirements: python3 (>= 3.6) on the login and compute nodes; PyYAML on the
login node only (if missing, it is installed in a private venv automatically).
"""

import argparse
import csv
import datetime
import getpass
import json
import os
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time

WORKFLOWS = {
    "serial": ".github/workflows/CI_serial_GPU.yml",
    "parallel": ".github/workflows/CI_parallel_GPU.yml",
}

# Environment variables of the workflows that must not be applied here
# (HOME points to the home directory of the CI account).
IGNORED_ENV = {"HOME"}

SHIM_NAMES = ("sbatch", "squeue", "sacct", "scancel")
COMMON_SHIMS = ("sudo",)


# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------

def now():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(msg):
    print("[run_gpu_ci_slurm %s] %s" % (datetime.datetime.now().strftime("%H:%M:%S"), msg), flush=True)


def die(msg):
    log("ERROR: " + msg)
    sys.exit(2)


def run(cmd, **kw):
    """Run a command, fail loudly."""
    return subprocess.run(cmd, check=True, universal_newlines=True, **kw)


def out(cmd, **kw):
    return subprocess.run(cmd, check=True, universal_newlines=True,
                          stdout=subprocess.PIPE, **kw).stdout.strip()


def slug(text, n=60):
    s = re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")
    return s[:n] or "step"


def read_json(path, default=None):
    if not os.path.exists(path):
        return default
    with open(path) as f:
        return json.load(f)


def write_json(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(data, f, indent=1)
    os.replace(tmp, path)


def fmt_secs(s):
    if s is None:
        return ""
    s = int(round(s))
    return "%d:%02d:%02d" % (s // 3600, (s % 3600) // 60, s % 60)


def slurm_time_to_secs(t):
    """SLURM time formats: M, M:S, H:M:S, D-H, D-H:M, D-H:M:S."""
    t = t.strip()
    days = 0
    if "-" in t:
        d, t = t.split("-", 1)
        days = int(d)
        parts = [int(x) for x in t.split(":")]
        while len(parts) < 3:
            parts.append(0)
        h, m, s = parts
    else:
        parts = [int(x) for x in t.split(":")]
        if len(parts) == 1:
            h, m, s = 0, parts[0], 0
        elif len(parts) == 2:
            h, m, s = 0, parts[0], parts[1]
        else:
            h, m, s = parts
    return ((days * 24 + h) * 60 + m) * 60 + s


# ----------------------------------------------------------------------------
# Reading the workflow (login node only: needs PyYAML)
# ----------------------------------------------------------------------------

def import_yaml(cache_dir):
    try:
        import yaml  # noqa
        return yaml
    except ImportError:
        pass
    venv = os.path.join(cache_dir, "pyyaml-venv")
    py = os.path.join(venv, "bin", "python")
    if not os.path.exists(py):
        log("PyYAML not found: installing it in %s" % venv)
        run([sys.executable, "-m", "venv", venv])
        run([py, "-m", "pip", "install", "-q", "pyyaml"])
    site = out([py, "-c", "import site; print(site.getsitepackages()[0])"])
    sys.path.insert(0, site)
    import yaml  # noqa
    return yaml


def strip_heredocs(script):
    """Remove the bodies of here-documents, so that text written to files
    (e.g. the sbatch call inside ci_run_slurm_test.sh) is not taken as a command."""
    lines = script.splitlines()
    res, delim = [], None
    for line in lines:
        if delim is not None:
            if line.strip() == delim:
                delim = None
            continue
        res.append(line)
        m = re.search(r"<<-?\s*['\"]?([A-Za-z_][A-Za-z0-9_]*)['\"]?", line)
        if m:
            delim = m.group(1)
    return "\n".join(res)


GPU_PATTERNS = [
    re.compile(r"ci_run_slurm_test\.sh\s+[A-Za-z0-9_'\"$]"),   # invocation of the CI runner
    re.compile(r"\$\(\s*sbatch\b"),                              # job_id=$(sbatch ...)
    re.compile(r"(^|[;&|]\s*)sbatch\s"),
]


def uses_gpu(script):
    body = strip_heredocs(script or "")
    return any(p.search(body) for p in GPU_PATTERNS)


def substitute_expressions(text, workspace, runner_temp, env, warnings, where):
    def repl(m):
        expr = m.group(1).strip()
        if expr == "github.workspace":
            return workspace
        if expr == "runner.temp":
            return runner_temp
        if expr.startswith("env."):
            return str(env.get(expr[4:], ""))
        warnings.append("%s: expression '${{ %s }}' is not supported, replaced by ''" % (where, expr))
        return ""
    return re.sub(r"\$\{\{(.*?)\}\}", repl, str(text))


def resource_hints(steps):
    """Largest --gres=gpu:N, --ntasks, --mem and the partition requested by the
    sbatch scripts of the workflow."""
    gpus, ntasks, mem_mb, partition = 1, 1, 0, None
    for st in steps:
        txt = st.get("run") or ""
        for m in re.finditer(r"#SBATCH\s+--gres=gpu:(\d+)", txt):
            gpus = max(gpus, int(m.group(1)))
        for m in re.finditer(r"#SBATCH\s+--ntasks=(\d+)", txt):
            ntasks = max(ntasks, int(m.group(1)))
        for m in re.finditer(r"#SBATCH\s+--mem=(\d+)([KMGT]?)", txt):
            v = int(m.group(1)) * {"": 1, "K": 1.0 / 1024, "M": 1, "G": 1024, "T": 1024 * 1024}[m.group(2)]
            mem_mb = max(mem_mb, int(v))
        m = re.search(r"#SBATCH\s+--partition=(\S+)", txt)
        if m and partition is None:
            partition = m.group(1)
    return {"gpus": gpus, "ntasks": ntasks, "mem_mb": mem_mb, "partition": partition}


def build_plan(yaml, wf_file, workspace, wdir, name, filter_re, login_re=None, job_user=None):
    with open(wf_file) as f:
        wf = yaml.safe_load(f)
    jobs = wf.get("jobs") or {}
    if len(jobs) != 1:
        die("%s: expected one job, found %d" % (wf_file, len(jobs)))
    job_id, job = list(jobs.items())[0]

    runner_temp = os.path.join(wdir, "runner_temp")
    warnings = []

    env = {}
    for scope in (wf.get("env") or {}, job.get("env") or {}):
        for k, v in scope.items():
            env[k] = substitute_expressions(v, workspace, runner_temp, env, warnings, "env." + k)
    for k in list(env):
        if k in IGNORED_ENV:
            warnings.append("workflow env %s=%s ignored (not applied when running as yourself)" % (k, env.pop(k)))
    env["CI_USER"] = job_user or getpass.getuser()

    defaults = ((wf.get("defaults") or {}).get("run") or {})
    defaults.update(((job.get("defaults") or {}).get("run") or {}))
    default_shell = defaults.get("shell", "bash")
    default_wd = defaults.get("working-directory")

    steps = []
    raw_steps = job.get("steps") or []
    for i, st in enumerate(raw_steps):
        sname = st.get("name") or (st.get("uses") or (st.get("run") or "").splitlines()[0])[:80]
        where = "step %d (%s)" % (i + 1, sname)
        s = {"idx": i + 1, "name": sname, "if": str(st.get("if", "")).strip(),
             "continue_on_error": bool(st.get("continue-on-error", False)),
             "timeout": (float(st["timeout-minutes"]) * 60) if st.get("timeout-minutes") else None,
             "env": {k: substitute_expressions(v, workspace, runner_temp, env, warnings, where)
                     for k, v in (st.get("env") or {}).items()},
             "gpu": False, "kind": "run", "skip_reason": None}
        if "uses" in st:
            uses = st["uses"]
            w = st.get("with") or {}
            if uses.startswith("actions/checkout"):
                if w.get("repository"):
                    s["kind"] = "checkout"
                    s["repository"] = w["repository"]
                    s["ref"] = w.get("ref")
                    s["path"] = os.path.join(workspace, w.get("path", ""))
                else:
                    s["kind"] = "skip"
                    s["skip_reason"] = "main checkout: the repository copy is already in place"
            else:
                s["kind"] = "skip"
                s["skip_reason"] = "action '%s' is not supported by this script" % uses
                warnings.append("%s: uses '%s', skipped" % (where, uses))
        else:
            script = substitute_expressions(st.get("run", ""), workspace, runner_temp, env, warnings, where)
            s["run"] = script
            s["shell"] = st.get("shell", default_shell)
            wd = st.get("working-directory", default_wd)
            s["wd"] = os.path.normpath(os.path.join(workspace, wd)) if wd else workspace
            s["gpu"] = uses_gpu(script)
        steps.append(s)

    first_gpu = next((s["idx"] for s in steps if s["gpu"]), None)
    if first_gpu is None:
        die("%s: no step submits a SLURM job; nothing to run on the GPU" % wf_file)
    for s in steps:
        s["setup"] = s["idx"] < first_gpu
        s["phase"] = "login" if s["setup"] else "job"
        s["selected"] = True
        if filter_re and not s["setup"] and not re.search(filter_re, s["name"]):
            s["selected"] = False
        if login_re and not s["setup"] and not s["gpu"] and re.search(login_re, s["name"]):
            s["phase"] = "login"

    # pip installs of the test steps are done on the login node in advance
    # (compute nodes may have no internet access)
    pip_lines = []
    for s in steps:
        if s["phase"] == "job" and s.get("run"):
            for line in strip_heredocs(s["run"]).splitlines():
                if re.match(r"\s*pip3?\s+install\b", line) and line.strip() not in pip_lines:
                    pip_lines.append(line.strip())

    return {
        "name": name, "workflow_file": os.path.relpath(wf_file, workspace),
        "workflow_title": wf.get("name", name), "job": job_id,
        "job_timeout_min": job.get("timeout-minutes"),
        "workspace": workspace, "wdir": wdir, "runner_temp": runner_temp,
        "env": env, "steps": steps, "warnings": warnings, "pip_lines": pip_lines,
        "resources": resource_hints([s for s in steps if s.get("run")]),
    }


# ----------------------------------------------------------------------------
# Executing steps (login node and compute node; stdlib only)
# ----------------------------------------------------------------------------

def parse_github_env(path):
    res = {}
    if not os.path.exists(path):
        return res
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)<<(.+)$", line)
        if m:
            key, delim, val = m.group(1), m.group(2), []
            i += 1
            while i < len(lines) and lines[i] != delim:
                val.append(lines[i])
                i += 1
            res[key] = "\n".join(val)
        elif "=" in line:
            k, v = line.split("=", 1)
            res[k] = v
        i += 1
    return res


def shell_command(shell, script_path):
    if shell == "bash":
        shell = "bash --noprofile --norc -eo pipefail {0}"
    elif shell == "sh":
        shell = "sh -e {0}"
    elif shell == "python":
        shell = "python3 {0}"
    if "{0}" not in shell:
        shell += " {0}"
    return [a.replace("{0}", script_path) for a in shlex.split(shell)]


def should_run(cond, failed):
    c = cond.replace(" ", "")
    if not c:
        return not failed
    if "always()" in c or "!cancelled()" in c:
        return True
    if c in ("failure()", "${{failure()}}"):
        return failed
    if c in ("success()", "${{success()}}"):
        return not failed
    log("WARNING: condition '%s' not understood; treated as success()" % cond)
    return not failed


class Runner(object):
    def __init__(self, plan, phase, shim_dir=None, common_shim_dir=None):
        self.plan = plan
        self.phase = phase
        self.wdir = plan["wdir"]
        self.ws = plan["workspace"]
        self.state_file = os.path.join(self.wdir, "state.json")
        self.state = read_json(self.state_file, {"failed": False, "results": {}})
        self.shim_dir = shim_dir
        self.common_shim_dir = common_shim_dir
        for d in ("logs", "steps", "runner_temp"):
            os.makedirs(os.path.join(self.wdir, d), exist_ok=True)
        self.github_env = os.path.join(self.wdir, "github_env")
        self.github_path = os.path.join(self.wdir, "github_path")
        for p in (self.github_env, self.github_path):
            open(p, "a").close()
        self.current = None
        self.proc = None

    def save(self):
        write_json(self.state_file, self.state)

    def record(self, step, status, secs=None, note="", logfile=None):
        self.state["results"][str(step["idx"])] = {
            "status": status, "secs": secs, "note": note, "log": logfile,
            "phase": self.phase, "end": now()}
        self.save()
        write_summary(os.path.dirname(self.wdir))

    def environment(self, step):
        env = dict(os.environ)
        env.update({
            "GITHUB_WORKSPACE": self.ws, "RUNNER_TEMP": self.plan["runner_temp"],
            "GITHUB_ENV": self.github_env, "GITHUB_PATH": self.github_path,
            "GITHUB_OUTPUT": os.path.join(self.wdir, "github_output"),
            "GITHUB_STEP_SUMMARY": os.path.join(self.wdir, "github_step_summary"),
            "CI": "true",
        })
        env.update(self.plan["env"])
        env.update(parse_github_env(self.github_env))
        with open(self.github_path) as f:
            extra = [l.strip() for l in f if l.strip()]
        if extra:
            env["PATH"] = os.pathsep.join(reversed(extra)) + os.pathsep + env.get("PATH", "")
        env.update(step.get("env") or {})
        # exported bash functions survive login shells (bash -l), even if the
        # profile resets PATH; "timeout sacct" still needs the PATH entry
        for d, names in ((self.common_shim_dir, COMMON_SHIMS), (self.shim_dir, SHIM_NAMES)):
            if d:
                env["PATH"] = d + os.pathsep + env.get("PATH", "")
                for n in names:
                    env["BASH_FUNC_%s%%%%" % n] = '() {  "%s" "$@"\n}' % os.path.join(d, n)
        if self.shim_dir:
            env["HCI_SHIM_STATE"] = os.path.join(self.wdir, "shim_jobs")
        return env

    def run_process(self, cmd, cwd, env, logfile, timeout):
        with open(logfile, "a", errors="replace") as lf:
            lf.write("$ %s\n(cwd: %s)\n" % (" ".join(cmd), cwd))
            lf.flush()
            self.proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT, universal_newlines=True,
                                         errors="replace", start_new_session=True)
            timed_out = []

            def kill():
                timed_out.append(True)
                try:
                    os.killpg(self.proc.pid, signal.SIGTERM)
                    time.sleep(10)
                    os.killpg(self.proc.pid, signal.SIGKILL)
                except OSError:
                    pass
            timer = threading.Timer(timeout, kill) if timeout else None
            if timer:
                timer.start()
            for line in self.proc.stdout:
                sys.stdout.write(line)
                lf.write(line)
            rc = self.proc.wait()
            if timer:
                timer.cancel()
            self.proc = None
            if timed_out:
                lf.write("\n*** step timed out after %s ***\n" % fmt_secs(timeout))
                return 124
            return rc

    def run_step(self, step):
        logfile = os.path.join(self.wdir, "logs", "%03d_%s.log" % (step["idx"], slug(step["name"])))
        if os.path.exists(logfile):
            os.remove(logfile)
        env = self.environment(step)
        if step["kind"] == "checkout":
            path = step["path"]
            if os.path.isdir(os.path.join(path, ".git")):
                return self.run_process(["git", "-C", path, "log", "-1", "--oneline"], self.ws, env, logfile, None), logfile
            cmd = ["git", "clone", "--depth", "1"]
            if step.get("ref"):
                cmd += ["--branch", step["ref"]]
            cmd += ["https://github.com/%s" % step["repository"], path]
            return self.run_process(cmd, self.ws, env, logfile, None), logfile

        script_path = os.path.join(self.wdir, "steps", "%03d.sh" % step["idx"])
        with open(script_path, "w") as f:
            for d in (self.shim_dir, self.common_shim_dir):
                if d:   # in case the login profile has reset PATH
                    f.write('export PATH="%s:$PATH"\n' % d)
            f.write(step["run"])
            f.write("\n")
        if not os.path.isdir(step["wd"]):
            with open(logfile, "w") as lf:
                lf.write("working directory does not exist: %s\n" % step["wd"])
            return 1, logfile
        return self.run_process(shell_command(step["shell"], script_path), step["wd"], env,
                                logfile, step["timeout"]), logfile

    def on_term(self, signum, frame):
        if self.proc is not None:
            try:
                os.killpg(self.proc.pid, signal.SIGTERM)
            except OSError:
                pass
        if self.current is not None:
            self.record(self.current, "FAIL", note="interrupted (signal %d, job time limit?)" % signum)
        sys.exit(1)

    def execute(self):
        signal.signal(signal.SIGTERM, self.on_term)
        signal.signal(signal.SIGINT, self.on_term)
        steps = [s for s in self.plan["steps"] if s["phase"] == self.phase]
        log("=== %s: %d steps (%s phase) in %s" % (self.plan["workflow_title"], len(steps), self.phase, self.ws))
        if self.phase == "login":
            for line in self.plan["pip_lines"]:
                log("pre-installing for the test steps: %s" % line)
                subprocess.call(line, shell=True)
        for s in steps:
            if not s["selected"]:
                self.record(s, "SKIP", note="not selected by --filter")
                continue
            if s["kind"] == "skip":
                self.record(s, "SKIP", note=s["skip_reason"])
                continue
            if not should_run(s["if"], self.state["failed"]):
                self.record(s, "SKIP", note="a previous step failed")
                continue
            log("--- step %d: %s" % (s["idx"], s["name"]))
            if self.plan.get("github"):
                print("::group::[%s] step %d: %s" % (self.plan["name"], s["idx"], s["name"]), flush=True)
            self.current = s
            t0 = time.time()
            try:
                rc, logfile = self.run_step(s)
            finally:
                if self.plan.get("github"):
                    print("::endgroup::", flush=True)
            dt = time.time() - t0
            self.current = None
            if rc == 0:
                self.record(s, "PASS", dt, logfile=logfile)
            else:
                note = "exit code %d" % rc + (" (timeout)" if rc == 124 else "")
                if s["continue_on_error"]:
                    note += ", continue-on-error"
                else:
                    self.state["failed"] = True
                self.record(s, "FAIL", dt, note, logfile)
            log("--- step %d: %s" % (s["idx"], self.state["results"][str(s["idx"])]["status"]))
        self.save()
        return not self.state["failed"]

    def setup_ok(self):
        res = self.state["results"]
        return not any(res.get(str(s["idx"]), {}).get("status") == "FAIL"
                       for s in self.plan["steps"] if s["setup"] and not s["continue_on_error"])


# ----------------------------------------------------------------------------
# Stand-ins for the SLURM commands inside the allocation
# ----------------------------------------------------------------------------

def shim_main(name, argv):
    state = os.environ.get("HCI_SHIM_STATE")
    if not state and name not in COMMON_SHIMS:
        sys.stderr.write("%s (run_gpu_ci_slurm stand-in): HCI_SHIM_STATE is not set\n" % name)
        return 1
    if state:
        os.makedirs(state, exist_ok=True)

    if name == "sudo":
        # the CI runs as root and hands files to the CI account; here everything
        # already belongs to you, so "sudo chown" is a no-op
        args = [a for a in argv if a not in ("-n", "-E")]
        if args and args[0] == "chown":
            sys.stderr.write("[sudo stand-in] skipped: sudo %s\n" % " ".join(argv))
            return 0
        sys.stderr.write("[sudo stand-in] running without sudo: %s\n" % " ".join(args))
        os.execvp(args[0], args)

    if name == "scancel":
        return 0

    if name == "squeue":
        # the stand-in sbatch is synchronous: no job is ever pending or running
        if not any(a in ("-h", "--noheader") for a in argv):
            print("             JOBID PARTITION     NAME     USER ST       TIME  NODES NODELIST(REASON)")
        return 0

    if name == "sbatch":
        opts_with_value = {"-J", "-p", "-t", "-n", "-N", "-o", "-e", "-A", "-q", "-c", "-G", "-w", "-D"}
        positional, skip, parsable = [], False, False
        for a in argv:
            if skip:
                skip = False
                continue
            if a == "--parsable":
                parsable = True
            elif a in opts_with_value:
                skip = True
            elif not a.startswith("-"):
                positional.append(a)
        if not positional:
            sys.stderr.write("sbatch stand-in: no batch script given\n")
            return 1
        script = positional[0]
        with open(script) as f:
            text = f.read()
        counter = os.path.join(state, "counter")
        jid = int(open(counter).read()) + 1 if os.path.exists(counter) else 900001
        with open(counter, "w") as f:
            f.write(str(jid))
        limit = None
        m = re.search(r"^#SBATCH\s+(?:--time=|-t\s*)(\S+)", text, re.M)
        if m:
            limit = slurm_time_to_secs(m.group(1))
        first = text.splitlines()[0] if text else ""
        cmd = (shlex.split(first[2:]) if first.startswith("#!") else ["bash"]) + [script]
        m = re.search(r"^#SBATCH\s+(?:--job-name=|-J\s*)(\S+)", text, re.M)
        jname = m.group(1) if m else os.path.basename(script)
        outname = "slurm-%d.out" % jid
        sys.stderr.write("[sbatch stand-in] running job %d (%s) now, time limit %s\n"
                         % (jid, jname, fmt_secs(limit) if limit else "none"))
        t0 = time.time()
        with open(outname, "w") as fo:
            p = subprocess.Popen(cmd, stdout=fo, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                rc = p.wait(timeout=limit)
                st = "COMPLETED" if rc == 0 else "FAILED"
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGTERM)
                time.sleep(5)
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except OSError:
                    pass
                p.wait()
                rc, st = 1, "TIMEOUT"
                with open(outname, "a") as fa:
                    fa.write("\n*** job %d exceeded its time limit (%s) ***\n" % (jid, fmt_secs(limit)))
        if rc < 0:
            rc, st = 128 - rc, "FAILED"
        write_json(os.path.join(state, "%d.json" % jid),
                   {"rc": rc, "state": st, "elapsed": time.time() - t0, "name": jname})
        print(jid if parsable else "Submitted batch job %d" % jid, flush=True)
        return 0

    if name == "sacct":
        jid, fmt, header = None, "JobID,JobName,State,ExitCode", True
        it = iter(range(len(argv)))
        for i in it:
            a = argv[i]
            if a in ("-j", "--jobs", "-o", "--format") and i + 1 < len(argv):
                v = argv[i + 1]
                next(it, None)
                if a in ("-j", "--jobs"):
                    jid = v
                else:
                    fmt = v
            elif a.startswith("--jobs=") or a.startswith("-j="):
                jid = a.split("=", 1)[1]
            elif a.startswith("--format=") or a.startswith("-o="):
                fmt = a.split("=", 1)[1]
            elif a in ("-n", "--noheader"):
                header = False
        info = read_json(os.path.join(state, "%s.json" % jid)) if jid else None
        if info is None:
            return 0
        cols = [c.split("%")[0] for c in fmt.split(",")]
        vals = {"jobid": str(jid), "jobname": info["name"], "state": info["state"],
                "exitcode": "%d:0" % info["rc"], "elapsed": fmt_secs(info["elapsed"])}
        if header:
            print(" ".join("%-12s" % c for c in cols))
        print(" ".join("%-12s" % vals.get(c.lower(), "") for c in cols))
        return 0
    return 1


def install_shims(run_dir, sub, names):
    d = os.path.join(run_dir, "shims", sub)
    os.makedirs(d, exist_ok=True)
    me = os.path.join(run_dir, "run_gpu_ci_slurm.py")
    for n in names:
        p = os.path.join(d, n)
        with open(p, "w") as f:
            f.write('#!/bin/sh\nexec "%s" "%s" --shim %s "$@"\n' % (sys.executable, me, n))
        os.chmod(p, 0o755)
    return d


# ----------------------------------------------------------------------------
# Summary
# ----------------------------------------------------------------------------

def write_summary(run_dir):
    meta = read_json(os.path.join(run_dir, "meta.json"), {})
    lines, rows = [], []
    overall_fail, overall_incomplete = False, False
    lines.append("HORSES3D-GPU CI in a single SLURM job")
    lines.append("=" * 72)
    for k in ("source", "commit", "local_changes", "created", "slurm_job", "node", "job_start", "job_end"):
        if meta.get(k):
            lines.append("%-14s %s" % (k.replace("_", " ") + ":", meta[k]))
    lines.append("")
    failed_list = []
    for name in meta.get("workflows", []):
        wdir = os.path.join(run_dir, name)
        plan = read_json(os.path.join(wdir, "plan.json"))
        if plan is None:
            continue
        state = read_json(os.path.join(wdir, "state.json"), {"results": {}})
        res = state["results"]
        counts = {"PASS": 0, "FAIL": 0, "SKIP": 0, "NOT RUN": 0}
        body = []
        for s in plan["steps"]:
            r = res.get(str(s["idx"]), {"status": "NOT RUN"})
            counts[r["status"]] = counts.get(r["status"], 0) + 1
            kind = "gpu" if s["gpu"] else ("login" if s["phase"] == "login" else "host")
            body.append("  %3d  %-7s %8s  %-5s  %s%s" % (
                s["idx"], r["status"], fmt_secs(r.get("secs")), kind, s["name"],
                ("   [%s]" % r["note"]) if r.get("note") else ""))
            rows.append([name, s["idx"], s["name"], kind, r["status"], fmt_secs(r.get("secs")),
                         r.get("note", ""), os.path.relpath(r["log"], run_dir) if r.get("log") else ""])
            if r["status"] == "FAIL":
                failed_list.append((name, s, r))
        gpu_tests = [s for s in plan["steps"] if s["gpu"] and s["selected"]]
        gpu_pass = sum(1 for s in gpu_tests if res.get(str(s["idx"]), {}).get("status") == "PASS")
        if counts["FAIL"]:
            verdict = "FAILED"
            overall_fail = True
        elif counts["NOT RUN"]:
            verdict = "INCOMPLETE"
            overall_incomplete = True
        else:
            verdict = "PASSED"
        lines.append("%s (%s): %s" % (plan["workflow_title"], plan["workflow_file"], verdict))
        lines.append("  GPU test steps passed: %d / %d    steps: %d pass, %d fail, %d skip, %d not run"
                     % (gpu_pass, len(gpu_tests), counts["PASS"], counts["FAIL"], counts["SKIP"], counts["NOT RUN"]))
        lines.append("    #  STATUS      TIME  KIND   STEP")
        lines.extend(body)
        lines.append("")
    if failed_list:
        lines.append("Failed steps (logs relative to %s):" % run_dir)
        for name, s, r in failed_list:
            lines.append("  [%s] %d %s -> %s" % (name, s["idx"], s["name"],
                                                os.path.relpath(r["log"], run_dir) if r.get("log") else r.get("note", "")))
        lines.append("")
    overall = "FAILED" if overall_fail else ("INCOMPLETE" if overall_incomplete else "PASSED")
    lines.insert(2, "%-14s %s" % ("RESULT:", overall))
    with open(os.path.join(run_dir, "summary.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    with open(os.path.join(run_dir, "summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["workflow", "step", "name", "kind", "status", "time", "note", "log"])
        w.writerows(rows)
    return overall


# ----------------------------------------------------------------------------
# Preparing the run (login node)
# ----------------------------------------------------------------------------

def make_workspace(source, ws, ref):
    """Copy of the repository at HEAD (plus uncommitted changes and untracked
    files) or at the given ref."""
    run(["git", "clone", "--quiet", "--no-checkout", source, ws])
    sha = out(["git", "-C", source, "rev-parse", ref or "HEAD"])
    run(["git", "-C", ws, "checkout", "--quiet", "--detach", sha])
    changes = ""
    if not ref:
        diff = subprocess.run(["git", "-C", source, "diff", "--binary", "HEAD"],
                              stdout=subprocess.PIPE, check=True).stdout
        if diff.strip():
            subprocess.run(["git", "-C", ws, "apply", "--whitespace=nowarn"], input=diff, check=True)
            changes = "uncommitted changes applied"
        untracked = out(["git", "-C", source, "ls-files", "-z", "--others", "--exclude-standard"]).split("\0")
        untracked = [u for u in untracked if u]
        for u in untracked:
            dst = os.path.join(ws, u)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(os.path.join(source, u), dst)
        if untracked:
            changes += ("; " if changes else "") + "%d untracked file(s) copied" % len(untracked)
    return sha, changes or "none"


def main_launch(args):
    source = os.path.abspath(args.source or out(["git", "rev-parse", "--show-toplevel"]))
    if not os.path.isdir(os.path.join(source, ".github", "workflows")):
        die("%s does not look like a clone of horses3d-gpu (no .github/workflows)" % source)
    if args.ref and subprocess.call(["git", "-C", source, "rev-parse", "--verify", "-q", args.ref],
                                    stdout=subprocess.DEVNULL) != 0:
        die("ref '%s' not found in %s (did you run git fetch?)" % (args.ref, source))
    sha = out(["git", "-C", source, "rev-parse", "--short", args.ref or "HEAD"])
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    run_dir = os.path.abspath(os.path.expanduser(args.workdir or os.path.join("~/horses-ci", "%s-%s" % (stamp, sha))))
    if os.path.exists(run_dir) and os.listdir(run_dir):
        die("run directory %s already exists and is not empty" % run_dir)
    os.makedirs(run_dir, exist_ok=True)
    me = os.path.join(run_dir, "run_gpu_ci_slurm.py")
    shutil.copy2(os.path.abspath(__file__), me)   # frozen copy used by the job
    yaml = import_yaml(os.path.abspath(os.path.expanduser(args.cache_dir)))

    names = [w.strip() for w in args.workflows.split(",") if w.strip()]
    meta = {"source": source, "created": now(), "workflows": [], "local_changes": ""}
    plans = []
    for name in names:
        wdir = os.path.join(run_dir, name)
        ws = os.path.join(wdir, "horses3d-gpu")
        os.makedirs(wdir)
        log("creating the copy of the repository for '%s' in %s" % (name, ws))
        full_sha, changes = make_workspace(source, ws, args.ref)
        meta["commit"] = full_sha + (" (%s)" % args.ref if args.ref else "")
        meta["local_changes"] = changes
        wf_rel = WORKFLOWS.get(name, name)
        wf_file = os.path.join(ws, wf_rel)
        if not os.path.exists(wf_file):
            die("workflow file %s not found" % wf_file)
        plan = build_plan(yaml, wf_file, ws, wdir, name, args.filter, args.login_steps, args.job_user)
        plan["github"] = args.github
        write_json(os.path.join(wdir, "plan.json"), plan)
        meta["workflows"].append(name)
        plans.append(plan)
        for w in plan["warnings"]:
            log("WARNING [%s]: %s" % (name, w))
    meta["github"] = args.github
    write_json(os.path.join(run_dir, "meta.json"), meta)
    write_summary(run_dir)

    common_shims = install_shims(run_dir, "common", COMMON_SHIMS)
    shim_dir = install_shims(run_dir, "slurm", SHIM_NAMES)
    ok_plans = []
    for plan in plans:
        runner = Runner(plan, "login", common_shim_dir=common_shims)
        runner.execute()
        if runner.setup_ok():
            ok_plans.append(plan)
        else:
            log("the setup steps of '%s' failed (see summary.txt): its tests will not be queued" % plan["name"])
    write_summary(run_dir)
    if not ok_plans:
        log("nothing to submit. Summary: %s" % os.path.join(run_dir, "summary.txt"))
        if args.github:
            github_report(run_dir)
        return 1

    # resources: the largest request of the workflows' own sbatch scripts
    res = {"gpus": 1, "ntasks": 1, "mem_mb": 0, "partition": None}
    total_min = 0
    for p in ok_plans:
        r = p["resources"]
        res["gpus"] = max(res["gpus"], r["gpus"])
        res["ntasks"] = max(res["ntasks"], r["ntasks"])
        res["mem_mb"] = max(res["mem_mb"], r["mem_mb"])
        res["partition"] = res["partition"] or r["partition"]
        total_min += p["job_timeout_min"] or 120
    gpus = args.gpus or res["gpus"]
    ntasks = args.ntasks or max(res["ntasks"], 1)
    mem = args.mem or ("%dM" % res["mem_mb"] if res["mem_mb"] else "32G")
    partition = args.partition or res["partition"] or "gpu"
    tlimit = args.time or "%02d:%02d:00" % (total_min // 60, total_min % 60)

    job_script = os.path.join(run_dir, "job.sbatch")
    with open(job_script, "w") as f:
        f.write("#!/bin/bash -l\n")
        f.write("#SBATCH --job-name=%s\n" % args.job_name)
        f.write("#SBATCH --partition=%s\n" % partition)
        f.write("#SBATCH --gres=gpu:%d\n" % gpus)
        f.write("#SBATCH --ntasks=%d\n" % ntasks)
        f.write("#SBATCH --mem=%s\n" % mem)
        f.write("#SBATCH --time=%s\n" % tlimit)
        f.write("#SBATCH --output=%s/job-%%j.out\n" % run_dir)
        f.write("#SBATCH --signal=B:TERM@120\n")
        f.write("\n# Generated by run_gpu_ci_slurm.py: runs the test steps of the GPU CI\n")
        f.write("# workflows one after the other in this allocation.\n")
        f.write('exec "%s" "%s" --execute "%s" --shim-dir "%s" --common-shim-dir "%s" %s\n' % (
            sys.executable if not args.python else args.python, me, run_dir, shim_dir, common_shims,
            " ".join(p["name"] for p in ok_plans)))
    log("job script: %s  (partition %s, %d GPU(s), %d task(s), mem %s, time %s)"
        % (job_script, partition, gpus, ntasks, mem, tlimit))
    if args.no_submit:
        log("--no-submit: submit it yourself with:  sbatch %s" % job_script)
        return 0
    sbatch_cmd = ["sbatch", "--parsable"]
    if args.job_user:
        # the job runs as another account (the CI runs as root and the tests as
        # the cluster account): hand it the run directory, as the workflows do
        log("handing %s to %s" % (run_dir, args.job_user))
        run(["chown", "-R", "%s:" % args.job_user, run_dir])
        sbatch_cmd.append("--uid=%s" % args.job_user)
    jid = out(sbatch_cmd + args.sbatch_arg + [job_script]).split(";")[0]
    # re-read: the job may already have started and written to meta.json
    meta = read_json(os.path.join(run_dir, "meta.json"), meta)
    meta["slurm_job"] = jid
    write_json(os.path.join(run_dir, "meta.json"), meta)
    write_summary(run_dir)
    log("submitted SLURM job %s" % jid)
    log("follow it with:   tail -f %s/job-%s.out" % (run_dir, jid))
    log("summary (updated after every step):   %s/summary.txt" % run_dir)
    if not args.wait:
        return 0
    rc = wait_for_job(run_dir, jid, args.max_queue_wait, args.poll)
    overall = console_report(run_dir)
    if args.github:
        github_report(run_dir)
    log("RESULT: %s" % overall)
    return 0 if (rc == 0 and overall == "PASSED") else 1


# ----------------------------------------------------------------------------
# Waiting for the job (--wait) and reporting to GitHub Actions (--github)
# ----------------------------------------------------------------------------

def wait_for_job(run_dir, jid, max_queue_wait, poll):
    """Wait until the job leaves the queue, streaming its output. Cancel the job
    if this process is interrupted (e.g. the GitHub run is cancelled or times
    out) or if it stays pending longer than max_queue_wait (SLURM time format).
    Returns 0 if the job ended normally, 1 otherwise."""
    def cancel(signum, frame):
        log("interrupted (signal %d): cancelling SLURM job %s" % (signum, jid))
        subprocess.call(["scancel", jid])
        write_summary(run_dir)
        if read_json(os.path.join(run_dir, "meta.json"), {}).get("github"):
            github_report(run_dir)
        sys.exit(1)
    signal.signal(signal.SIGTERM, cancel)
    signal.signal(signal.SIGINT, cancel)

    queue_limit = slurm_time_to_secs(max_queue_wait) if max_queue_wait else None
    outfile = os.path.join(run_dir, "job-%s.out" % jid)
    pos, t0, started, last_report = 0, time.time(), False, 0
    while True:
        state = subprocess.run(["squeue", "-h", "-j", jid, "-o", "%T|%r|%M"], stdout=subprocess.PIPE,
                               stderr=subprocess.DEVNULL, universal_newlines=True).stdout.strip()
        if os.path.exists(outfile):     # stream what the job has written so far
            with open(outfile, errors="replace") as f:
                f.seek(pos)
                chunk = f.read()
                pos = f.tell()
            if chunk:
                sys.stdout.write(chunk)
                sys.stdout.flush()
        if not state:
            break
        st = state.split("|")[0]
        if st != "PENDING" and not started:
            started = True
            log("job %s is %s (waited %s in the queue)" % (jid, st, fmt_secs(time.time() - t0)))
        if not started:
            if time.time() - last_report >= 300:
                last_report = time.time()
                log("job %s pending for %s: %s" % (jid, fmt_secs(time.time() - t0), state))
            if queue_limit and time.time() - t0 > queue_limit:
                log("job %s still pending after %s: cancelling it" % (jid, max_queue_wait))
                subprocess.call(["scancel", jid])
                meta = read_json(os.path.join(run_dir, "meta.json"), {})
                meta["queue_timeout"] = "still pending after %s, cancelled" % max_queue_wait
                write_json(os.path.join(run_dir, "meta.json"), meta)
                return 1
        time.sleep(poll)
    acct = subprocess.run(["sacct", "-n", "-X", "-j", jid, "-o", "State,ExitCode,Elapsed"],
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                          universal_newlines=True).stdout.strip()
    log("job %s is no longer in the queue: %s" % (jid, acct or "(no accounting information)"))
    return 0 if acct.startswith("COMPLETED") else 1


def gh_escape(text, prop=False):
    text = str(text).replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    if prop:
        text = text.replace(":", "%3A").replace(",", "%2C")
    return text


def md_cell(text):
    return str(text).replace("|", "\\|").replace("\n", " ")


ICONS = {"PASS": "✅", "FAIL": "❌", "SKIP": "⏭️", "NOT RUN": "⏸️"}
VERDICT_ICONS = {"PASSED": "✅", "FAILED": "❌", "INCOMPLETE": "⚠️"}


def fmt_short(s):
    """1h 02m / 3m 07s / 12s"""
    if s is None:
        return ""
    s = int(round(s))
    if s >= 3600:
        return "%dh %02dm" % (s // 3600, (s % 3600) // 60)
    if s >= 60:
        return "%dm %02ds" % (s // 60, s % 60)
    return "%ds" % s


def collect_results(run_dir):
    """Results of every workflow of the run, for the reports."""
    meta = read_json(os.path.join(run_dir, "meta.json"), {})
    wfs = []
    for name in meta.get("workflows", []):
        plan = read_json(os.path.join(run_dir, name, "plan.json"))
        if plan is None:
            continue
        res = read_json(os.path.join(run_dir, name, "state.json"), {"results": {}})["results"]
        counts = {"PASS": 0, "FAIL": 0, "SKIP": 0, "NOT RUN": 0}
        gpu = {"PASS": 0, "FAIL": 0, "SKIP": 0, "NOT RUN": 0}
        steps, secs = [], 0
        for s in plan["steps"]:
            r = res.get(str(s["idx"]), {"status": "NOT RUN"})
            counts[r["status"]] = counts.get(r["status"], 0) + 1
            if s["gpu"] and s["selected"]:
                gpu[r["status"]] = gpu.get(r["status"], 0) + 1
            secs += r.get("secs") or 0
            steps.append((s, r))
        verdict = "FAILED" if counts["FAIL"] else ("INCOMPLETE" if counts["NOT RUN"] else "PASSED")
        wfs.append({"name": name, "plan": plan, "steps": steps, "counts": counts, "gpu": gpu,
                    "gpu_total": sum(gpu.values()), "verdict": verdict, "secs": secs})
    return meta, wfs


def gpu_matrix(wfs):
    """GPU test steps by name, with the result of each workflow: [(name, {wf: (step, result)})]."""
    order, cells = [], {}
    for wf in wfs:
        for s, r in wf["steps"]:
            if s["gpu"] and s["selected"]:
                if s["name"] not in cells:
                    order.append(s["name"])
                    cells[s["name"]] = {}
                cells[s["name"]][wf["name"]] = (s, r)
    return [(n, cells[n]) for n in order]


def progress_bar(gpu, width=10, cells=("🟩", "🟥", "⬜", "⬜")):
    total = sum(gpu.values())
    if not total:
        return ""
    keys = ("PASS", "FAIL", "SKIP", "NOT RUN")
    n = [int(round(width * gpu[k] / float(total))) for k in keys]
    for k in range(len(keys)):      # at least one cell for a non-zero count
        if gpu[keys[k]] and not n[k]:
            n[k] = 1
    while sum(n) > width:
        n[n.index(max(n))] -= 1
    while sum(n) < width:
        n[0 if gpu["PASS"] else 1] += 1
    return "".join(c * k for c, k in zip(cells, n))


def pct(a, b):
    return "%d %%" % int(round(100.0 * a / b)) if b else "-"


def github_report(run_dir):
    """Result page in $GITHUB_STEP_SUMMARY and an error annotation per failed step."""
    overall = write_summary(run_dir)
    meta, wfs = collect_results(run_dir)
    log_of = lambda r: os.path.relpath(r["log"], run_dir) if r.get("log") else ""
    tot_pass = sum(wf["gpu"]["PASS"] for wf in wfs)
    tot = sum(wf["gpu_total"] for wf in wfs)

    md = ["# %s GPU CI: %s" % (VERDICT_ICONS.get(overall, "⚠️"), overall), ""]
    md.append("> **%d / %d** GPU tests passed (%s)" % (tot_pass, tot, pct(tot_pass, tot)))
    info = []
    if meta.get("commit"):
        info.append("commit `%s`" % md_cell(str(meta["commit"])[:10]))
    if meta.get("slurm_job"):
        info.append("SLURM job `%s`" % md_cell(meta["slurm_job"]) +
                    (" on `%s`" % md_cell(meta["node"]) if meta.get("node") else ""))
    if meta.get("job_start"):
        info.append("%s → %s" % (md_cell(meta["job_start"]), md_cell(meta.get("job_end", "…"))))
    if info:
        md += [">", "> " + " · ".join(info)]
    if meta.get("queue_timeout"):
        md += ["", "> [!WARNING]", "> The job was not run: %s." % md_cell(meta["queue_timeout"])]
    md.append("")

    md += ["| Workflow | Result | GPU tests | | ✅ | ❌ | ⏭️ | ⏸️ |",
           "|:--|:--|--:|:--|--:|--:|--:|--:|"]
    for wf in wfs:
        g = wf["gpu"]
        md.append("| **%s** | %s %s | **%d**&nbsp;/&nbsp;%d | %s&nbsp;%s | %d | %d | %d | %d |" % (
            md_cell(wf["plan"]["workflow_title"]), VERDICT_ICONS[wf["verdict"]], wf["verdict"],
            g["PASS"], wf["gpu_total"], progress_bar(g), pct(g["PASS"], wf["gpu_total"]).replace(" ", "&nbsp;"),
            g["PASS"], g["FAIL"], g["SKIP"], g["NOT RUN"]))
    md += ["", "<sub>✅ passed · ❌ failed · ⏭️ skipped · ⏸️ not run · — not in this workflow</sub>", ""]

    # failed steps, grouped by name across workflows
    failed, seen = [], {}
    for wf in wfs:
        for s, r in wf["steps"]:
            if r["status"] == "FAIL":
                if s["name"] not in seen:
                    seen[s["name"]] = []
                    failed.append(s["name"])
                seen[s["name"]].append((wf, s, r))
                print("::error title=%s::%s" % (
                    gh_escape("GPU CI %s: %s" % (wf["name"], s["name"]), prop=True),
                    gh_escape("%s (log: %s in the gpu-ci-logs artifact)" % (
                        r.get("note") or "failed", log_of(r) or "-"))), flush=True)
    names = [wf["name"] for wf in wfs]
    if failed:
        md += ["## ❌ Failed steps (%d)" % len(failed), "",
               "| Step | " + " | ".join(names) + " | Note / log |",
               "|:--|" + ":-:|" * len(names) + ":--|"]
        for n in failed:
            by_wf = dict((wf["name"], (s, r)) for wf, s, r in seen[n])
            cells = []
            for w in names:
                wf = next(x for x in wfs if x["name"] == w)
                st = by_wf.get(w)
                if st is None:      # failed elsewhere: show what happened here
                    st = next(((s, r) for s, r in wf["steps"] if s["name"] == n), None)
                cells.append(ICONS[st[1]["status"]] if st else "—")
            notes = "<br>".join("%s`%s`" % (("%s: " % md_cell(r["note"])) if r.get("note") else "", md_cell(log_of(r)))
                                for wf, s, r in seen[n] if r.get("note") or r.get("log"))
            md.append("| %s | %s | %s |" % (md_cell(n), " | ".join(cells), notes))
        md.append("")

    # all GPU tests side by side
    matrix = gpu_matrix(wfs)
    if matrix:
        md += ["<details%s><summary><b>🧪 GPU tests (%d / %d passed)</b></summary>" % (
            "" if failed else " open", tot_pass, tot), "",
               "| Test | " + " | ".join(names) + " |", "|:--|" + ":--|" * len(names)]
        for n, cells in matrix:
            row = []
            for w in names:
                if w in cells:
                    s, r = cells[w]
                    row.append("%s %s" % (ICONS[r["status"]], fmt_short(r.get("secs"))))
                else:
                    row.append("—")
            md.append("| %s | %s |" % (md_cell(n), " | ".join(row)))
        md += ["", "</details>", ""]

    for wf in wfs:
        md += ["<details><summary>All steps of %s (%s)</summary>" % (
            md_cell(wf["plan"]["workflow_title"]), fmt_short(wf["secs"])), "",
               "| # | | Time | Kind | Step | Note |", "|--:|:-:|--:|:--|:--|:--|"]
        for s, r in wf["steps"]:
            kind = "GPU" if s["gpu"] else ("login" if s["phase"] == "login" else "host")
            md.append("| %d | %s | %s | %s | %s | %s |" % (
                s["idx"], ICONS[r["status"]], fmt_short(r.get("secs")), kind,
                md_cell(s["name"]), md_cell(r.get("note", ""))))
        md += ["", "</details>", ""]

    path = os.environ.get("GITHUB_STEP_SUMMARY")
    if path:
        with open(path, "a") as f:
            f.write("\n".join(md) + "\n")
    else:
        log("GITHUB_STEP_SUMMARY is not set; the summary would be:\n" + "\n".join(md))
    return overall


def console_report(run_dir, color=None):
    """Colour summary for the end of the log (ANSI colours are shown by GitHub Actions and terminals)."""
    if color is None:
        color = sys.stdout.isatty() or bool(os.environ.get("GITHUB_ACTIONS"))
    def c(code, text):
        return "\033[%sm%s\033[0m" % (code, text) if color else text
    STY = {"PASS": ("32", "✔ PASS"), "FAIL": ("1;31", "✘ FAIL"), "SKIP": ("90", "– SKIP"), "NOT RUN": ("33", "· N/R ")}
    VST = {"PASSED": "1;32", "FAILED": "1;31", "INCOMPLETE": "1;33"}
    overall = write_summary(run_dir)
    meta, wfs = collect_results(run_dir)
    tot_pass = sum(wf["gpu"]["PASS"] for wf in wfs)
    tot = sum(wf["gpu_total"] for wf in wfs)
    matrix = gpu_matrix(wfs)
    names = [wf["name"] for wf in wfs]
    nw = min(48, max([len(n) for n, _ in matrix] or [8]))
    W = max(78, nw + 2 + 18 * len(names))
    out_ = ["", c("1", "═" * W),
            c("1", "  HORSES3D-GPU CI  ") + c(VST.get(overall, "1"), " %s " % overall) +
            "   %d / %d GPU tests passed (%s)" % (tot_pass, tot, pct(tot_pass, tot))]
    info = []
    for k in ("commit", "slurm_job", "node"):
        if meta.get(k):
            info.append("%s %s" % (k.replace("_", " "), str(meta[k])[:12] if k == "commit" else meta[k]))
    if info:
        out_.append(c("90", "  " + " · ".join(info)))
    if meta.get("queue_timeout"):
        out_.append(c("1;33", "  job not run: " + meta["queue_timeout"]))
    out_.append(c("1", "═" * W))
    width = 30
    for wf in wfs:
        g, t = wf["gpu"], wf["gpu_total"]
        n_p = int(round(width * g["PASS"] / float(t))) if t else 0
        n_f = int(round(width * g["FAIL"] / float(t))) if t else 0
        if g["FAIL"] and not n_f:
            n_f = 1
        n_p = min(n_p, width - n_f)
        bar = c("32", "█" * n_p) + c("31", "█" * n_f) + c("90", "░" * (width - n_p - n_f))
        out_.append("  %-10s %s  %3d / %-3d  %s  %s" % (
            wf["name"], bar, g["PASS"], t, c(VST[wf["verdict"]], "%-10s" % wf["verdict"]),
            c("90", fmt_short(wf["secs"]))))
    if any(r["status"] != "NOT RUN" for _, cells in matrix for _, r in cells.values()):
        out_ += ["", c("1", "  %-*s  %s" % (nw, "GPU test", "  ".join("%-16s" % n for n in names)))]
        out_.append(c("90", "  " + "─" * (W - 2)))
        for n, cells in matrix:
            row = []
            for w in names:
                if w in cells:
                    r = cells[w][1]
                    code, txt = STY[r["status"]]
                    row.append(c(code, txt) + " %-9s" % fmt_short(r.get("secs")))
                else:
                    row.append(c("90", "%-16s" % "—"))
            label = n if len(n) <= nw else n[:nw - 1] + "…"
            out_.append("  %-*s  %s" % (nw, label, "  ".join(row)))
    failed = [(wf, s, r) for wf in wfs for s, r in wf["steps"] if r["status"] == "FAIL"]
    if failed:
        out_ += ["", c("1;31", "  Failed steps (%d):" % len(failed))]
        for wf, s, r in failed:
            out_.append("  %s [%s] %s%s" % (c("1;31", "✘"), wf["name"], s["name"],
                                            c("90", "  → " + (os.path.relpath(r["log"], run_dir) if r.get("log")
                                                             else r.get("note", "")))))
    out_ += [c("1", "═" * W), ""]
    print("\n".join(out_), flush=True)
    return overall


def main_execute(run_dir, shim_dir, common_shims, names):
    meta = read_json(os.path.join(run_dir, "meta.json"), {})
    meta["node"] = socket.gethostname()
    meta["job_start"] = now()
    meta["slurm_job"] = os.environ.get("SLURM_JOB_ID", meta.get("slurm_job", ""))
    write_json(os.path.join(run_dir, "meta.json"), meta)
    os.environ.pop("SLURM_EXPORT_ENV", None)
    # check that the stand-ins win over the real SLURM commands in login shells
    penv = dict(os.environ, PATH=shim_dir + os.pathsep + os.environ.get("PATH", ""))
    probe = subprocess.run(["bash", "-l", "-c", "type -P sacct"], env=penv,
                           stdout=subprocess.PIPE, universal_newlines=True).stdout.strip()
    if not probe.startswith(shim_dir):
        log("WARNING: the login profile resets PATH ('sacct' resolves to %s, not to the stand-in in %s);"
            " the test runner may query the real sacct" % (probe, shim_dir))
    all_ok = True
    for name in names:
        plan = read_json(os.path.join(run_dir, name, "plan.json"))
        ok = Runner(plan, "job", shim_dir=shim_dir, common_shim_dir=common_shims).execute()
        all_ok = all_ok and ok
    meta = read_json(os.path.join(run_dir, "meta.json"), {})
    meta["job_end"] = now()
    write_json(os.path.join(run_dir, "meta.json"), meta)
    overall = write_summary(run_dir)
    log("RESULT: %s   summary: %s" % (overall, os.path.join(run_dir, "summary.txt")))
    print(open(os.path.join(run_dir, "summary.txt")).read())
    return 0 if all_ok else 1


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "--shim":
        sys.exit(shim_main(sys.argv[2], sys.argv[3:]))
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workflows", default="serial,parallel",
                    help="comma-separated: serial, parallel, or paths of workflow files (default: serial,parallel)")
    ap.add_argument("--source", help="clone of horses3d-gpu to test (default: the git repository of the current directory)")
    ap.add_argument("--ref", help="branch/tag/commit to test instead of HEAD + local changes")
    ap.add_argument("--workdir", help="run directory (default: ~/horses-ci/<date>-<commit>)")
    ap.add_argument("--filter", help="regex: only run the test-phase steps whose name matches")
    ap.add_argument("--time", help="time limit of the job (default: sum of the workflows' timeout-minutes)")
    ap.add_argument("--partition", help="SLURM partition (default: the one in the workflows, i.e. gpu)")
    ap.add_argument("--gpus", type=int, help="number of GPUs (default: the largest --gres in the workflows)")
    ap.add_argument("--ntasks", type=int, help="number of tasks (default: the largest --ntasks in the workflows)")
    ap.add_argument("--mem", help="memory (default: the largest --mem in the workflows)")
    ap.add_argument("--job-name", default="horses-gpu-ci")
    ap.add_argument("--sbatch-arg", action="append", default=[], help="extra sbatch argument (repeatable), e.g. --sbatch-arg=--mail-type=END")
    ap.add_argument("--python", help="python3 to use on the compute node (default: the one running this script)")
    ap.add_argument("--no-submit", action="store_true", help="prepare and write job.sbatch, but do not submit it")
    ap.add_argument("--wait", action="store_true",
                    help="stay until the job ends, streaming its output; cancel it if interrupted. "
                         "Exit code 0 only if every step passed")
    ap.add_argument("--max-queue-wait", metavar="TIME",
                    help="with --wait: cancel the job if it is still pending after TIME (SLURM format, e.g. 8:00:00)")
    ap.add_argument("--poll", type=int, default=30, help=argparse.SUPPRESS)
    ap.add_argument("--github", action="store_true",
                    help="GitHub Actions output: log groups per step, result table in $GITHUB_STEP_SUMMARY, "
                         "an error annotation per failed step")
    ap.add_argument("--job-user", metavar="ACCOUNT",
                    help="run the job as ACCOUNT (sbatch --uid, after chown of the run directory); "
                         "only for the CI runner, which runs as root")
    ap.add_argument("--cache-dir", default="~/.cache/run_gpu_ci_slurm",
                    help="where PyYAML is installed if missing (default: ~/.cache/run_gpu_ci_slurm)")
    ap.add_argument("--login-steps", default=r"^(Build|Generate)\b",
                    help="regex: steps after the setup that do not use the GPU and also run on the login node "
                         "before submitting (default: '^(Build|Generate)\\b'; '' to run them in the job, in CI order)")
    ap.add_argument("--execute", metavar="RUN_DIR", help=argparse.SUPPRESS)
    ap.add_argument("--shim-dir", help=argparse.SUPPRESS)
    ap.add_argument("--common-shim-dir", help=argparse.SUPPRESS)
    ap.add_argument("names", nargs="*", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.execute:
        sys.exit(main_execute(args.execute, args.shim_dir, args.common_shim_dir, args.names))
    sys.exit(main_launch(args))


if __name__ == "__main__":
    main()
