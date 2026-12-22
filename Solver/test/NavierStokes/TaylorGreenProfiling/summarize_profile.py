#!/usr/bin/env python3
"""Summarize a profile_case.sh results folder into <folder>/REPORT.md.

Usage: summarize_profile.py <results folder> [--out FILE]

Only the Python standard library is used. Every section is written on its own:
a file that is missing or in an unexpected format gives a note in its section,
not a failure of the whole report.
"""

import csv
import glob
import io
import math
import os
import re
import sqlite3
import sys
import traceback

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def read(path, default=""):
    try:
        with open(path, errors="replace") as f:
            return f.read()
    except OSError:
        return default


def read_tsv(path):
    text = read(path)
    if not text.strip():
        return []
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def read_csv(path, header_start=None):
    """Rows of a CSV file as dicts. header_start: first characters of the
    header line, to skip lines a tool printed before it."""
    lines = read(path).splitlines()
    if header_start:
        for i, line in enumerate(lines):
            if line.startswith(header_start):
                lines = lines[i:]
                break
        else:
            return []
    if not lines:
        return []
    return list(csv.DictReader(io.StringIO("\n".join(lines))))


def num(value):
    """A number from text such as '1,234.5', '6.1E+01' or '12'; None if not one."""
    if value is None:
        return None
    text = str(value).strip().replace(",", "")
    try:
        return float(text)
    except ValueError:
        return None


def fmt(value, digits=3):
    if value is None:
        return "-"
    if isinstance(value, float):
        if value == 0:
            return "0"
        if abs(value) >= 1e5 or abs(value) < 1e-3:
            return "%.*e" % (digits - 1, value)
        return ("%.*g" % (digits + 2, value))
    return str(value)


def md_table(headers, rows):
    def cell(x):
        return str(x).replace("|", "\\|").replace("\n", " ")
    out = ["| " + " | ".join(cell(h) for h in headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for r in rows:
        out.append("| " + " | ".join(cell(x) for x in r) + " |")
    return "\n".join(out)


def code(text):
    return "```\n" + text.rstrip() + "\n```"


def details(summary, body):
    return "<details><summary>%s</summary>\n\n%s\n\n</details>" % (summary, body)


def rel(path, root):
    return os.path.relpath(path, root)


# ---------------------------------------------------------------------------
# Sections
# ---------------------------------------------------------------------------


def sec_header(d):
    info = read(os.path.join(d, "info.txt"))
    keys = {}
    for line in info.splitlines():
        m = re.match(r"^(date|host|control|ranks|commit|branch|modified|slurm):\s+(.*)$", line)
        if m:
            keys[m.group(1)] = m.group(2)
    gpus = re.findall(r"^\d+, (.+?), (\d+) MiB, ([\d.]+),", info, re.M)
    counters = re.search(r"RmProfilingAdminOnly:\s*(\d)", info)
    versions = []
    for label, pat in (("compiler", r"^nvfortran .*"), ("Nsight Systems", r"^NVIDIA Nsight Systems version .*"),
                       ("Nsight Compute", r"^Version \d[\d.]* \(build.*"), ("MPI", r"^mpirun .*")):
        m = re.search(pat, info, re.M)
        if m:
            versions.append((label, m.group(0).strip()))
    rows = [[k, keys[k]] for k in ("date", "host", "control", "ranks", "commit", "branch", "slurm") if k in keys]
    if gpus:
        names = {}
        for name, mem, drv in gpus:
            names.setdefault((name, mem, drv), 0)
            names[(name, mem, drv)] += 1
        rows.append(["GPUs", "; ".join("%d x %s (%s MiB, driver %s)" % (n, k[0], k[1], k[2]) for k, n in names.items())])
    if counters:
        v = counters.group(1)
        rows.append(["GPU performance counters",
                     "all users (RmProfilingAdminOnly: 0)" if v == "0" else
                     "administrators only (RmProfilingAdminOnly: 1)"])
    for label, v in versions:
        rows.append([label, v])
    user = re.search(r"^runs as:\s+(.*)$", info, re.M)
    if user:
        rows.append(["runs as", user.group(1)])
    return md_table(["", ""], rows) if rows else "info.txt not found."


def sec_runs(d):
    steps = read_tsv(os.path.join(d, "steps.tsv"))
    if not steps:
        return "steps.tsv not found."
    solver_runs = [s for s in steps if not re.match(r"^(export|stats|analyze)", s.get("step", ""))]
    rows = [[s.get("step"), s.get("status"), s.get("start"), s.get("seconds")] for s in solver_runs]
    text = md_table(["run", "exit", "start", "seconds"], rows)
    failed = [s for s in steps if s.get("status") not in ("0", "dry-run")]
    if failed:
        text += "\n\n**Failed steps:** " + ", ".join("%s (exit %s)" % (s["step"], s["status"]) for s in failed)
        hints = []
        for s in failed:
            if s.get("status") == "124":
                hints.append("%s reached its time limit (see logs/%s_stacks.txt)" % (s["step"], s["step"]))
            if s.get("status") == "139":
                hints.append("%s: segmentation fault in the solver (see its rank logs)" % s["step"])
        if hints:
            text += "\n\n" + "\n".join("- " + h for h in hints)
    else:
        text += "\n\nAll steps exited with status 0."
    return text


SOLVER_PATTERNS = [
    ("NDOF", r"NDOF\s*=\s*([\d.]+)"),
    ("preprocessing_s", r"Preprocessing time:\s*([-+\d.Ee]+)"),
    ("simulation_s", r"Simulation elapsed time:\s*([-+\d.Ee]+)"),
    ("efficiency", r"Solver efficiency:\s*([-+\d.Ee]+)"),
]

RUN_NOTES = {
    "efficiency_run": "plain run",
    "efficiency_sampled": "plain run, nvidia-smi sampling every 0.5 s",
    "timeline": "Nsight Systems (time loop)",
    "acctime": "NVCOMPILER_ACC_TIME",
    "kernel": "Nsight Compute on rank 0",
    "memory": "Nsight Systems, whole run, OpenACC memory manager off",
    "gpumetrics": "Nsight Systems with GPU metrics",
}


def sec_timings(d):
    rows = []
    plain = []
    for log in sorted(glob.glob(os.path.join(d, "logs", "*_rank0.log"))):
        name = os.path.basename(log)[:-len("_rank0.log")]
        text = read(log)
        vals = {}
        for key, pat in SOLVER_PATTERNS:
            m = re.findall(pat, text)
            vals[key] = num(m[-1]) if m else None
        if all(vals[k] is None for k in ("simulation_s", "efficiency")):
            continue
        note = next((v for k, v in RUN_NOTES.items() if name.startswith(k)), "")
        rows.append([name, note, fmt(vals["preprocessing_s"]), fmt(vals["simulation_s"]), fmt(vals["efficiency"])])
        if name.startswith("efficiency_run") and vals["efficiency"] is not None:
            plain.append(vals)
    if not rows:
        return "No solver statistics in logs/*_rank0.log."
    ndof = None
    for log in glob.glob(os.path.join(d, "logs", "*_rank0.log")):
        m = re.findall(SOLVER_PATTERNS[0][1], read(log))
        if m:
            ndof = num(m[-1])
            break
    text = ("Problem size: %s DOF. Efficiency in seconds per million DOF and iteration "
            "(lower is better), from rank 0.\n\n" % ("{:,}".format(int(ndof)) if ndof else "unknown"))
    text += md_table(["run", "how", "preprocessing (s)", "time loop (s)", "efficiency"], rows)
    if plain:
        eff = sorted(v["efficiency"] for v in plain)
        sim = sorted(v["simulation_s"] for v in plain if v["simulation_s"] is not None)
        text += ("\n\n**Plain runs:** efficiency %s (best of %d), time loop %s s, preprocessing %s s."
                 % (fmt(eff[0]), len(eff), fmt(sim[0]) if sim else "-",
                    fmt(min(v["preprocessing_s"] for v in plain if v["preprocessing_s"] is not None))
                    if any(v["preprocessing_s"] is not None for v in plain) else "-"))
    return text


def sec_gpu_use(d):
    parts = []
    peak = read_tsv(os.path.join(d, "efficiency", "gpu_memory_peak.tsv"))
    if peak:
        parts.append(md_table(["GPU", "peak memory used (MiB)", "memory (MiB)"],
                              [[p.get("gpu"), p.get("peak_memory_used_MiB"), p.get("memory_total_MiB")]
                               for p in sorted(peak, key=lambda p: p.get("gpu", ""))]))
    for f in sorted(glob.glob(os.path.join(d, "efficiency", "nvidia-smi_*.csv"))):
        acc = {}
        order = []
        for line in read(f).splitlines()[1:]:
            p = [x.strip() for x in line.split(",")]
            if len(p) < 7 or not p[2].isdigit():
                continue
            key = (p[0][11:16], p[1])
            if key not in acc:
                acc[key] = [0, 0, 0.0, 0.0]
                order.append(key)
            a = acc[key]
            a[0] += 1
            a[1] = max(a[1], int(p[2]))
            a[2] += num(p[4]) or 0
            a[3] += num(p[6]) or 0
        if order:
            rows = [[k[0], k[1], acc[k][1], "%.0f" % (acc[k][2] / acc[k][0]), "%.0f" % (acc[k][3] / acc[k][0])]
                    for k in order]
            parts.append(details("Per-minute GPU memory and load: " + rel(f, d),
                                 md_table(["minute", "GPU", "max memory (MiB)", "mean load (%)", "mean power (W)"], rows)))
    return "\n\n".join(parts) if parts else "No nvidia-smi samples (efficiency mode not run)."


def gpu_limits(info):
    """Registers per SM, warps per SM, blocks per SM of the GPU, from info.txt."""
    regs = num((re.search(r"Registers per Block:\s*(\d+)", info) or [None, None])[1]) or 65536
    threads = num((re.search(r"Max Threads Per SMP:\s*(\d+)", info) or [None, None])[1]) or 2048
    cc = (re.search(r"Device Revision Number:\s*([\d.]+)", info) or [None, "9.0"])[1]
    blocks = {"7.0": 32, "7.5": 16, "8.0": 32, "8.6": 16, "8.7": 16, "8.9": 24, "9.0": 32}.get(cc, 32)
    return int(regs), int(threads // 32), blocks, cc


def occupancy(regs, block, limits):
    """Theoretical occupancy limited by registers and block size (shared memory ignored)."""
    regs_sm, warps_sm, blocks_sm, _ = limits
    if not regs or not block:
        return None
    warps_block = math.ceil(block / 32)
    regs_warp = math.ceil(regs * 32 / 256) * 256
    by_regs = regs_sm // (regs_warp * warps_block)
    n_blocks = min(by_regs, blocks_sm, warps_sm // warps_block)
    return 100.0 * n_blocks * warps_block / warps_sm


def sec_kernels(d):
    parts = []
    limits = gpu_limits(read(os.path.join(d, "info.txt")))
    for f in sorted(glob.glob(os.path.join(d, "timeline", "*_kernels.tsv"))):
        rows = read_tsv(f)
        if not rows:
            continue
        out = []
        for r in rows[:25]:
            block = num((r.get("block") or "").split("x")[0]) or None
            reg = num(r.get("registers"))
            occ = occupancy(int(reg) if reg else None, int(block) if block else None, limits)
            out.append([r.get("kernel"), r.get("launches"), r.get("total_ms"), r.get("share_%"), r.get("avg_us"),
                        r.get("grid"), r.get("block"), r.get("registers"),
                        "%.0f" % occ if occ is not None else "-",
                        r.get("spill_stores_B") or "-"])
        parts.append("**%s** (%d kernels; the first 25)\n\n" % (rel(f, d), len(rows)) +
                     md_table(["kernel", "launches", "total (ms)", "share (%)", "avg (us)", "grid", "block",
                               "registers", "occupancy limit (%)", "spill stores (B)"], out))
    if not parts:
        return "No kernel table (timeline mode not run or Nsight Systems trace missing)."
    parts.append("*Occupancy limit*: the most warps an SM can hold for this block size and register "
                 "count, as a share of %d warps (registers per SM %d, at most %d blocks per SM, "
                 "compute capability %s; shared memory not counted). The measured (achieved) "
                 "occupancy is in the Nsight Compute section." % (limits[1], limits[0], limits[2], limits[3]))
    return "\n\n".join(parts)


def plain_run(d):
    """Best efficiency and time loop of the plain runs, from logs/efficiency_run*_rank0.log."""
    best = None
    for log in glob.glob(os.path.join(d, "logs", "efficiency_run*_rank0.log")):
        text = read(log)
        vals = []
        for key in ("efficiency", "simulation_s"):
            m = re.findall(dict(SOLVER_PATTERNS)[key], text)
            vals.append(num(m[-1]) if m else None)
        if vals[0] is not None and (best is None or vals[0] < best[0]):
            best = vals
    return best or [None, None]


def sec_regcaps(d):
    """The same case built with other limits of registers per thread: <folder>/regs_<limit>."""
    folders = {int(m.group(1)): p for p in glob.glob(os.path.join(d, "regs_*"))
               for m in [re.match(r"^regs_(\d+)$", os.path.basename(p))] if m}
    if not folders:
        return None
    main_cap = int(num(read(os.path.join(d, "regcap.txt"), "128")) or 128)
    folders[main_cap] = d
    caps = sorted(folders)
    limits = gpu_limits(read(os.path.join(d, "info.txt")))
    kernels = {}
    for cap in caps:
        kernels[cap] = {r["kernel"]: r for r in read_tsv(os.path.join(folders[cap], "timeline", "tgv_rank0_kernels.tsv"))
                        if num(r.get("total_ms")) is not None}

    def change(new, old):
        return "%+.1f %%" % (100.0 * (new - old) / old) if new is not None and old else "-"

    base_eff = plain_run(d)[0]
    base_total = sum(num(r["total_ms"]) for r in kernels[main_cap].values())
    rows = []
    for cap in caps:
        eff, sim = plain_run(folders[cap])
        total = sum(num(r["total_ms"]) for r in kernels[cap].values())
        rows.append(["%d%s" % (cap, " (normal build)" if cap == main_cap else ""), fmt(sim), fmt(eff),
                     change(eff, base_eff), "%.1f" % total if total else "-",
                     change(total or None, base_total),
                     sum(1 for r in kernels[cap].values() if num(r.get("spill_stores_B")))])
    parts = ["The same case built with other limits of registers per thread (GPU_MAXREGCOUNT). A lower limit lets "
             "more threads run at once but can make a kernel spill registers to memory. Changes are against the "
             "normal build; negative is faster.\n\n" +
             md_table(["limit", "time loop (s)", "efficiency", "change", "GPU kernels, rank 0 (ms)", "change",
                       "kernels that spill"], rows)]
    if not kernels[main_cap]:
        return parts[0] + "\n\nNo kernel table of the normal build to compare with."
    names = sorted(kernels[main_cap], key=lambda k: -num(kernels[main_cap][k]["total_ms"]))
    rows = []
    best_total = 0.0
    for k in names:
        base = num(kernels[main_cap][k]["total_ms"])
        times = {c: num(kernels[c][k]["total_ms"]) for c in caps if k in kernels[c]}
        best = min(times, key=lambda c: times[c])
        best_total += times[best]
        if len(rows) >= 25:
            continue
        row = [k, "%.1f" % (100.0 * base / base_total)]
        for c in caps:
            r = kernels[c].get(k)
            if not r:
                row.append("-")
                continue
            regs, block = num(r.get("registers")), num((r.get("block") or "").split("x")[0])
            occ = occupancy(int(regs), int(block), limits) if regs and block else None
            spill = num(r.get("spill_stores_B"))
            row.append("%s us; %s regs%s%s%s" % (r.get("avg_us"), r.get("registers"),
                                                 ", occ. <= %.0f %%" % occ if occ is not None else "",
                                                 ", spills %d B" % spill if spill else "",
                                                 "" if c == main_cap else " (%s)" % change(times[c], base)))
        rows.append(row + [best])
    parts.append("**Average time per launch of every kernel** (rank 0, time loop; the first 25 of %d)\n\n" % len(names) +
                 md_table(["kernel", "share (%)"] + [str(c) for c in caps] + ["fastest limit"], rows))
    if base_total:
        parts.append("With the fastest limit for each kernel, the kernels would take %.1f ms instead of %.1f ms (%s). "
                     "Differences of a few percent can be noise." % (best_total, base_total, change(best_total, base_total)))
    return "\n\n".join(parts)


def nsys_csv_table(path, limit=15, drop=("Med (ns)", "StdDev (ns)", "Med (MB)", "StdDev (MB)")):
    rows = read_csv(path)
    if not rows:
        return None
    headers = [h for h in rows[0].keys() if h not in drop]
    return md_table(headers, [[r.get(h, "") for h in headers] for r in rows[:limit]])


def sec_timeline(d):
    parts = []
    for rank_file in sorted(glob.glob(os.path.join(d, "timeline", "tgv_rank*.nsys-rep"))):
        base = rank_file[:-len(".nsys-rep")]
        rank = os.path.basename(base)
        sub = []
        for report, title, limit in (("cuda_gpu_mem_time_sum", "Transfers by time", 10),
                                     ("cuda_gpu_mem_size_sum", "Transfers by size", 10),
                                     ("cuda_api_sum", "CUDA API (host side)", 10),
                                     ("openacc_sum", "OpenACC regions (host side)", 20),
                                     ("mpi_event_sum", "MPI", 10)):
            t = nsys_csv_table(base + "_" + report + ".csv", limit)
            if t:
                sub.append("*%s*\n\n%s" % (title, t))
        analyze = read(base + "_analyze.txt")
        if analyze.strip():
            keep = [l for l in analyze.splitlines() if not l.startswith("Processing [")]
            sub.append(details("GPU idle gaps and low-utilization periods (nsys analyze)", code("\n".join(keep))))
        if sub:
            parts.append("#### %s\n\n%s" % (rank, "\n\n".join(sub)))
    return "\n\n".join(parts) if parts else "No Nsight Systems timeline."


def parse_acc_time(text):
    """Kernels from the NVCOMPILER_ACC_TIME summary: (file, routine, line, launches, device total us, grid, block)."""
    out = []
    file = routine = None
    line = launches = grid = block = None
    for raw in text.splitlines():
        if re.match(r"^/\S+\.[fF]\w*$", raw.strip()) and not raw.startswith(" "):
            file = os.path.basename(raw.strip())
            continue
        m = re.match(r"^\s{1,3}(\S+)\s+NVIDIA\s+devicenum=(\d+)", raw)
        if m:
            routine = m.group(1)
            continue
        m = re.match(r"^\s+(\d+): kernel launched ([\d,]+) times", raw)
        if m:
            line, launches = m.group(1), int(num(m.group(2)))
            grid = block = None
            continue
        m = re.search(r"grid: \[([^\]]*)\]\s+block: \[([^\]]*)\]", raw)
        if m:
            grid, block = m.group(1), m.group(2)
            continue
        m = re.search(r"device time\(us\): total=([\d,]+)", raw)
        if m and line is not None:
            out.append((file, routine, line, launches, num(m.group(1)), grid, block))
            line = None
    return out


def sec_acctime(d):
    parts = []
    for log in sorted(glob.glob(os.path.join(d, "logs", "acctime_rank*.log"))):
        text = read(log)
        kernels = parse_acc_time(text)
        if kernels:
            total = sum(k[4] for k in kernels) or 1
            kernels.sort(key=lambda k: -k[4])
            rows = [[k[0], k[1], k[2], k[3], "%.1f" % (k[4] / 1000), "%.1f" % (100 * k[4] / total), k[5] or "", k[6] or ""]
                    for k in kernels[:25]]
            parts.append("**%s** (whole run, set-up included; %d kernels, the 25 longest shown)\n\n" % (rel(log, d), len(kernels))
                         + md_table(["file", "routine", "line", "launches", "device time (ms)", "share (%)", "grid", "block"], rows))
        else:
            reason = "no NVCOMPILER_ACC_TIME summary"
            if "MPI_Init" in text or "orte_init" in text:
                reason += " (MPI failed to start)"
            parts.append("**%s**: %s.\n\n%s" % (rel(log, d), reason,
                                                details("last lines", code("\n".join(text.splitlines()[-25:])))))
    return "\n\n".join(parts) if parts else "OpenACC timer not run."


NCU_METRICS = [
    ("speed of light", "Duration"),
    ("speed of light", "Compute (SM) Throughput"),
    ("speed of light", "Memory Throughput"),
    ("speed of light", "DRAM Throughput"),
    ("speed of light", "L1/TEX Cache Throughput"),
    ("speed of light", "L2 Cache Throughput"),
    ("memory workload", "Memory Throughput"),
    ("memory workload", "L1/TEX Hit Rate"),
    ("memory workload", "L2 Hit Rate"),
    ("memory workload", "Mem Busy"),
    ("compute workload", "Executed Ipc Active"),
    ("compute workload", "Issue Slots Busy"),
    ("launch", "Registers Per Thread"),
    ("launch", "Block Size"),
    ("launch", "Grid Size"),
    ("launch", "Waves Per SM"),
    ("occupancy", "Theoretical Occupancy"),
    ("occupancy", "Achieved Occupancy"),
    ("occupancy", "Block Limit Registers"),
    ("occupancy", "Block Limit Shared Mem"),
    ("scheduler", "No Eligible"),
    ("scheduler", "Eligible Warps Per Scheduler"),
    ("warp state", "Warp Cycles Per Issued Instruction"),
    ("warp state", "Avg. Active Threads Per Warp"),
]


def sec_ncu(d):
    kernels = read_tsv(os.path.join(d, "kernels", "kernels.tsv"))
    reports = sorted(glob.glob(os.path.join(d, "kernels", "k*_details.csv")),
                     key=lambda p: int(re.search(r"k(\d+)_details", p).group(1)))
    if not reports:
        reasons = []
        for log in sorted(glob.glob(os.path.join(d, "logs", "kernel*_rank0.log"))):
            t = read(log)
            if "ERR_NVGPUCTRPERM" in t:
                reasons.append("%s: no permission for the GPU performance counters (ERR_NVGPUCTRPERM)" % rel(log, d))
            elif "No kernels were profiled" in t:
                reasons.append("%s: Nsight Compute found no matching kernel launch" % rel(log, d))
        if not kernels:
            return "Nsight Compute not run."
        return "No Nsight Compute report.\n\n" + "\n".join("- " + r for r in reasons or ["see logs/kernel*_rank0.log"])
    names = {k.get("index"): k.get("kernel") for k in kernels}
    columns = []
    rules = []
    texts = []
    for rep in reports:
        idx = re.search(r"k(\d+)_details", rep).group(1)
        rows = read_csv(rep, header_start='"ID"')
        values = {}
        for want_sec, want_name in NCU_METRICS:
            for r in rows:
                if r.get("Metric Name") == want_name and want_sec in (r.get("Section Name") or "").lower():
                    unit = (r.get("Metric Unit") or "").strip()
                    values[(want_sec, want_name)] = (r.get("Metric Value") or "").strip() + (" " + unit if unit else "")
                    break
        columns.append(("k%s" % idx, values))
        seen = set()
        for r in rows:
            desc = (r.get("Rule Description") or "").strip()
            if desc and desc not in seen:
                seen.add(desc)
                speedup = (r.get("Estimated Speedup") or "").strip()
                rules.append(["k%s" % idx, r.get("Rule Type") or "", r.get("Section Name") or "",
                              (speedup + " %") if speedup else "", desc])
        txt = read(rep.replace("_details.csv", "_details.txt"))
        if txt.strip():
            texts.append(details("Nsight Compute details of k%s: %s" % (idx, names.get(idx, "")), code(txt)))
    parts = [md_table(["k", "kernel"], [["k" + str(k.get("index")), k.get("kernel")] for k in kernels])]
    rows = []
    for want_sec, want_name in NCU_METRICS:
        vals = [c[1].get((want_sec, want_name), "-") for c in columns]
        if any(v != "-" for v in vals):
            rows.append(["%s (%s)" % (want_name, want_sec)] + vals)
    parts.append(md_table(["metric"] + [c[0] for c in columns], rows) if rows else
                 "The details CSV files had none of the expected metrics: see the text details below.")
    if rules:
        parts.append("**Nsight Compute findings** (rules; estimated speedup where Nsight Compute gives one)\n\n" +
                     md_table(["k", "type", "section", "est. speedup", "finding"], rules))
    parts.extend(texts)
    return "\n\n".join(parts)


def sec_memory(d):
    parts = []
    for rep in sorted(glob.glob(os.path.join(d, "memory", "tgv_mem_rank*.nsys-rep"))):
        base = rep[:-len(".nsys-rep")]
        sub = []
        for report, title, limit in (("cuda_gpu_mem_size_sum", "Transfers by size, whole run", 10),
                                     ("cuda_gpu_mem_time_sum", "Transfers by time, whole run", 10),
                                     ("cuda_api_sum", "CUDA API, whole run", 12)):
            t = nsys_csv_table(base + "_" + report + ".csv", limit)
            if t:
                sub.append("*%s*\n\n%s" % (title, t))
        parts.append("#### %s\n\n%s" % (os.path.basename(base), "\n\n".join(sub) if sub else
                                         "Report recorded, no tables (export or stats failed)."))
    if not parts:
        return "No memory report."
    parts.append("The GPU memory graph over time is in memory/*.nsys-rep (open in the Nsight Systems GUI, "
                 "row 'CUDA memory usage').")
    return "\n\n".join(parts)


def sec_gpumetrics(d):
    db = os.path.join(d, "gpumetrics", "tgv_gpumetrics.sqlite")
    if not os.path.exists(db):
        log = read(os.path.join(d, "logs", "gpumetrics_nsys.log"))
        if "ERR_NVGPUCTRPERM" in log or "Insufficient privilege" in log:
            return "No GPU metrics: no permission for the GPU performance counters (ERR_NVGPUCTRPERM)."
        return "No GPU metrics report." + ("\n\n" + details("nsys output", code(log[-3000:])) if log.strip() else "")
    con = sqlite3.connect(db)
    tables = {r[0] for r in con.execute("select name from sqlite_master where type='table'")}
    if "GPU_METRICS" not in tables or "TARGET_INFO_GPU_METRICS" not in tables:
        return "The GPU metrics database has no GPU_METRICS tables (tables: %s)." % ", ".join(sorted(tables))
    cg = {r[1] for r in con.execute("pragma table_info(GPU_METRICS)")}
    ct = {r[1] for r in con.execute("pragma table_info(TARGET_INFO_GPU_METRICS)")}
    by_type = "typeId" in cg and "typeId" in ct
    info = "(select distinct %s metricId, metricName from TARGET_INFO_GPU_METRICS)" % ("typeId," if by_type else "")
    join = "g.metricId = t.metricId" + (" and g.typeId = t.typeId" if by_type else "")
    gpu = "g.typeId" if "typeId" in cg else "''"
    rows = con.execute("select %s, t.metricName, count(*), avg(g.value), max(g.value) from GPU_METRICS g "
                       "join %s t on %s group by 1, 2 order by 1, 2" % (gpu, info, join)).fetchall()
    con.close()
    if not rows:
        return "The GPU metrics database has no samples."
    return ("Mean and maximum of every metric over the recorded range (the time loop), per GPU "
            "(typeId: one per GPU).\n\n" +
            md_table(["GPU (typeId)", "metric", "samples", "mean", "max"],
                     [[r[0], r[1], r[2], fmt(r[3]), fmt(r[4])] for r in rows]))


def sec_stacks(d):
    files = sorted(glob.glob(os.path.join(d, "logs", "*_stacks.txt")))
    if not files:
        return "No run reached its time limit."
    return "\n\n".join(details(rel(f, d), code(read(f)[:20000])) for f in files)


def sec_files(d):
    reps = sorted(glob.glob(os.path.join(d, "**", "*.nsys-rep"), recursive=True) +
                  glob.glob(os.path.join(d, "**", "*.ncu-rep"), recursive=True))
    if not reps:
        return "No reports."
    return ("Open with Nsight Systems (`nsys-ui`) and Nsight Compute (`ncu-ui`):\n\n" +
            "\n".join("- `%s` (%.0f MB)" % (rel(r, d), os.path.getsize(r) / 1e6) for r in reps))


SECTIONS = [
    ("Run", sec_header),
    ("Runs and exit status", sec_runs),
    ("Solver timings", sec_timings),
    ("GPU memory and load (nvidia-smi)", sec_gpu_use),
    ("Kernels of the time loop (Nsight Systems)", sec_kernels),
    ("Limit of registers per thread", sec_regcaps),
    ("Transfers, CUDA API, OpenACC, MPI (Nsight Systems, time loop)", sec_timeline),
    ("OpenACC timer (NVCOMPILER_ACC_TIME)", sec_acctime),
    ("Kernel metrics (Nsight Compute)", sec_ncu),
    ("Whole run: transfers and memory (Nsight Systems)", sec_memory),
    ("GPU hardware metrics (Nsight Systems)", sec_gpumetrics),
    ("Runs that reached their time limit", sec_stacks),
    ("Report files", sec_files),
]


def main(argv):
    if len(argv) < 2 or argv[1] in ("-h", "--help"):
        print(__doc__)
        return 0 if len(argv) >= 2 else 1
    d = os.path.abspath(argv[1])
    out = os.path.join(d, "REPORT.md")
    if "--out" in argv:
        out = argv[argv.index("--out") + 1]
    if not os.path.isdir(d):
        print("Not a folder: %s" % d, file=sys.stderr)
        return 1
    parts = ["# HORSES3D GPU profile: %s" % os.path.basename(d)]
    for title, func in SECTIONS:
        try:
            body = func(d)
        except Exception:
            body = "Could not write this section:\n\n" + code(traceback.format_exc())
        if body is not None:   # None: a section that does not apply to this run
            parts.append("## %s\n\n%s" % (title, body))
    with open(out, "w") as f:
        f.write("\n\n".join(parts) + "\n")
    print("wrote %s" % out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
