#!/usr/bin/env python3
"""Compare the kernel timers of a CPU run and a GPU run of HORSES3D.

Reads the kernel_timers_rank<N>.txt files written by a TIMERS=YES build
and prints a table of the right-hand-side (RHS) cost per time step, split
by region, for both runs, with the GPU speedup of each region.

    python3 kernel_timers_table.py --cpu cpu/kernel_timers_rank0.txt \
                                   --gpu gpu/kernel_timers_rank0.txt [--latex]

Either --cpu or --gpu may be left out. Several files may be given per
option (for example three repeats); their per-step times are averaged and
the spread (max - min) is reported.
"""
import argparse
import statistics
import sys

NAME_WIDTH = 48

# Rows of the table, in order: (label, list of regions added together).
# Region names are those written by src/libs/foundation/KernelTimers.f90.
ROWS = [
    ("Prolongation to faces + BC states", ["Prolongation to faces + BC states"]),
    ("BR1: local gradients",              ["BR1: local gradients"]),
    ("BR1: lifting",                      ["BR1: lifting"]),
    ("Viscosity (elements + faces)",      ["Viscosity (elements + faces)"]),
    ("Volume integral + split fluxes",    ["Volume integral (split fluxes, fused)"]),
    ("Face fluxes (Riemann + BR1 viscous)", ["Face fluxes (Riemann + BR1 viscous)"]),
    ("Surface integral",                  ["Surface integral"]),
    ("MPI faces",                         ["MPI faces (fluxes + surface integral)"]),
    ("Sources + other",                   ["Source terms + final sync",
                                           "RHS not covered by the regions above"]),
]
RHS = "RHS: ComputeTimeDerivative (total)"
LOOP = "Time loop (total)"
OUTSIDE = "Time loop outside RHS (RK update, monitors, I/O)"


def read_timers(path):
    """Return ({region: seconds per step}, {region: calls}, header dict)."""
    per_step, calls, header = {}, {}, {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                if ":" in line:
                    key, _, value = line[1:].partition(":")
                    header[key.strip()] = value.strip()
                continue
            if not line.strip():
                continue
            name = line[:NAME_WIDTH].strip()
            fields = line[NAME_WIDTH:].split()
            if len(fields) < 4:
                continue
            calls[name] = int(fields[0])
            per_step[name] = float(fields[2])
    if RHS not in per_step:
        sys.exit(f"{path}: no '{RHS}' line; is this a kernel_timers file?")
    return per_step, calls, header


def summarize(paths):
    """Average the per-step time of each row over several files."""
    runs = [read_timers(p) for p in paths]
    out = {}
    for label, regions in ROWS + [(RHS, [RHS]), (OUTSIDE, [OUTSIDE]), (LOOP, [LOOP])]:
        values = [sum(r[0].get(reg, 0.0) for reg in regions) for r in runs]
        out[label] = (statistics.mean(values), max(values) - min(values))
    return out, runs[0][1], runs[0][2]


def fmt_time(x):
    return f"{x * 1e3:9.3f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpu", nargs="+", default=[], help="kernel timer file(s) of the CPU run")
    ap.add_argument("--gpu", nargs="+", default=[], help="kernel timer file(s) of the GPU run")
    ap.add_argument("--latex", action="store_true", help="also print a LaTeX tabular")
    args = ap.parse_args()
    if not args.cpu and not args.gpu:
        ap.error("give --cpu and/or --gpu")

    runs = {}
    for kind in ("cpu", "gpu"):
        paths = getattr(args, kind)
        if paths:
            runs[kind] = summarize(paths)
            _, calls, header = runs[kind]
            print(f"{kind.upper()}: {', '.join(paths)}  ({header.get('build', '?')}, "
                  f"{header.get('time steps', '?')} steps, {calls.get(RHS, '?')} RHS evaluations)")
    print()

    kinds = list(runs)
    head = f"{'Region':48s}"
    for k in kinds:
        head += f" {k.upper() + ' ms/step':>13s} {'%RHS':>6s}"
    if len(kinds) == 2:
        head += f" {'speedup':>8s}"
    print(head)
    print("-" * len(head))

    def row(label, show_pct=True):
        line = f"{label:48s}"
        for k in kinds:
            t, _ = runs[k][0][label]
            rhs, _ = runs[k][0][RHS]
            pct = f"{100 * t / rhs:6.1f}" if show_pct and rhs > 0 else f"{'':6s}"
            line += f" {fmt_time(t):>13s} {pct}"
        if len(kinds) == 2:
            tc, tg = runs["cpu"][0][label][0], runs["gpu"][0][label][0]
            line += f" {tc / tg:8.1f}" if tg > 0 else f" {'-':>8s}"
        print(line)

    for label, _ in ROWS:
        row(label)
    print("-" * len(head))
    row(RHS)
    row(OUTSIDE, show_pct=False)
    row(LOOP, show_pct=False)

    spreads = {k: max(v[1] / v[0] if v[0] > 0 else 0.0 for v in runs[k][0].values()) for k in kinds}
    for k in kinds:
        if len(getattr(args, k)) > 1:
            print(f"\n{k.upper()}: largest (max - min) / mean over the repeats: {100 * spreads[k]:.1f} %")

    if args.latex:
        print("\n% --- LaTeX ---")
        cols = "l" + "rr" * len(kinds) + ("r" if len(kinds) == 2 else "")
        print(f"\\begin{{tabular}}{{{cols}}}")
        print("\\hline")
        h = "Region"
        for k in kinds:
            h += f" & {k.upper()} [ms/step] & [\\%]"
        if len(kinds) == 2:
            h += " & Speedup"
        print(h + " \\\\")
        print("\\hline")

        def latex_row(label, show_pct=True):
            line = label.replace("&", "\\&").replace("%", "\\%")
            for k in kinds:
                t, _ = runs[k][0][label]
                rhs, _ = runs[k][0][RHS]
                line += f" & {t * 1e3:.3f} & " + (f"{100 * t / rhs:.1f}" if show_pct and rhs > 0 else "")
            if len(kinds) == 2:
                tc, tg = runs["cpu"][0][label][0], runs["gpu"][0][label][0]
                line += f" & {tc / tg:.1f}" if tg > 0 else " & --"
            print(line + " \\\\")

        for label, _ in ROWS:
            latex_row(label)
        print("\\hline")
        latex_row(RHS)
        print("\\hline")
        print("\\end{tabular}")


if __name__ == "__main__":
    main()
