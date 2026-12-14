#!/usr/bin/env python3
#
#  Checks the LES variables exported by horses2plt against the data of the
#  solution and statistics files, recomputed here independently.
#
#  Usage:
#     ./check_les.py stats    FILE.stats.hsol FILE.tec TOLERANCE
#           kres, ksgs, TKEratio and mu_sgs of a statistics file with the SGS
#           averages (averaging = ..., sgs). Uses the Favre averages if the file
#           stores them, the Reynolds ones otherwise, as horses2plt.
#     ./check_les.py solution FILE.hsol FILE.tec TOLERANCE
#           rho, mu_ns, mu_sgs and ksgs = (mu_sgs/(rho L_s))^2 of a solution file
#           saved with "save les with solution" (FILE.tec must be dimensionless).
#     ./check_les.py strip    FILE.hsol OLD.hsol
#           Writes the solution file as older versions did, without L_s (the
#           LES block then only holds mu and mu_sgs).
#
#  Every variable found in FILE.tec is compared with the maximum absolute
#  difference scaled with the maximum absolute value of the variable.
#
import struct
import sys

import numpy as np

SIZEOF_INT, SIZEOF_RP = 4, 8
HEADER_SIZE = 128 + 4 * SIZEOF_INT + SIZEOF_RP + 6 * SIZEOF_RP + SIZEOF_INT   # POS_INIT_DATA - 1
NCONS, NGRAD3, NREYNOLDS, NFAVRE, NSGS, NLES = 5, 15, 9, 6, 3, 3


def read_elements(fileName):
    """Elements of a solution/statistics file: (nvars of the first array, values per point, list of
    (byte position of the data, points, shape)). The values per point are found walking the file
    until it ends at the 4-byte terminator."""
    data = open(fileName, "rb").read()
    noOfElements = struct.unpack_from("<i", data, 128 + 2 * SIZEOF_INT)[0]
    nvars = struct.unpack_from("<5i", data, HEADER_SIZE)[1]
    for perPoint in range(nvars, 200):
        pos, elements = HEADER_SIZE, []
        for _ in range(noOfElements):
            if pos + 5 * SIZEOF_INT > len(data):
                break
            rank, n0, n1, n2, n3 = struct.unpack_from("<5i", data, pos)
            if rank != 4 or n0 != nvars:
                break
            elements.append((pos + 5 * SIZEOF_INT, n1 * n2 * n3, (n1, n2, n3)))
            pos += 5 * SIZEOF_INT + perPoint * n1 * n2 * n3 * SIZEOF_RP
        else:
            if len(data) - pos == SIZEOF_INT:
                return data, nvars, perPoint, elements
    sys.exit(f"FAILED: could not find the element layout of {fileName}")


def blocks(data, elements, sizes):
    """Per array of each element (sizes: its number of variables), the values of all the points,
    in the order horses2plt writes them."""
    out = [[] for _ in sizes]
    for start, npts, (n1, n2, n3) in elements:
        offset = start
        for b, rows in enumerate(sizes):
            a = np.frombuffer(data, "<f8", rows * npts, offset).reshape((n3, n2, n1, rows))
            out[b].append(a.reshape(npts, rows))          # point index: i fastest, then j, k
            offset += rows * npts * SIZEOF_RP
    return [np.concatenate(o).T for o in out]            # (rows, points)


def read_tec(fileName):
    names, rows = None, []
    with open(fileName) as f:
        for line in f:
            if line.startswith("VARIABLES"):
                names = [v.strip().strip('"') for v in line.split("=", 1)[1].split(",")]
            elif line.startswith(("TITLE", "ZONE")):
                continue
            else:
                values = line.split()
                if names and len(values) == len(names):
                    rows.append([float(v) for v in values])
    return names, np.array(rows)


def compare(tecFile, reference, tol):
    names, tec = read_tec(tecFile)
    failed, checked = False, 0
    for var, ref in reference.items():
        if var not in names:
            continue
        checked += 1
        res = tec[:, names.index(var)]
        if res.shape != ref.shape:
            sys.exit(f"FAILED: {tecFile} has {res.size} points, expected {ref.size}")
        scale = np.abs(ref).max()
        relDiff = np.abs(res - ref).max() / scale if scale > 0.0 else np.abs(res).max()
        ok = relDiff <= tol and np.isfinite(res).all()
        failed = failed or not ok
        print(f"{var:>10s}: max rel diff = {relDiff:.3e}  range [{ref.min():.4e}, {ref.max():.4e}]  "
              f"[{'OK' if ok else 'FAILED'}]")
    if checked == 0:
        sys.exit(f"FAILED: none of {list(reference)} found in {tecFile}")
    if failed:
        sys.exit(f"FAILED: {tecFile} (tolerance {tol:.1e})")
    print(f"OK: {tecFile} ({checked} variables, tolerance {tol:.1e})")


def check_stats(statsFile, tecFile, tol):
    data, nvars, perPoint, elements = read_elements(statsFile)
    nReynolds = NREYNOLDS if nvars == NREYNOLDS else 0
    extra = perPoint - nReynolds - NCONS - NSGS                      # Favre and gradients
    layouts = {0: (0, 0), NFAVRE: (NFAVRE, 0), NGRAD3: (0, NGRAD3), NFAVRE + NGRAD3: (NFAVRE, NGRAD3)}
    if extra not in layouts:
        sys.exit(f"FAILED: {statsFile} has no SGS averages ({perPoint} values per point)")
    nFavre, nGrad = layouts[extra]
    # Arrays of each element: [Reynolds] Q [Favre] [<U_x> <U_y> <U_z>] SGS (the SGS block is one array)
    names = ["R"] * (nReynolds > 0) + ["Q"] + ["F"] * (nFavre > 0) + ["Gx", "Gy", "Gz"] * (nGrad > 0) + ["S"]
    sizes = [nReynolds] * (nReynolds > 0) + [NCONS] + [NFAVRE] * (nFavre > 0) + [NCONS] * 3 * (nGrad > 0) + [NSGS]
    b = dict(zip(names, blocks(data, elements, sizes)))
    Q, S = b["Q"], b["S"]
    if nFavre:
        # Favre: kres = 1/2 <rho u_i'' u_i''>/<rho>, with <rho u_i'' u_i''> = <rho u_i u_i> - <rho u_i>^2/<rho>
        F, rho = b["F"], Q[0]
        kres = 0.5 * sum(F[i] - Q[1 + i] ** 2 / rho for i in range(3)) / rho
        ktot = 0.5 * (F[0] + F[1] + F[2]) / rho
        ksgs = S[1] / rho
        route = "Favre"
    else:
        # Reynolds: kres = 1/2 (<u u> - <u>^2 + ...)
        R = b["R"]
        kres = 0.5 * sum(R[3 + i] - R[i] ** 2 for i in range(3))
        ktot = 0.5 * (R[3] + R[4] + R[5])
        ksgs = S[0]
        route = "Reynolds"
    kresPos, ksgsPos, ktot = np.maximum(kres, 0.0), np.maximum(ksgs, 0.0), np.maximum(ktot, 0.0)
    den = kresPos + ksgsPos
    ratio = np.where((den > 0.0) & (den > 1.0e-10 * ktot), kresPos / np.where(den > 0.0, den, 1.0), 1.0)
    print(f"{statsFile}: {route} averages, {len(elements)} elements")
    compare(tecFile, {"kres": kres, "ksgs": ksgs, "TKEratio": ratio, "mu_sgs": S[2]}, tol)


def solution_layout(fileName):
    data, nvars, perPoint, elements = read_elements(fileName)
    nGrad = perPoint - nvars - NLES
    if nvars != NCONS or nGrad not in (0, NGRAD3):
        sys.exit(f"FAILED: {fileName} is not a solution file with the LES data ({perPoint} values per point)")
    # Arrays of each element: Q [U_x U_y U_z] mu mu_sgs L_s (each LES variable is a separate array)
    return data, elements, [NCONS] + [NCONS] * 3 * (nGrad > 0) + [1] * NLES


def check_solution(solutionFile, tecFile, tol):
    data, elements, sizes = solution_layout(solutionFile)
    b = blocks(data, elements, sizes)
    Q, mu, muSGS, LS = b[0], b[-3][0], b[-2][0], b[-1][0]
    if (LS <= 0.0).any():
        sys.exit(f"FAILED: {solutionFile} has L_s <= 0")
    ksgs = (muSGS / (Q[0] * LS)) ** 2
    print(f"{solutionFile}: {len(elements)} elements, L_s in [{LS.min():.4e}, {LS.max():.4e}]")
    compare(tecFile, {"rho": Q[0], "mu_ns": mu, "mu_sgs": muSGS, "ksgs": ksgs}, tol)


def strip_ls(solutionFile, oldFile):
    data, elements, sizes = solution_layout(solutionFile)
    perPoint = sum(sizes)
    with open(oldFile, "wb") as f:
        f.write(data[:HEADER_SIZE])
        for start, npts, _ in elements:
            f.write(data[start - 5 * SIZEOF_INT:start + (perPoint - 1) * npts * SIZEOF_RP])
        f.write(data[-SIZEOF_INT:])
    print(f"OK: {oldFile} written without L_s ({len(elements)} elements)")


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("stats", "solution", "strip"):
        sys.exit("Usage: check_les.py stats|solution FILE.hsol FILE.tec TOLERANCE, or strip FILE.hsol OLD.hsol")
    mode = sys.argv[1]
    if mode == "stats":
        check_stats(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    elif mode == "solution":
        check_solution(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    else:
        strip_ls(sys.argv[2], sys.argv[3])
