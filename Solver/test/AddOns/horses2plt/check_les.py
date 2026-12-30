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
#  Only the Python standard library is used (no numpy in the CI runners).
#
import math
import struct
import sys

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
    in the order horses2plt writes them: blocks[array][variable][point]."""
    out = [[[] for _ in range(rows)] for rows in sizes]
    for start, npts, _ in elements:
        offset = start
        for b, rows in enumerate(sizes):
            # Fortran order (variable, i, j, k): the variable runs fastest, then the point (i, j, k)
            values = struct.unpack_from(f"<{rows * npts}d", data, offset)
            for r in range(rows):
                out[b][r].extend(values[r::rows])
            offset += rows * npts * SIZEOF_RP
    return out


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
    return names, rows


def compare(tecFile, reference, tol):
    names, tec = read_tec(tecFile)
    failed, checked = False, 0
    for var, ref in reference.items():
        if var not in names:
            continue
        checked += 1
        col = names.index(var)
        res = [row[col] for row in tec]
        if len(res) != len(ref):
            sys.exit(f"FAILED: {tecFile} has {len(res)} points, expected {len(ref)}")
        scale = max(abs(v) for v in ref)
        diff = max(abs(a - b) for a, b in zip(res, ref))
        relDiff = diff / scale if scale > 0.0 else max(abs(v) for v in res)
        ok = relDiff <= tol and all(math.isfinite(v) for v in res)
        failed = failed or not ok
        print(f"{var:>10s}: max rel diff = {relDiff:.3e}  range [{min(ref):.4e}, {max(ref):.4e}]  "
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
    n = len(Q[0])
    if nFavre:
        # Favre: kres = 1/2 <rho u_i'' u_i''>/<rho>, with <rho u_i'' u_i''> = <rho u_i u_i> - <rho u_i>^2/<rho>
        F, rho = b["F"], Q[0]
        kres = [0.5 * sum(F[i][p] - Q[1 + i][p] ** 2 / rho[p] for i in range(3)) / rho[p] for p in range(n)]
        ktot = [0.5 * (F[0][p] + F[1][p] + F[2][p]) / rho[p] for p in range(n)]
        ksgs = [S[1][p] / rho[p] for p in range(n)]
        route = "Favre"
    else:
        # Reynolds: kres = 1/2 (<u u> - <u>^2 + ...)
        R = b["R"]
        kres = [0.5 * sum(R[3 + i][p] - R[i][p] ** 2 for i in range(3)) for p in range(n)]
        ktot = [0.5 * (R[3][p] + R[4][p] + R[5][p]) for p in range(n)]
        ksgs = list(S[0])
        route = "Reynolds"
    ratio = []
    for kr, ks, kt in zip(kres, ksgs, ktot):
        kr, ks, kt = max(kr, 0.0), max(ks, 0.0), max(kt, 0.0)
        den = kr + ks
        ratio.append(kr / den if (den > 0.0 and den > 1.0e-10 * kt) else 1.0)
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
    if min(LS) <= 0.0:
        sys.exit(f"FAILED: {solutionFile} has L_s <= 0")
    ksgs = [(m / (r * l)) ** 2 for m, r, l in zip(muSGS, Q[0], LS)]
    print(f"{solutionFile}: {len(elements)} elements, L_s in [{min(LS):.4e}, {max(LS):.4e}]")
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
