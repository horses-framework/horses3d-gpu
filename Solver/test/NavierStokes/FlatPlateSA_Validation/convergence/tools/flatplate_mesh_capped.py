#!/usr/bin/env python3
"""(Copy of horses3d-meshes/flat-plate/generate_flat_plate_mesh.py with capped stretching:
--plate-growth/--dx-max and --normal-growth/--dy-max.)

Structured mesh of the 2D zero-pressure-gradient flat plate (HORSES3D SpecMesh format).

Domain of the NASA TMR flat plate (also Lodares et al., JCP 455 (2022) 110998, Sec. 7.3):
x in [-1/3, 2], y in [0, 1] (y is wall normal), one element in z. The no-slip plate starts
at x = 0; upstream of it the bottom boundary is a symmetry (free-slip) plane.

The mesh is stretched geometrically towards the wall and towards the leading edge. The
first cell height can be given directly (--dy-wall) or computed from a target y+:

  --yplus-lgl Y --order N  : y+ = Y at the first Legendre-Gauss-Lobatto node above the
                             wall for polynomial order N (wall-resolved meshes).
  --yplus-cell Y           : y+ = Y at the top of the first cell, which is where the wall
                             model takes its matching state (wall-modeled meshes).

y+ = y u_tau Re is estimated with the turbulent flat-plate correlation
cf = 0.0592 Re_x^(-1/5), u_tau = sqrt(cf/2) (lengths and velocities scaled with the
plate length and the free-stream velocity), at x = --x-ref. It is only an estimate
to size the mesh: check the y+ of the converged solution.

Only the Python standard library is needed.

Element axes: xi = x, eta = y, zeta = z. SpecMesh face order: front (eta = 0),
back (eta = 1), bottom (zeta = 0), right (xi = 1), top (zeta = 1), left (xi = 0).
"""
import argparse
import math


def lgl_first_node_fraction(N):
    """Distance of the first interior LGL node to the element end, as a fraction of the
    element size ((1 + xi_1)/2, xi_1 the second LGL node in [-1, 1]). For N = 1 the
    first node above the wall is the other end of the element (fraction 1)."""
    if N <= 1:
        return 1.0

    def legendre(n, x):
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        return p1 if n >= 1 else p0

    def dlegendre(n, x):
        return n * (x * legendre(n, x) - legendre(n - 1, x)) / (x * x - 1.0)

    # interior LGL nodes are the roots of P'_N; the smallest one, by Newton from the
    # Chebyshev-Gauss-Lobatto guess
    x = -math.cos(math.pi / N)
    for _ in range(100):
        h = 1e-7
        f = dlegendre(N, x)
        df = (dlegendre(N, x + h) - dlegendre(N, x - h)) / (2 * h)
        dx = f / df
        x -= dx
        if abs(dx) < 1e-15:
            break
    return 0.5 * (1.0 + x)


def utau(x, re):
    rex = max(x, 1e-6) * re
    return math.sqrt(0.5 * 0.0592 * rex ** (-0.2))


def growth_ratio(first, length, n):
    """r such that first * (1 + r + ... + r^(n-1)) = length."""
    if abs(first * n - length) < 1e-14 * length:
        return 1.0
    lo, hi = (1.0 + 1e-14, 10.0) if first * n < length else (1e-6, 1.0 - 1e-14)
    for _ in range(300):
        r = 0.5 * (lo + hi)
        s = first * (r ** n - 1.0) / (r - 1.0)
        if (s < length) == (first * n < length):
            lo = r
        else:
            hi = r
    return 0.5 * (lo + hi)


def capped(x0, x1, first, growth, hmax):
    """Cells from x0 to x1: first cell `first`, geometric growth `growth` until the size reaches
    `hmax`, then uniform. The sizes are scaled at the end so that the last point is x1."""
    length = abs(x1 - x0); sizes = []; h = first
    while sum(sizes) < length:
        sizes.append(h); h = min(h * growth, hmax)
    # absorb the overshoot: drop the last cell if it is small and rescale the uniform part
    total = sum(sizes)
    if len(sizes) > 1 and (total - length) > 0.5 * sizes[-1]:
        sizes.pop(); total = sum(sizes)
    k = next((i for i, s_ in enumerate(sizes) if s_ >= hmax), len(sizes) - 1)
    head = sum(sizes[:k]); tail = sum(sizes[k:])
    if tail > 0:
        f = (length - head) / tail; sizes = sizes[:k] + [s_ * f for s_ in sizes[k:]]
    else:
        sizes = [s_ * length / total for s_ in sizes]
    sign = 1.0 if x1 > x0 else -1.0
    pts = [x0]
    for s_ in sizes:
        pts.append(pts[-1] + sign * s_)
    pts[-1] = x1
    return pts


def stretched(x0, x1, n, first):
    """n cells from x0 to x1, first cell (at x0) of size `first`, geometric growth."""
    length = abs(x1 - x0)
    r = growth_ratio(first, length, n)
    sign = 1.0 if x1 > x0 else -1.0
    pts, h, x = [x0], first, x0
    for _ in range(n):
        x += sign * h
        pts.append(x)
        h *= r
    pts[-1] = x1
    return pts, r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-o', '--output', default='flatplate.mesh', help='output file (default: %(default)s)')
    ap.add_argument('--n-upstream', type=int, default=8, help='elements upstream of the plate, x < 0 (default: %(default)s)')
    ap.add_argument('--n-plate', type=int, default=26, help='elements along the plate (default: %(default)s)')
    ap.add_argument('--n-normal', type=int, default=24, help='elements in the wall-normal direction (default: %(default)s)')
    ap.add_argument('--dx-le', type=float, default=2e-3, help='element size at the leading edge (default: %(default)s)')
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--dy-wall', type=float, help='first cell height')
    g.add_argument('--yplus-lgl', type=float, help='target y+ at the first LGL node (needs --order)')
    g.add_argument('--yplus-cell', type=float, help='target y+ at the top of the first cell (wall-model matching point)')
    ap.add_argument('--order', type=int, default=4, help='polynomial order N for the LGL y+ (default: %(default)s)')
    ap.add_argument('--re', type=float, default=5e6, help='Reynolds number per unit length (default: %(default)s)')
    ap.add_argument('--x-ref', type=float, default=0.1,
                    help='x where the target y+ is met (y+ is lower downstream; default: %(default)s)')
    ap.add_argument('--plate-growth', type=float, default=None,
                    help='with --dx-max: geometric growth along the plate until --dx-max (replaces --n-plate)')
    ap.add_argument('--dx-max', type=float, default=None, help='maximum element length along the plate')
    ap.add_argument('--normal-growth', type=float, default=None,
                    help='with --dy-max: wall-normal growth until --dy-max (replaces --n-normal)')
    ap.add_argument('--dy-max', type=float, default=None, help='maximum wall-normal element size')
    ap.add_argument('--dz', type=float, default=0.01, help='span (default: %(default)s)')
    a = ap.parse_args()

    frac = lgl_first_node_fraction(a.order)
    ut = utau(a.x_ref, a.re)
    if a.dy_wall is not None:
        dy = a.dy_wall
    elif a.yplus_lgl is not None:
        dy = a.yplus_lgl / (a.re * ut * frac)
    else:
        dy = a.yplus_cell / (a.re * ut)

    xu, ru = stretched(0.0, -1.0 / 3.0, a.n_upstream, a.dx_le)
    if a.dx_max is not None:
        xp, rp = capped(0.0, 2.0, a.dx_le, a.plate_growth, a.dx_max), a.plate_growth
    else:
        xp, rp = stretched(0.0, 2.0, a.n_plate, a.dx_le)
    xs = sorted(xu[1:]) + xp
    if a.dy_max is not None:
        ys, ry = capped(0.0, 1.0, dy, a.normal_growth, a.dy_max), a.normal_growth
    else:
        ys, ry = stretched(0.0, 1.0, a.n_normal, dy)
    zs = [0.0, a.dz]
    nx, ny = len(xs), len(ys)
    i_le = xs.index(0.0)

    def nid(i, j, k):
        return 1 + i + nx * (j + ny * k)

    with open(a.output, 'w') as f:
        f.write(f'{nx * ny * 2} {(nx - 1) * (ny - 1)} 1\n')
        for k in range(2):
            for j in range(ny):
                for i in range(nx):
                    f.write(f'{xs[i]:.16e} {ys[j]:.16e} {zs[k]:.16e}\n')
        for j in range(ny - 1):
            for i in range(nx - 1):
                c = [nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0),
                     nid(i, j, 1), nid(i + 1, j, 1), nid(i + 1, j + 1, 1), nid(i, j + 1, 1)]
                front = '---'
                if j == 0:
                    front = 'NoSlipAdiabaticWall' if i >= i_le else 'ReflectiveWall'
                names = [front, 'Top' if j == ny - 2 else '---', 'Front',
                         'Outlet' if i == nx - 2 else '---', 'Back', 'Inlet' if i == 0 else '---']
                f.write(' '.join(map(str, c)) + '\n0 0 0 0 0 0\n' + ' '.join(names) + '\n')

    print(f'{a.output}: {nx - 1} x {ny - 1} x 1 = {(nx - 1) * (ny - 1)} elements')
    print(f'  growth ratios: plate {rp:.4f}, upstream {ru:.4f}, wall normal {ry:.4f}')
    print(f'  first cell height {dy:.4e}; first LGL node (N = {a.order}) at {frac:.4f} of it')
    print('  estimated y+ (cf = 0.0592 Re_x^-0.2):')
    print('        x   first LGL node   top of first cell')
    for x in (0.01, 0.05, 0.1, 0.25, 0.5, 0.97008, 1.5, 2.0):
        yp = dy * a.re * utau(x, a.re)
        print(f'  {x:7.4f}   {yp * frac:14.3f}   {yp:17.3f}')


if __name__ == '__main__':
    main()
