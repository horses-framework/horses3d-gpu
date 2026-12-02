#!/usr/bin/env python3
"""Plots of the Spalart-Allmaras flat plate validation (wall-resolved vs. wall-modeled).

Reads RESULTS/<case>_N<N>/cf_*.dat and prof_*.dat (written by SETUP/ProblemFile.f90) and
writes RESULTS/flatplate_validation.png with
  - cf along the plate,
  - the law of the wall at x = 0.97008,
  - mu_t/mu_inf at x = 0.97008,
and prints cf and the y+ of the first LGL node above the wall at a few stations.

usage: postprocess.py [N]   (polynomial order of the results to plot, default 4)
Requires numpy and matplotlib.
"""
import glob
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

RE = 5.0e6          # Reynolds number per unit length
XSTA = 0.97008      # station of the TMR / Lodares et al. (2022) profiles
CASES = {'resolved': ('wall-resolved', 'k', 1),   # cf column: velocity gradient
         'modeled': ('wall-modeled', 'C1', 2)}    # cf column: wall model, 2 rho u_tau^2


def load(pattern):
    data = [np.loadtxt(f, ndmin=2) for f in glob.glob(pattern) if os.path.getsize(f) > 0]
    return np.vstack(data) if data else None


def along_plate(d, col):
    """cf against x, averaging the points shared by neighbouring faces."""
    x = np.round(d[:, 0], 10)
    ux, inv = np.unique(x, return_inverse=True)
    return ux, np.bincount(inv, weights=d[:, col]) / np.bincount(inv)


def station(p, xs):
    """Nodal line closest to x = xs, sorted in y."""
    xu = np.unique(np.round(p[:, 0], 10))
    x0 = xu[np.argmin(abs(xu - xs))]
    s = p[np.isclose(p[:, 0], x0, atol=1e-9)]
    _, k = np.unique(np.round(s[:, 1], 12), return_index=True)
    s = s[k]
    return x0, s[np.argsort(s[:, 1])]


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for case, (label, color, col) in CASES.items():
        cfd = load(f'RESULTS/{case}_N{N}/cf_*.dat')
        prof = load(f'RESULTS/{case}_N{N}/prof_*.dat')
        if cfd is None or prof is None:
            print(f'{case}: no results for N = {N}')
            continue
        x, cf = along_plate(cfd, col)
        ax[0].plot(x, cf, '-', color=color, label=f'{label}, N = {N}')
        if case == 'modeled':
            xg, cfg = along_plate(cfd, 1)
            ax[0].plot(xg, cfg, ':', color=color, lw=1,
                       label='wall-modeled: from the velocity gradient (not used)')

        cf_sta = np.interp(XSTA, x, cf)
        ut = np.sqrt(cf_sta / 2.0)
        x0, s = station(prof, XSTA)
        y = s[:, 1]
        yp, up = y * ut * RE, s[:, 2] / ut
        ax[1].semilogx(yp[y > 0], up[y > 0], 'o-', color=color, ms=3, label=f'{label} (x = {x0:.4f})')
        ax[2].plot(s[:, 5], y, 'o-', color=color, ms=3, label=f'{label} (x = {x0:.4f})')

        print(f'{label}, N = {N}:')
        print(f'  cf(x = {XSTA}) = {cf_sta:.6f}, u_tau = {ut:.5f}')
        print(f'  first LGL node above the wall at x = {x0:.4f}: y = {y[y > 0].min():.4e}, '
              f'y+ = {yp[y > 0].min():.3f}')
        for xs in (0.1, 0.25, 0.5, 1.0, 1.5, 1.9):
            print(f'  x = {xs:4.2f}: cf = {np.interp(xs, x, cf):.6f}')

    yy = np.logspace(-1, 5, 400)
    ax[1].semilogx(yy[yy < 12], yy[yy < 12], 'g:', label='$u^+ = y^+$')
    ax[1].semilogx(yy[yy > 5], np.log(yy[yy > 5]) / 0.41 + 5.0, 'g--', label='$u^+ = \\ln(y^+)/0.41 + 5$')
    ax[0].set(xlim=(0, 2), ylim=(0, 6e-3), xlabel='$x$', ylabel='$c_f$', title='Skin friction')
    ax[1].set(xlim=(0.1, 1e5), ylim=(0, 30), xlabel='$y^+$', ylabel='$u^+$',
              title=f'Law of the wall, x = {XSTA}')
    ax[2].set(ylim=(0, 0.03), xlabel='$\\mu_t/\\mu_\\infty$', ylabel='$y$',
              title=f'Turbulent viscosity, x = {XSTA}')
    for a in ax:
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig('RESULTS/flatplate_validation.png', dpi=130)
    print('written RESULTS/flatplate_validation.png')


if __name__ == '__main__':
    main()
