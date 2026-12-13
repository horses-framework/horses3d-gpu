#!/usr/bin/env python3
"""Mesh-sizing guide for DGSEM RANS (SA) of attached turbulent boundary layers.

Uses flat-plate correlations (Schlichting/White, turbulent from the leading edge):
    cf(x)   = 0.0576 Re_x^-0.2            u_tau/U = sqrt(cf/2)
    delta99 = 0.37 x Re_x^-0.2
and the Legendre-Gauss-Lobatto (LGL) node positions of order N to convert the wall-unit
target of the first interior node into an element height.

    meshguide.py [--N 4] [--x 1] [--dxx 0.1] [--Re 1e6 5e6 1e7 ...]

For every Re (based on the plate length L = 1 and freestream velocity):
  resolved : first LGL node at y+ = 1  -> element height h_w = y1+ / xi_1 (in wall units)
  modeled  : matching (first element) height h+ = 50..300 (log layer, h < 0.1-0.2 delta99)
  AR       : aspect ratio of the wall element dx/h_w for dx = dxx * x (streamwise spacing)
"""
import argparse
import numpy as np


def lgl_first_node(N):
    """Fraction of the element height at which the first interior LGL node sits."""
    # interior LGL nodes = roots of P'_N
    c = np.zeros(N + 1); c[-1] = 1.0
    r = np.sort(np.real(np.polynomial.legendre.legroots(np.polynomial.legendre.legder(c))))
    return (1.0 + r[0]) / 2.0


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--N', type=int, default=4)
    p.add_argument('--x', type=float, default=1.0, help='station x/L')
    p.add_argument('--dxx', type=float, default=0.1, help='streamwise element length / x')
    p.add_argument('--hplus-model', type=float, default=100.0)
    p.add_argument('--Re', type=float, nargs='+', default=[1e6, 5e6, 1e7, 5e7, 1e8])
    a = p.parse_args()
    xi1 = lgl_first_node(a.N)
    print(f"N = {a.N}: first interior LGL node at {xi1:.4f} h  -> resolved h_w+ = {1/xi1:.2f}")
    print(f"station x = {a.x}, streamwise element length dx = {a.dxx} x\n")
    hdr = ("Re_L", "Re_tau", "delta99", "u_tau/U", "h_w res", "AR res", "h_w mod", "AR mod", "h_mod/d99")
    print(("{:>10s}" * len(hdr)).format(*hdr))
    for Re in a.Re:
        Rex = Re * a.x
        cf = 0.0576 * Rex ** -0.2
        ut = np.sqrt(cf / 2)
        d99 = 0.37 * a.x * Rex ** -0.2
        lplus = 1.0 / (Re * ut)                    # viscous length nu/u_tau (L = 1)
        hres = lplus / xi1
        hmod = a.hplus_model * lplus
        dx = a.dxx * a.x
        print(("{:>10.1e}{:>10.0f}{:>10.2e}{:>10.4f}{:>10.2e}{:>10.0f}{:>10.2e}{:>10.0f}{:>10.3f}").format(
            Re, d99 / lplus, d99, ut, hres, dx / hres, hmod, dx / hmod, hmod / d99))


if __name__ == '__main__':
    main()
