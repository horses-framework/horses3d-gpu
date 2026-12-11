"""Residual vs CPU time figures of the methods tried on the flat plate (REPORT.md, Sec. 5).

    python3 methods_figs.py <scratch cmp3 dir> <figs dir>

Every run used one core (wall time = CPU time) unless marked "shared core" in the legend.
Logs with a time-stamp prefix (stages.sh) are read with cmpplot.parse (wall time); direct runs
without it with lparse (sum of the Newton iteration times, which omits I/O and residual output).
Restarted runs are chained (the time axis continues).
"""
import sys
sys.path.insert(0, sys.argv[0].rsplit('/', 1)[0])
from cmpplot import parse
from lparse import lparse
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

D = sys.argv[1].rstrip('/') + '/'
OUT = sys.argv[2].rstrip('/') + '/'
C = ['#1f5fbf', '#d62728', '#2a9d3a', '#7b3fbf', '#8c564b', '#e69f00']   # blue, red, green, purple, brown, amber
GREY = '#8a8a8a'
plt.rcParams.update({'font.size': 9.5, 'axes.edgecolor': '#999', 'xtick.color': '#555', 'ytick.color': '#555'})


def load(chain):
    T, X, U, off = [], [], [], 0.0
    for d in chain:
        maxit = None
        if ':' in d:                      # 'dir:it' = segment cut at iteration it (its last autosave)
            d, maxit = d.split(':'); maxit = int(maxit)
        try:
            r = parse(D + d + '/run.log')
            t, x, u = r['t'], r['xm'], r['tu']
            if maxit is not None:
                n = sum(1 for i in r['it'] if i <= maxit)
                t, x, u = t[:n], x[:n], u[:n]
            if not t:
                t, x, u, _, _ = lparse(D + d + '/run.log')
        except FileNotFoundError:
            continue
        if not t:
            continue
        T += [v + off for v in t]; X += x; U += u
        off = T[-1]
    return [v / 3600 for v in T], X, U


def figure(name, title, series, xmax=None):
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.4), sharex=True)
    for lab, chain, col, ls in series:
        T, X, U = load(chain)
        if not T:
            print('missing', chain); continue
        for ax, Y in zip(axs, (X, U)):
            ax.semilogy(T, Y, color=col, ls=ls, lw=1.4, label=lab)
    for ax, yl in zip(axs, ['x-momentum residual', 'turbulence (ρν̃) residual']):
        ax.set_xlabel('CPU time [h] (one core)'); ax.set_ylabel(yl)
        ax.grid(True, which='major', color='#e3e3e3', lw=0.6); ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        if xmax:
            ax.set_xlim(0, xmax)
    axs[0].legend(fontsize=7.5, frameon=False)
    fig.suptitle(title, x=0.01, ha='left', fontsize=10.5)
    fig.tight_layout(); fig.savefig(OUT + name, dpi=140); plt.close(fig)
    print('wrote', OUT + name)


# 1. Whole runs from the N = 1 start-up (time axis = N >= 2 stages)
figure('m1_startup.png', 'Whole runs from the N = 1 start-up, M1 (wall model, 672 elements)', [
    ('N = 1 → 4, Jacobian every step (F1)', ['F1_M1_bj', 'F1c_M1_bj'], C[0], '-'),
    ('N = 1 → 2 (40 steps) → 4 (P)', ['P_M1_n2'], C[1], '-'),
    ('N = 1 → 2 → 4, Jacobian every 5 steps (K)', ['K_M1_jac5', 'K_M1_jac5c'], C[2], '-'),
    ('same + low-Mach preconditioning', ['K_M1_lmpjac5', 'K_M1_lmpjac5c'], C[3], '-'),
    ('Block-SGS, approx. BR1 blocks (F2)', ['F2_M1_sgs'], C[4], '-'),
], xmax=3.2)
figure('meshes_startup.png', 'Whole runs from the N = 1 start-up: M2 (wall model, 1008 el.) and R1 (wall-resolved, 1152 el.)', [
    ('M2, N = 1 → 4 (G)', ['G_M2_bj'], C[0], '-'),
    ('M2, N = 1 → 2 → 4 (P)', ['P_M2_n2'], C[1], '-'),
    ('M2, N = 1 → 2 → 4, Jacobian every 5', ['K_M2_jac5', 'K_M2_jac5c'], C[2], '-'),
    ('R1, N = 1 → 4, 4 restarts (H)', ['H_R1_bj', 'Hc_R1_bj.2', 'Hc2_R1_bj', 'Hc3_R1_bj'], C[0], '--'),
    ('R1, N = 1 → 2 → 4 (P)', ['P_R1_n2'], C[1], '--'),
    ('R1, N = 1 → 2 → 4, Jacobian every 5', ['K_R1_jac5', 'K_R1_jac5c'], C[2], '--'),
])
# 2. Preconditioners from the same M1 N = 4 state
figure('m1_preconditioners.png', 'Preconditioners, M1, from the same N = 4 state (x-mom ≈ 2)', [
    ('Block-Jacobi, default linear tolerance (L_bj)', ['L_bj'], C[0], '-'),
    ('two-level p-multigrid, coarse N = 1 + PETSc ILU(1), rel tol 1e-2', ['L_pmg_done'], C[1], '-'),
])
# 3. New options from the same M1 state (4 runs on 4 cores)
figure('m1_jacobian_reuse.png', 'Jacobian reuse ("ser jacobian every"), M1, from the L_bj state', [
    ('rebuilt every step (baseline)', ['F_base'], GREY, '-'),
    ('every 3 steps', ['F_jac3'], C[0], '-'),
    ('every 5 steps', ['G_jac5'], C[1], '-'),
    ('every 5 steps (repeat)', ['H_jac5b'], C[1], '--'),
    ('every 10 steps', ['H_jac10'], C[2], '-'),
    ('every 20 steps', ['H_jac20'], C[3], '-'),
], xmax=0.95)
figure('m1_lowmach_split.png', 'Low-Mach pseudo-time preconditioning and split form, M1, from the L_bj state', [
    ('baseline (standard form)', ['F_base'], GREY, '-'),
    ('low-Mach preconditioning', ['F_lmp'], C[0], '-'),
    ('low-Mach preconditioning (repeat)', ['G_lmpjac3'], C[0], '--'),
    ('split form (Pirozzoli), standard-form Jacobian (shared core)', ['S_pir'], C[4], '-'),
    ('split form, split-form Jacobian', ['F_split'], C[1], '-'),
    ('split form, split-form Jacobian, every 5 steps', ['H_splitjac5'], C[2], '-'),
], xmax=0.95)
figure('m1_rejected.png', 'Options that did not help, M1, from the L_bj state (runs on shared cores: time axis stretched ~1.5×)', [
    ('reference: Block-Jacobi (L_bj, own core)', ['L_bj'], GREY, '-'),
    ('local time stepping, adv.+visc. CFL', ['T_M1_lts1'], C[0], '-'),
    ('local time stepping, advective CFL', ['T_M1_ltsc'], C[1], '-'),
    ('GMRES equation scaling', ['E1_M1_eqscale'], C[2], '-'),
    ('Newton update limit 0.1 (never active)', ['E2_M1_ulim'], C[3], '-'),
], xmax=1.0)
# 4. Resolved R1 plateau
figure('r1_plateau.png', 'R1 (wall-resolved) from the plateau state (x-mom ≈ 3e-3)', [
    ('Block-Jacobi, default tolerance', ['Q_R1_ref'], GREY, '-'),
    ('linsolver rel tol = 1e-2', ['Q_R1_tol'], C[0], '-'),
    ('local time stepping, advective CFL (shared core)', ['T_R1_ltsc'], C[1], '-'),
    ('local time stepping, adv.+visc. CFL (shared core)', ['T_R1_lts1'], C[2], '-'),
    ('Jacobian every 3 steps', ['G_R1_jac3'], C[3], '-'),
])
# 5. Split form vs standard form, whole runs from the N = 1 start-up (same protocol)
figure('split_startup.png', 'Standard vs split form (Pirozzoli, split-form Jacobian), whole runs from the N = 1 start-up', [
    ('M1, standard form (P)', ['P_M1_n2'], C[0], '-'),
    ('M1, split form', ['SPf_M1', 'SPf_M1c', 'SPf_M1c2', 'SPf_M1c3', 'SPf_M1c4', 'SPf_M1c5', 'SPf_M1c6'], C[1], '-'),
    ('R1, standard form (P)', ['P_R1_n2'], C[0], '--'),
    ('R1, standard form, N = 1 -> 4 (H, 4 restarts)', ['H_R1_bj', 'Hc_R1_bj.2', 'Hc2_R1_bj', 'Hc3_R1_bj'], GREY, ':'),
    ('M1, standard form, N = 1 -> 4 (F1)', ['F1_M1_bj', 'F1c_M1_bj'], GREY, '-'),
    ('R1, split form', ['SPf_R1', 'SPf_R1c2', 'SPf_R1c3', 'SPf_R1c4', 'SPf_R1c5', 'SPf_R1c6'], C[1], '--'),
])
# 6. IP on R1, with and without the boundary penalty, vs BR1
figure('ip_r1.png', 'Interior penalty (SIPG) vs BR1 on R1, from the N = 1 start-up (40 steps at N = 2, then N = 4)', [
    ('BR1 (P)', ['P_R1_n2'], GREY, '-'),
    ('IP, no boundary penalty', ['IPb_R1_nopen'], C[0], '-'),
    ('IP, boundary penalty', ['IPb_R1_pen'], C[1], '-'),
])
# 7. SIPG with Gauss nodes on M1: penalty parameter and exact-neighbour ILU(0)
figure('ip_m1.png', 'SIPG (Gauss nodes) vs BR1 (Gauss-Lobatto) on M1, from the N = 1 start-up (40 steps at N = 2, then N = 4)', [
    ('BR1, Block-Jacobi (P)', ['P_M1_n2'], GREY, '-'),
    ('SIPG, sigma = 1, Block-Jacobi', ['IPc_s1_bj'], C[0], '-'),
    ('SIPG, sigma = 10, Block-Jacobi', ['IPc_s10_bj'], C[1], '-'),
    ('SIPG, sigma = 10, PETSc block-ILU(0) (exact neighbour blocks)', ['IPc_s10_ilu'], C[2], '-'),
], xmax=1.0)


# 8. Old vs new: x-momentum residual vs wall time of the baseline and of the new options, per mesh
def panels(name, title, groups, xmax=None):
    fig, axs = plt.subplots(1, len(groups), figsize=(4.3 * len(groups), 4.2))
    for ax, (sub, series) in zip(axs, groups):
        for lab, chain, col, ls in series:
            T, X, U = load(chain)
            if not T:
                print('missing', chain); continue
            ax.semilogy(T, X, color=col, ls=ls, lw=1.4, label=lab)
        ax.set_title(sub, fontsize=9.5, loc='left')
        ax.set_xlabel('wall time [h] (one core per run)'); ax.set_ylabel('x-momentum residual')
        ax.grid(True, which='major', color='#e3e3e3', lw=0.6); ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=7, frameon=False)
    fig.suptitle(title, x=0.01, ha='left', fontsize=10.5)
    fig.tight_layout(); fig.savefig(OUT + name, dpi=140); plt.close(fig)
    print('wrote', OUT + name)


SPM1 = ['SPf_M1', 'SPf_M1c', 'SPf_M1c2', 'SPf_M1c3', 'SPf_M1c4', 'SPf_M1c5', 'SPf_M1c6']
SPR1 = ['SPf_R1', 'SPf_R1c2', 'SPf_R1c3', 'SPf_R1c4', 'SPf_R1c5', 'SPf_R1c6']
panels('old_vs_new.png', 'Old (grey) vs new options, whole runs from the N = 1 start-up', [
    ('M1 (wall model, 672 el.)', [
        ('old: N = 1 → 4, Jacobian every step (F1)', ['F1_M1_bj', 'F1c_M1_bj'], GREY, '-'),
        ('N = 1 → 2 (40 steps) → 4 (P)', ['P_M1_n2'], C[0], '-'),
        ('P + Jacobian every 5 steps', ['K_M1_jac5', 'K_M1_jac5c'], C[2], '-'),
        ('P + Jacobian every 5 + low-Mach precond.', ['K_M1_lmpjac5', 'K_M1_lmpjac5c'], C[3], '-'),
        ('P + split form, split Jacobian', SPM1, C[1], '-')]),
    ('M2 (wall model, 1008 el.)', [
        ('old: N = 1 → 4 (G)', ['G_M2_bj'], GREY, '-'),
        ('N = 1 → 2 → 4 (P)', ['P_M2_n2'], C[0], '-'),
        ('P + Jacobian every 5 steps', ['K_M2_jac5', 'K_M2_jac5c'], C[2], '-')]),
    ('R1 (wall-resolved, 1152 el.)', [
        ('old: N = 1 → 4, 4 restarts (H)', ['H_R1_bj', 'Hc_R1_bj.2', 'Hc2_R1_bj', 'Hc3_R1_bj'], GREY, '-'),
        ('N = 1 → 2 → 4 (P)', ['P_R1_n2'], C[0], '-'),
        ('P + Jacobian every 5 steps', ['K_R1_jac5', 'K_R1_jac5c'], C[2], '-'),
        ('P + split form, split Jacobian', SPR1, C[1], '-')]),
])

# 9. IP variants with the corrected q-hat Jacobian, Gauss vs Gauss-Lobatto, same settings
#    (M1, N = 2, sigma = 10, tensor + boundary penalty, Block-Jacobi, 200 SER steps; 4 runs on 4 cores)
def ip_steps(name, title, series):
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.2))
    for lab, d, col, ls in series:
        try:
            r = parse(D + d + '/run.log')
        except FileNotFoundError:
            print('missing', d); continue
        n = list(range(len(r['xm'])))
        axs[0].semilogy(n, r['xm'], color=col, ls=ls, lw=1.3, label=lab)
        axs[1].semilogy(n, r['tu'], color=col, ls=ls, lw=1.3, label=lab)
        axs[2].semilogy([t / 60 for t in r['t']], r['xm'], color=col, ls=ls, lw=1.3, label=lab)
    for ax, xl, yl in zip(axs, ['time step', 'time step', 'wall time [min]'],
                          ['x-momentum residual', 'turbulence (ρν̃) residual', 'x-momentum residual']):
        ax.set_xlabel(xl); ax.set_ylabel(yl)
        ax.grid(True, which='major', color='#e3e3e3', lw=0.6); ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
    axs[0].legend(fontsize=7.5, frameon=False)
    fig.suptitle(title, x=0.01, ha='left', fontsize=10.5)
    fig.tight_layout(); fig.savefig(OUT + name, dpi=140); plt.close(fig)
    print('wrote', OUT + name)


ip_steps('ip_variants.png', 'SIPG / NIPG / IIPG (corrected q̂ Jacobian), Gauss (solid) vs Gauss-Lobatto (dashed), M1, N = 2', [
    ('SIPG, Gauss', 'IPq_SIPG_G', C[0], '-'), ('NIPG, Gauss', 'IPq_NIPG_G', C[1], '-'), ('IIPG, Gauss', 'IPq_IIPG_G', C[2], '-'),
    ('SIPG, Gauss-Lobatto', 'IPq_SIPG_L', C[0], '--'), ('NIPG, Gauss-Lobatto', 'IPq_NIPG_L', C[1], '--'),
    ('IIPG, Gauss-Lobatto', 'IPq_IIPG_L', C[2], '--'),
])

# 10. FAS p-multigrid N = 4 -> 0 with JFNK smoothing, and the linear two-level p-multigrid preconditioner
#     with a p = 0 coarse level (GAMG), vs the current SER runs; M1 from the common N = 1 start-up
figure('fas_jfnk.png', 'FAS p-multigrid 4 → 0 with JFNK smoother vs SER (M1, from the N = 1 start-up; segments chained after a container restart)', [
    ('SER, N = 1 → 4 (F1)', ['F1_M1_bj', 'F1c_M1_bj'], GREY, '-'),
    ('SER, N = 1 → 2 → 4 (P, current best)', ['P_M1_n2'], C[0], '-'),
    ('FAS-JFNK 4→0, GAMG at p = 0, N = 1 → 4', ['JF_M1_amg:3080', 'JF_M1_amgc'], C[1], '-'),
    ('FAS-JFNK, N = 1 → 2 (SER) → 4', ['JF_M1_n2amg:3140', 'JF_M1_n2amgc'], C[3], '-'),
    ('FAS-JFNK, coarse dt scaled (N+1), ×10 at p = 0', ['JF_M1_sc:3040', 'JF_M1_scc'], C[2], '-'),
    ('SER N = 1 → 2 → 4, p-multigrid preconditioner (BJ + p = 0 GAMG)', ['PMG0_M1:3240', 'PMG0_M1c'], C[5], '-'),
], xmax=3.2)
figure('lbj_pmg.png', 'From the L_bj state (M1, N = 4): Block-Jacobi vs p-multigrid preconditioner (p = 0 + GAMG) vs FAS-JFNK (3 runs on 3 cores; segments chained after a restart)', [
    ('Block-Jacobi, earlier run (F_base)', ['F_base'], GREY, '-'),
    ('Block-Jacobi, same binary (BJ_Lbj)', ['BJ_Lbj:3160', 'BJ_Lbjc'], C[0], '-'),
    ('p-multigrid preconditioner: BJ at N = 4 + p = 0 with GAMG', ['PMG0_Lbj:3180', 'PMG0_Lbjc'], C[5], '-'),
    ('FAS-JFNK 4→0, coarse dt scaled, GAMG at p = 0', ['JFsc_Lbj'], C[2], '-'),
], xmax=1.0)

# 11. IP on the coarse level of the p-multigrid preconditioner / FAS-JFNK (from the L_bj state)
figure('ipcoarse_lbj.png', 'From the L_bj state (M1, N = 4): p-multigrid preconditioner and FAS-JFNK with IP on the coarse level (fixed Jacobian; dotted: before the fix)', [
    ('Block-Jacobi (BJ_Lbj)', ['BJ_Lbj:3160', 'BJ_Lbjc'], GREY, '-'),
    ('p-MG, coarse p = 0 IP + GAMG', ['RPMG0IP_Lbj'], C[5], '-'),
    ('p-MG, coarse p = 1 IP + ILU(0)', ['RPMG1IL_Lbj'], C[3], '-'),
    ('p-MG, coarse p = 2 IP + ILU(0)', ['RPMG2IL_Lbj'], C[1], '-'),
    ('FAS-JFNK 4→0, IP + GAMG at p = 0', ['RJFIP_Lbj'], C[2], '-'),
    ('before the fix: p = 0 GAMG', ['PMG0IP_Lbj'], C[5], ':'),
    ('before the fix: p = 2 ILU(0)', ['PMG2IL_Lbj'], C[1], ':'),
    ('before the fix: FAS-JFNK', ['JFIP_Lbj'], C[2], ':'),
], xmax=1.0)
figure('ipcoarse_m1.png', 'Whole runs from the N = 1 start-up (M1): IP on the coarse level of the p-multigrid preconditioner and of FAS-JFNK (fixed Jacobian; dotted: before the fix)', [
    ('SER, N = 1 → 2 → 4, Block-Jacobi (P)', ['P_M1_n2'], C[0], '-'),
    ('SER, Block-Jacobi, N = 1 → 4 (F1)', ['F1_M1_bj', 'F1c_M1_bj'], GREY, '-'),
    ('P protocol + p-MG, coarse p = 0 IP + GAMG', ['RPMG0IP_M1'], C[5], '-'),
    ('P protocol + p-MG, coarse p = 2 IP + ILU(0)', ['RPMG2IL_M1'], C[1], '-'),
    ('FAS-JFNK 4→0, IP + GAMG at p = 0', ['RJFIP_M1'], C[2], '-'),
    ('before the fix: p = 0 GAMG', ['PMG0IP_M1'], C[5], ':'),
    ('before the fix: p = 2 ILU(0)', ['PMG2IL_M1'], C[1], ':'),
    ('before the fix: FAS-JFNK', ['JFIP_M1'], C[2], ':'),
], xmax=2.2)
