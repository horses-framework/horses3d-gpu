"""Residual vs wall time, BR2 vs BR1 (Block-Jacobi + SER, 1 core).

    python3 br2plot.py <scratch cmp3 dir> <out_restart.png> <out_startup.png> [<out_methods.png> [<out_lines.png>]]

Figure 1: runs restarted at N = 4 from BR1 states (M1 from L_bj, R1 from the BR1 plateau).
Figure 2: M1 whole runs from uniform flow. The BR2 runs include their N = 1 (or N = 0) start-up;
the BR1 run P restarts from the N = 1 RK start-up state, so its curve is preceded by that start-up
(run A_M1 in <cmp3>/../cmp2, stage 1, the first 1309 s). Run B2SUP_M1 is the BR2 counterpart: BR2 RK
start-up (B2P_M1 to step 1800, 864 s, then B2SU_M1 to step 3000, 340 s) followed by protocol P.
Figure 3: every method restarted from the BR1 N = 1 start-up state (F1_M1_bj), BR2 on all levels;
left all BR2 methods, right BR2 against the earlier BR1/IP runs of the same method.
Figure 4: element-line preconditioner / p-MG smoother against Block-Jacobi, eta = 6 and more BJ sweeps.
"""
import sys
sys.path.insert(0, sys.argv[0].rsplit('/', 1)[0])
from cmpplot import parse
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

D = sys.argv[1].rstrip('/') + '/'
BR1, BR2, BR2_6, BR2_0 = '#257de0', '#f47230', '#00b894', '#6a4ce2'   # colour = scheme (fixed order)

def chain(dirs, logs=('run.log',)):
    """Concatenate run logs (a restarted run continues the time axis)."""
    T, XM, TU, off = [], [], [], 0.0
    for d in dirs:
        for lg in logs:
            try:
                r = parse(D + d + '/' + lg)
            except FileNotFoundError:
                continue
            if not r['t']:
                continue
            T += [x + off for x in r['t']]; XM += r['xm']; TU += r['tu']; off = T[-1]
    return T, XM, TU

def style(ax, ylab, xlab):
    ax.set_ylabel(ylab); ax.set_xlabel(xlab)
    ax.grid(True, color='#e6e6e6', lw=0.8); ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

def draw(ax, T, Y, col, ls, lab, shift=0.0):
    if not T:
        return
    t = [(x + shift) / 3600 for x in T]
    ax.semilogy(t, Y, color=col, ls=ls, lw=1.6, label=lab)
    ax.plot(t[-1], Y[-1], 'o', color=col, ms=4, mec='white', mew=1)

plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#999', 'xtick.color': '#666', 'ytick.color': '#666'})

# ---- Figure 1: restarts from BR1 states ----------------------------------------------------------
fig, axs = plt.subplots(2, 2, figsize=(12, 7.5), sharex='col')
cases = [('M1 (wall-modeled), restart from L_bj', [('BR1', ['NBJ_Lbj'], BR1), ('BR2, η = 2', ['B2N_Lbj'], BR2),
                                                  ('BR2, η = 6', ['B2N6_Lbj'], BR2_6)]),
         ('R1 (wall-resolved), restart from the BR1 plateau', [('BR1', ['NQ_R1_ref'], BR1), ('BR2, η = 2', ['B2N_R1'], BR2),
                                                              ('BR2, η = 6', ['B2N6_R1'], BR2_6)])]
for c, (title, runs) in enumerate(cases):
    for lab, dirs, col in runs:
        T, XM, TU = chain(dirs)
        T2 = [t for t in T if t <= 3700]; n = len(T2)
        draw(axs[0, c], T2, XM[:n], col, '-', lab); draw(axs[1, c], T2, TU[:n], col, '-', lab)
    axs[0, c].set_title(title, fontsize=10, loc='left')
    style(axs[0, c], 'max residual, x-momentum', '')
    style(axs[1, c], 'max residual, turbulence (ρν̃)', 'wall time [h] (1 core)')
axs[0, 0].legend(frameon=False, fontsize=9)
fig.suptitle('Flat plate RANS-SA, N = 4, BDF1 + SER, matrix-free GMRES + Block-Jacobi: BR2 vs BR1 from BR1 states',
             x=0.01, ha='left', fontsize=11)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)

# ---- Figure 2: M1 start-up from uniform flow -------------------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharex=True)
rA = parse(D + '../cmp2/A_M1/run.log'); nA = sum(1 for t in rA['t'] if t <= 1309.5)   # BR1 N = 1 RK start-up
runs = [('BR1, RK at N = 1 → 40 SER at N = 2 → N = 4 (P)', ['P_M1_n2'], ('run.log',), BR1, '-', 1309.5),
        ('BR2 η = 2, same protocol', ['B2P_M1'], ('run.log',), BR2, '-', 0.0),
        ('BR2 η = 6, same protocol', ['B2P6_M1'], ('run.log',), BR2_6, '-', 0.0),
        ('BR2 η = 2, SER at N = 1 → N = 2 → N = 4', ['B2S1_M1'], ('run.log',), BR2, '--', 0.0),
        ('BR2 η = 6, SER at N = 1 → N = 2 → N = 4', ['B2S16_M1'], ('run.log',), BR2_6, '--', 0.0),
        ('BR2 η = 2, SER at N = 0 → N = 2 → N = 4', ['B2S0_M1'], ('run0.log', 'run2.log', 'run.log'), BR2_0, '--', 0.0),
        ('BR2 η = 2, BR2 RK at N = 1 → protocol P', ['B2SU_M1', 'B2SUP_M1'], ('run.log',), '#ec4647', '-', 864.0)]
for lab, dirs, logs, col, ls, sh in runs:
    T, XM, TU = chain(dirs, logs)
    T2 = [t for t in T if t + sh <= 7300]; n = len(T2)
    if dirs == ['P_M1_n2']:
        T2, XM, TU = rA['t'][:nA] + T2, rA['xm'][:nA] + XM[:n], rA['tu'][:nA] + TU[:n]
        T2 = [t + sh if k >= nA else t for k, t in enumerate(T2)]; n = len(T2)   # run P after the start-up
        draw(axs[0], T2, XM[:n], col, ls, lab); draw(axs[1], T2, TU[:n], col, ls, lab)
        continue
    draw(axs[0], T2, XM[:n], col, ls, lab, sh); draw(axs[1], T2, TU[:n], col, ls, lab, sh)
style(axs[0], 'max residual, x-momentum', 'wall time from uniform flow [h] (1 core)')
style(axs[1], 'max residual, turbulence (ρν̃)', 'wall time from uniform flow [h] (1 core)')
axs[0].legend(frameon=False, fontsize=8)
fig.suptitle('Flat plate RANS-SA, M1: whole runs from uniform flow, Block-Jacobi + SER (dots: last value so far)',
             x=0.01, ha='left', fontsize=11)
fig.tight_layout(); fig.savefig(sys.argv[3], dpi=150)

# ---- Figure 3: all methods from the BR1 N = 1 start-up state ---------------------------------------
if len(sys.argv) > 4:
    M = [('Block-Jacobi (protocol P)', '#257de0', ['B2W_P'], ('run.log',), ['P_M1_n2'], 'BR1'),
         ('JFNK + p-MG 4→0, LU at p = 0', '#f47230', ['B2W_PMG0lu'], ('run.log',), ['RPMG0IP_M1'], 'IP'),
         ('JFNK + p-MG 4→0, GMRES+AMG 1e-2 at p = 0', '#f2a600', ['B2W_PMG0gk'], ('run.log',), None, ''),
         ('JFNK + p-MG 4→2→0, LU at p = 0', '#00b894', ['B2W_ML3lu'], ('run2.log', 'run.log'), None, ''),
         ('JFNK + p-MG 4→2→0, GMRES+AMG 1e-2', '#008a17', ['B2W_ML3gk'], ('run2.log', 'run.log'), None, ''),
         ('JFNK + p-MG 4→2→0, GMRES+AMG 1e-4', '#ee7fac', ['B2W_ML3gk4'], ('run2.log', 'run.log'), None, ''),
         ('FAS-JFNK 4→0, GAMG at p = 0', '#6a4ce2', ['B2W_JF'], ('run.log',), ['RJFIP_M1'], 'IP')]
    fig, axs = plt.subplots(2, 2, figsize=(13, 8), sharex=True, sharey='row')
    for lab, col, dirs, logs, ref, rs in M:
        T, XM, TU = chain(dirs, logs)
        draw(axs[0, 0], T, XM, col, '-', lab); draw(axs[1, 0], T, TU, col, '-', lab)
        if ref:
            draw(axs[0, 1], T, XM, col, '-', lab + ', BR2'); draw(axs[1, 1], T, TU, col, '-', lab)
            T, XM, TU = chain(ref)
            T2 = [t for t in T if t <= 7300]; n = len(T2)
            draw(axs[0, 1], T2, XM[:n], col, ':', lab + ', ' + rs); draw(axs[1, 1], T2, TU[:n], col, ':', lab)
    axs[0, 0].set_title('BR2 on all levels', fontsize=10, loc='left')
    axs[0, 1].set_title('BR2 (solid) vs earlier BR1 / IP runs (dotted)', fontsize=10, loc='left')
    for c in range(2):
        style(axs[0, c], 'max residual, x-momentum', '')
        style(axs[1, c], 'max residual, turbulence (ρν̃)', 'wall time from the N = 1 start-up state [h] (1 core)')
    axs[0, 0].legend(frameon=False, fontsize=8); axs[0, 1].legend(frameon=False, fontsize=8)
    fig.suptitle('Flat plate RANS-SA, M1, N = 4: implicit methods from the N = 1 start-up state (dots: end of the 2 h budget)',
                 x=0.01, ha='left', fontsize=11)
    fig.tight_layout(); fig.savefig(sys.argv[4], dpi=150)

# ---- Figure 4: element-line smoothing (optional 5th argument) ---------------------------------------
if len(sys.argv) > 5:
    L = [('BR1, Block-Jacobi (P), reference', '#257de0', ['P_M1_n2'], ':'),
         ('Block-Jacobi', '#257de0', ['B2W_P'], '-'),
         ('Block-Jacobi, η = 6', '#00b894', ['B2W6_P'], '-'),
         ('p-MG 4→0, BJ smoother 1+1, LU at p = 0', '#f47230', ['B2W_PMG0lu'], '-'),
         ('p-MG 4→0, BJ smoother 3+3, AMG at p = 0', '#f2a600', ['B2W_PMG0s3'], '-'),
         ('p-MG 4→0, BJ smoother 5+5, AMG at p = 0', '#ee7fac', ['B2W_PMG0s5'], '-'),
         ('Block-Line (element lines), before the SER fix', '#6a4ce2', ['B2W_LN'], '--'),
         ('p-MG 4→0, line smoother 1+1, AMG at p = 0, before the SER fix', '#ec4647', ['B2W_PMGL'], '--'),
         ('Block-Line (element lines)', '#6a4ce2', ['B2W_LN3'], '-'),
         ('p-MG 4→0, line smoother 1+1, AMG at p = 0', '#ec4647', ['B2W_PMGL3'], '-')]
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharex=True)
    for lab, col, dirs, ls in L:
        T, XM, TU = chain(dirs)
        T2 = [t for t in T if t <= 7300]; n = len(T2)
        draw(axs[0], T2, XM[:n], col, ls, lab); draw(axs[1], T2, TU[:n], col, ls, lab)
    style(axs[0], 'max residual, x-momentum', 'wall time from the N = 1 start-up state [h] (1 core)')
    style(axs[1], 'max residual, turbulence (ρν̃)', 'wall time from the N = 1 start-up state [h] (1 core)')
    axs[0].legend(frameon=False, fontsize=8)
    fig.suptitle('Flat plate RANS-SA, M1, N = 4, BR2 (η = 2 unless noted): element-line smoothing vs Block-Jacobi',
                 x=0.01, ha='left', fontsize=11)
    fig.tight_layout(); fig.savefig(sys.argv[5], dpi=150)
