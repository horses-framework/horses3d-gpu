"""Residual (x-momentum, turbulence) vs wall time of the leak-free N = 4 runs (E7/F/G/H, L).

    python3 cmpplot3.py <scratch cmp3 dir> <out.png>

Each entry is a chain of run logs (a restarted run continues the time axis of the previous one).
The time axis starts at the beginning of the N = 4 stage (the N = 1 start-up is not included).
"""
import sys
sys.path.insert(0, sys.argv[0].rsplit('/', 1)[0])
from cmpplot import parse
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

D = sys.argv[1].rstrip('/') + '/'
runs = [  # label, chain of run dirs, color, style
    ('M1 modeled, Block-Jacobi + ft2/rmax10 (F1)', ['F1_M1_bj', 'F1c_M1_bj'], '#257de0', '-'),
    ('M1 modeled, 40 SER steps at N = 2 first, then N = 4 (P)', ['P_M1_n2'], '#257de0', '--'),
    ('M1 modeled, Block-Jacobi + ft2/rmax10, leaky binary (E7)', ['E7_M1_ft2'], '#257de0', ':'),
    ('M1 modeled, Block-SGS (approx. BR1 blocks) (F2)', ['F2_M1_sgs'], '#ec4647', '-'),
    ('M2 modeled, Block-Jacobi + ft2/rmax10 (G)', ['G_M2_bj'], '#00b894', '-'),
    ('M2 modeled, 40 steps at N = 2 first (P)', ['P_M2_n2'], '#00b894', '--'),
    ('R1 resolved, 40 steps at N = 2 first (P)', ['P_R1_n2'], '#6a4ce2', '--'),
    ('R1 resolved, Block-Jacobi + ft2/rmax10 (H)', ['H_R1_bj', 'Hc_R1_bj.2', 'Hc2_R1_bj', 'Hc3_R1_bj'], '#6a4ce2', '-'),
]
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#999', 'xtick.color': '#666', 'ytick.color': '#666'})
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharex=True)
for lab, chain, col, ls in runs:
    T, XM, TU, off = [], [], [], 0.0
    for d in chain:
        try:
            r = parse(D + d + '/run.log')
        except FileNotFoundError:
            continue
        if not r['t']:
            continue
        T += [x + off for x in r['t']]; XM += r['xm']; TU += r['tu']
        off = T[-1]
    if not T:
        continue
    axs[0].semilogy([t / 3600 for t in T], XM, color=col, ls=ls, lw=1.4, label=lab)
    axs[1].semilogy([t / 3600 for t in T], TU, color=col, ls=ls, lw=1.4, label=lab)
for ax, name in zip(axs, ['x-momentum residual', 'turbulence (ρθ) residual']):
    ax.set_xlabel('wall time of the N = 4 stage [h] (1 core)'); ax.set_ylabel(name)
    ax.grid(True, which='major', color='#ddd', lw=0.6)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
axs[0].legend(fontsize=8, frameon=False)
fig.suptitle('Flat plate RANS-SA, M = 0.2, Re = 5e6, DGSEM N = 4, BDF1 + SER, matrix-free GMRES', fontsize=11)
fig.tight_layout()
fig.savefig(sys.argv[2], dpi=130)
