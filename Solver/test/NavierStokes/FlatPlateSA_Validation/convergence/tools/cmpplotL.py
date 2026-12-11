"""Residual vs wall time for runs whose log has no time-stamp prefix (wall time = sum of the
"Iter wall time" column of the Newton lines).   python3 cmpplotL.py out.png label=dir[:color] ...
"""
import sys
sys.path.insert(0, sys.argv[0].rsplit('/', 1)[0])
from lparse import lparse
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#999', 'xtick.color': '#666', 'ytick.color': '#666'})
fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
pal = ['#257de0', '#ec4647', '#00b894', '#6a4ce2']
for n, a in enumerate(sys.argv[2:]):
    lab, spec = a.split('=', 1); sp = spec.split(':'); col = sp[1] if len(sp) > 1 else pal[n]
    T, X, U, IT, K = lparse(sp[0] + '/run.log')
    h = [t / 3600 for t in T]
    axs[0].semilogy(h, X, color=col, lw=1.6, label=lab)
    axs[1].semilogy(h, U, color=col, lw=1.6, label=lab)
    axs[2].semilogy(K, X, color=col, lw=1.6, label=lab)
for ax, yl, xl in zip(axs, ['x-momentum residual', 'turbulence residual', 'x-momentum residual'],
                      ['wall time [h] (1 core)', 'wall time [h] (1 core)', 'cumulative GMRES iterations']):
    ax.set_ylabel(yl); ax.set_xlabel(xl); ax.grid(True, color='#e6e6e6', lw=0.8)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
axs[0].legend(frameon=False, fontsize=9)
fig.suptitle('M1, N = 4, same start state: Block-Jacobi vs two-level p-multigrid (coarse N = 1, PETSc ILU(1))', fontsize=11)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=130)
