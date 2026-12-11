import sys, math
sys.path.insert(0, sys.argv[0].rsplit('/',1)[0])
from cmpplot import parse
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S='/tmp/claude-0/s/907195851781/scratchpad/cmp/'
runs = {  # label, dir, color, style, time offset
 'modeled': [('FAS RKOpt + LTS, CFL 0.9 (4 levels)','mod_fas_rk','#257de0','-',0),
             ('JFNK, gentle dt ramp (hand-tuned)','mod_ramp','#f47230','-',0),
             ('JFNK + SER, gn negative-SA','mod_ser','#999999','-',0),
             ('JFNK + SER min growth 1.25, gn','mod_ser2','#6a4ce2','-',0),
             ('JFNK + SER min growth 1.25, SA-neg (Lodares eq. 16)','mod_neg','#00b894','-',0),
             ('  same, restarted from the gn stall (it 8044)','neg_cont','#00b894',':',610.97)],
 'resolved': [('JFNK, gentle dt ramp (hand-tuned)','res_ramp','#f47230','-',0),
              ('JFNK + SER, gn negative-SA','res_ser','#999999','-',0),
              ('JFNK + SER min growth 1.25, gn','res_ser2','#6a4ce2','-',0),
              ('JFNK + SER min growth 1.25, SA-neg (Lodares eq. 16)','res_neg','#00b894','-',0)]}
n1 = {'modeled': 2184, 'resolved': 4606}
fig, axs = plt.subplots(2, 2, figsize=(13, 8), sharey='row')
plt.rcParams.update({'font.size': 10})
for c, case in enumerate(runs):
    r0 = parse(S + case + '_n1/run.log'); T0 = r0['t'][-1]
    for row, key in enumerate(['xm', 'tu']):
        ax = axs[row, c]
        ax.semilogy(r0['t'], r0[key], color='#222222', lw=1.6, label='N=1 start-up: RKOpt + LTS, CFL 0.9 (8000 it)')
        ax.axvline(T0, color='#888', ls=':', lw=1); ax.text(T0, 2e-1, ' N=1 → N=4', fontsize=8, color='#555', va='center')
    for lab, d, col, ls, off in runs[case]:
        off += T0
        r = parse(S + d + '/run.log'); t = [x + off for x in r['t']]
        for row, key in enumerate(['xm', 'tu']):
            ax = axs[row, c]; y = r[key]
            ax.semilogy(t, y, color=col, ls=ls, lw=1.6, label=lab)
            fin = [i for i, v in enumerate(y) if math.isfinite(v)]
            fin = [i for i in fin if i <= (min([j for j,v in enumerate(y) if not math.isfinite(v)] or [len(y)]) - 1)] or fin
            last = fin[-1] if fin else None
            if last is not None:
                diverged = last < len(y) - 1 or any(v > 1e4 for v in y[-3:]) and key == 'xm' and y[last] > 1e3
                mk = 'x' if d in ('mod_jfnk_fix','mod_ramp','mod_cap','mod_alt') else ('s' if d in ('mod_ser','mod_ser2','res_ramp','res_ser','mod_fas_rk') else 'o')
                ax.plot(t[last], y[last], mk, color=col, ms=8 if mk == 'x' else 5, mew=2 if mk == 'x' else 1, mec=col if mk == 'x' else 'white')
    for row in range(2):
        ax = axs[row, c]; ax.grid(True, color='#e6e6e6', lw=0.8); ax.set_axisbelow(True)
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
    axs[0, c].set_title(f'{case} mesh  ', loc='left', fontsize=11)
    axs[1, c].set_xlabel('wall-clock time from the uniform-flow start (s, 1 core)')
    axs[0, c].legend(frameon=False, fontsize=8.5, loc='upper right')
axs[0, 0].set_ylabel('max residual, x-momentum'); axs[1, 0].set_ylabel('max residual, turbulence (ρν̃)')
for ax in axs.flat: ax.set_ylim(1e-1, 1e8)
fig.text(0.01, 0.005, 'N=1 and N=4 residuals are not directly comparable (jump at the switch = interpolation to N=4).\n× = blew up.  ■ = stopped (time limit / stalled).  ● = still running.  JFNK: BDF1, 1 Newton it/step, GMRES(300) + Block-Jacobi on the analytical Jacobian.', fontsize=8.5, color='#555')
fig.suptitle('SA flat plate: residual vs wall-clock time (N=1 start-up, then N=4)', x=0.01, ha='left', fontsize=13)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(sys.argv[1], dpi=150)
