# cmpplot.py out.png "title" label=dir[:color[:style]] ...   (dir/run.log from stages.sh or run.sh)
import sys, re
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
res_re = re.compile(r'^\s*([0-9.]+)\s+(\d+)\s+\|(.*)$')
def parse(path):
    t, it, xm, tu, stages, ksp = [], [], [], [], [], 0
    kspl = []
    for line in open(path, errors='replace'):
        if '### STAGE' in line:
            p = line.split(); stages.append((float(p[0]), p[4], p[5])); continue
        m = res_re.match(line)
        if m and m.group(3).count('|') >= 6:
            v = [x.strip() for x in m.group(3).split('|')]
            try: r = [float(x) for x in v[1:7]]
            except ValueError: r = [float('nan')]*6
            t.append(float(m.group(1))); it.append(int(m.group(2))); xm.append(r[1]); tu.append(r[5]); kspl.append(ksp)
            continue
        p = line.split()
        if len(p) == 7 and p[1].isdigit() and p[5].isdigit():   # Newton line: t, it, abs, rel, linerr, ksp, time
            ksp += int(p[5])
    return dict(t=t, it=it, xm=xm, tu=tu, stages=stages, ksp=kspl)
if __name__ == '__main__':
    out, title = sys.argv[1], sys.argv[2]
    pal = ['#257de0', '#f47230', '#00b894', '#6a4ce2', '#f2a600', '#ee7fac', '#008a17', '#ec4647']
    plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#999', 'xtick.color': '#666', 'ytick.color': '#666'})
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    for n, a in enumerate(sys.argv[3:]):
        lab, spec = a.split('=', 1); sp = spec.split(':')
        d = parse(sp[0] + '/run.log'); col = sp[1] if len(sp) > 1 and sp[1] else pal[n % len(pal)]
        ls = sp[2] if len(sp) > 2 else '-'
        if not d['t']: continue
        for ax, key in zip(axs, ['xm', 'tu']):
            ax.semilogy(d['t'], d[key], color=col, ls=ls, lw=1.8, label=lab)
            ax.plot(d['t'][-1], d[key][-1], 'o', color=col, ms=5, mec='white', mew=1)
    for ax, yl in zip(axs, ['max residual, x-momentum', 'max residual, turbulence (ρν̃)']):
        ax.set_ylabel(yl); ax.grid(True, color='#e6e6e6', lw=0.8); ax.set_axisbelow(True)
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
    axs[0].legend(frameon=False, fontsize=9); axs[1].set_xlabel('wall-clock time after reaching N=4 (s, 1 core)')
    fig.suptitle(title, x=0.01, ha='left', fontsize=12); fig.tight_layout(); fig.savefig(out, dpi=150)
