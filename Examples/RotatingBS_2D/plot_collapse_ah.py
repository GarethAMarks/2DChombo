#!/usr/bin/env python3
"""
Collapse of a rotating boson star to a Kerr black hole: matter diagnostics and
apparent-horizon quantities.

usage: plot_collapse_ah.py OUT.png RUN_DIR [--J J_star] [--M M_star]
           [--extra label=stats_file ...] [--diag diagnostics_file] [--tmax T]

RUN_DIR holds rotating_bs_diagnostics.dat and data/stats_AH1.dat (the first
search, which may follow the inner horizon) and data/stats_AH2.dat (the
outer-horizon search, AH_outer_start_time).  --extra adds horizon points from
other stats files (e.g. other resolutions).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

argv = sys.argv[1:]
opts, args, extra = {}, [], []
i = 0
while i < len(argv):
    if argv[i] == '--extra':
        extra.append(argv[i + 1].rsplit('=', 1)); i += 2
    elif argv[i] in ('--diag', '--title'):
        opts[argv[i]] = argv[i + 1]; i += 2
    elif argv[i].startswith('--'):
        opts[argv[i]] = float(argv[i + 1]); i += 2
    else:
        args.append(argv[i]); i += 1
out, run = args
Jst, Mst = opts.get('--J'), opts.get('--M')
C = ['#257de0', '#f47230', '#00b894', '#f2a600']

def load_ah(f):
    a = np.loadtxt(f)
    a = a[~np.isnan(a[:, 2])]
    # columns: t file area mass |P| Mirr J chi chi_eq ...
    return a[:, 0], a[:, 3], np.abs(a[:, 6]), np.abs(a[:, 7]), np.abs(a[:, 8]), a[:, 5]

d = np.loadtxt(opts.get('--diag', f'{run}/rotating_bs_diagnostics.dat'))
if '--tmax' in opts:
    d = d[d[:, 0] <= opts['--tmax']]
fig, ax = plt.subplots(1, 4, figsize=(16, 3.8), constrained_layout=True)
t = d[:, 0]
ax[0].plot(t, d[:, 3] / d[0, 3], color=C[0], lw=2, label='$Q/Q_0$')
ax[0].plot(t, d[:, 4] / d[0, 4], color=C[1], lw=2, label=r'max$|\phi|$ / initial')
ax[0].plot(t, d[:, 5] / d[0, 5], color=C[2], lw=2, label=r'min$\,\chi$ / initial')
ax[0].plot(t, d[:, 6] / d[0, 6], color=C[3], lw=2, label=r'min$\,\alpha$ / initial')
ax[0].set_title('matter and gauge', fontsize=11)
ax[0].legend(frameon=False, fontsize=8)

for k, (f, lab, ls) in enumerate([(f'{run}/data/stats_AH2.dat', 'outer horizon', '-'),
                                  (f'{run}/data/stats_AH1.dat', 'first search (inner horizon)', ':')]):
    try:
        ta, M, J, chi, chieq, Mirr = load_ah(f)
    except OSError:
        continue
    kw = dict(color=C[0] if k == 0 else '#888888', lw=2, ls=ls, label=lab)
    ax[1].plot(ta, M, **kw)
    ax[2].plot(ta, J, **kw)
    ax[3].plot(ta, chi, **kw)
    if k == 0:
        ax[3].plot(ta, chieq, color=C[2], lw=1.5, ls='--', label='outer, from equator')
for j, (lab, f) in enumerate(extra):
    ta, M, J, chi, chieq, Mirr = load_ah(f)
    kw = dict(color=C[1 + j], marker='o', ms=5, ls='none', label=lab)
    ax[1].plot(ta, M, **kw); ax[2].plot(ta, J, **kw); ax[3].plot(ta, chi, **kw)
if Mst:
    ax[1].axhline(Mst, color='#666666', lw=1, ls='--', label=f'star $M$ = {Mst:.4g}')
if Jst:
    ax[2].axhline(Jst, color='#666666', lw=1, ls='--', label=f'star $J$ = {Jst:.4g}')
if Mst and Jst:
    ax[3].axhline(Jst / Mst**2, color='#666666', lw=1, ls='--',
                  label=f'star $J/M^2$ = {Jst / Mst**2:.3f}')
ax[1].set_title('horizon mass $M$ (Christodoulou)', fontsize=11)
ax[2].set_title('horizon $|J|$ about the axis', fontsize=11)
ax[3].set_title(r'dimensionless spin $\chi = |J|/M^2$', fontsize=11)
for a in ax:
    a.set_xlabel('t')
    a.grid(alpha=0.25, lw=0.5)
    for s in ['top', 'right']:
        a.spines[s].set_visible(False)
    a.legend(frameon=False, fontsize=8, loc='center right')
ax[0].legend(frameon=False, fontsize=8)
ax[3].set_ylim(0.70, 0.89)
fig.suptitle(opts.get('--title', 'Collapse of an unstable-branch rotating boson star (m = 1) to a Kerr black hole'), fontsize=12)
fig.savefig(out, dpi=130)
print('wrote', out)
