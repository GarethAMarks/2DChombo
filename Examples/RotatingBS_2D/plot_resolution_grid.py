#!/usr/bin/env python3
"""
Resolution comparison for several stars (one row per star).

usage: plot_resolution_grid.py OUT.png TITLE
           "row label|Q_solver|lowlabel=dir|medlabel=dir" ...

Columns: Q/Q_solver - 1, max|phi| relative to t = 0, min chi relative to
t = 0, and the L2 Hamiltonian constraint.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COLORS = ['#257de0', '#f47230', '#00b894', '#f2a600']
out, title, rows = sys.argv[1], sys.argv[2], sys.argv[3:]
fig, ax = plt.subplots(len(rows), 4, figsize=(15, 2.7 * len(rows)),
                       constrained_layout=True, squeeze=False)
for r, spec in enumerate(rows):
    parts = spec.split('|')
    label, Q0 = parts[0], float(parts[1])
    for k, run in enumerate(parts[2:]):
        lab, d = run.rsplit('=', 1)
        a = np.loadtxt(f'{d}/rotating_bs_diagnostics.dat')
        t = a[:, 0]
        kw = dict(color=COLORS[k], lw=2, label=lab)
        ax[r, 0].plot(t, a[:, 3] / Q0 - 1, **kw)
        ax[r, 1].plot(t, a[:, 4] / a[0, 4] - 1, **kw)
        ax[r, 2].plot(t, a[:, 5] / a[0, 5] - 1, **kw)
        ax[r, 3].semilogy(t, a[:, 1], **kw)
    ax[r, 0].set_ylabel(label, fontsize=10)
    ax[r, 0].legend(frameon=False, fontsize=8)
titles = ['$Q/Q_{\\rm solver}-1$', 'max$|\\phi|$ / initial $-1$',
          'min $\\chi$ / initial $-1$', '$\\|\\mathcal{H}\\|_2$']
for c, ti in enumerate(titles):
    ax[0, c].set_title(ti, fontsize=11)
    ax[-1, c].set_xlabel('t')
for a in ax.ravel():
    a.grid(alpha=0.25, lw=0.5)
    for s in ['top', 'right']:
        a.spines[s].set_visible(False)
fig.suptitle(title, fontsize=12)
fig.savefig(out, dpi=130)
print('wrote', out)
