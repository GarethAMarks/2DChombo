#!/usr/bin/env python3
"""
Plot rotating_bs_diagnostics.dat of one or more runs.

usage: plot_diagnostics.py OUT.png label1=run_dir1 [label2=run_dir2 ...]
          [--omega 0.9] [--Q 1.152409519595] [--title TITLE]

Panels: max|phi|, relative change of the Noether charge Q, L2 Hamiltonian and
momentum constraints, min chi, and the oscillation frequency d(phase)/dt
(sliding fit).  omega and Q are the solver's values for the initial model.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COLORS = ['#257de0', '#f47230', '#00b894', '#f2a600']  # fixed categorical order
argv = sys.argv[1:]
opts, args = {}, []
i = 0
while i < len(argv):
    if argv[i].startswith('--'):
        opts[argv[i]] = argv[i + 1]
        i += 2
    else:
        args.append(argv[i])
        i += 1
omega = float(opts.get('--omega', 0.9))
Q0 = float(opts.get('--Q', 1.152409519595))
out = args[0]
runs = []
for a in args[1:]:
    if '=' in a:
        label, d = a.rsplit('=', 1)
        runs.append((label, np.loadtxt(f'{d}/rotating_bs_diagnostics.dat')))

fig, ax = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
ax = ax.ravel()
for (label, d), c in zip(runs, COLORS):
    t = d[:, 0]
    kw = dict(color=c, lw=2, label=label)
    ax[0].plot(t, d[:, 4], **kw)
    ax[1].plot(t, d[:, 3] / Q0 - 1, **kw)
    ax[2].semilogy(t, d[:, 1], **kw)
    ax[3].semilogy(t, d[:, 2], **kw)
    ax[4].plot(t, d[:, 5], **kw)
    ph = np.unwrap(d[:, 9])
    # local frequency from a fit over a window of ~ 2 periods
    w = max(3, int(round(14 / np.median(np.diff(t)))))
    tf, om = [], []
    for i in range(0, len(t) - w, max(1, w // 4)):
        p = np.polyfit(t[i:i + w], ph[i:i + w], 1)
        tf.append(t[i + w // 2])
        om.append(p[0])
    ax[5].plot(tf, om, **kw)
ax[5].axhline(omega, color='#666666', lw=1, ls='--', label=f'solver $\\omega$ = {omega:.4g}')
titles = ['max $|\\phi|$', '$Q/Q_{\\rm solver}-1$', '$\\|\\mathcal{H}\\|_2$',
          '$\\|\\mathcal{M}\\|_2$', 'min $\\chi$', 'oscillation frequency $d(\\arg\\phi)/dt$']
for a, ti in zip(ax, titles):
    a.set_title(ti, fontsize=11)
    a.set_xlabel('t')
    a.grid(alpha=0.25, lw=0.5)
    for s in ['top', 'right']:
        a.spines[s].set_visible(False)
ax[0].legend(frameon=False, fontsize=9)
ax[5].legend(frameon=False, fontsize=9)
fig.suptitle(opts.get('--title', 'Rotating mini boson star, m = 1, $\\omega$ = 0.9: axisymmetric CCZ4 evolution'), fontsize=12)
fig.savefig(out, dpi=150)
print('wrote', out)
