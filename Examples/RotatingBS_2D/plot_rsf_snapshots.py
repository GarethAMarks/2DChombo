#!/usr/bin/env python3
"""
Snapshots of the real scalar field rsf (and |phi| contours of the star) from
the plot files of a RotatingBS_2D run built with RSF=TRUE.

usage: plot_rsf_snapshots.py OUT.png RUN_DIR step1 step2 ... [--center 128]
       [--extent 45]

Each panel shows rsf on the finest data covering the (x, y) half plane
around the star centre (x = axis, y = cylindrical radius), mirrored to y < 0.
"""
import sys
import glob
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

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
out, run, steps = args[0], args[1], args[2:]
xc = float(opts.get('--center', 128.))
ext = float(opts.get('--extent', 45.))


def sample(fn, var, X, Y):
    """value of var at points (X, Y) from the finest level covering each"""
    f = h5py.File(fn, 'r')
    names = [f.attrs['component_%d' % i].decode() for i in range(f.attrs['num_components'])]
    nc, ic = len(names), names.index(var)
    res = np.full(X.shape, np.nan)
    for lev in range(f.attrs['num_levels']):
        g = f['level_%d' % lev]
        dx = g.attrs['dx']
        data = g['data:datatype=0'][:]
        off = 0
        for b in g['boxes'][:]:
            nx, ny = b[2] - b[0] + 1, b[3] - b[1] + 1
            blk = data[off:off + nc * nx * ny].reshape(nc, ny, nx)[ic]
            off += nc * nx * ny
            ii = np.floor(X / dx).astype(int) - b[0]
            jj = np.floor(Y / dx).astype(int) - b[1]
            m = (ii >= 0) & (ii < nx) & (jj >= 0) & (jj < ny)
            res[m] = blk[jj[m], ii[m]]
    return res, f.attrs['time']


n = len(steps)
fig, axes = plt.subplots(1, n, figsize=(3.2 * n, 3.4), squeeze=False)
xs = np.linspace(xc - ext, xc + ext, 361)
ys = np.linspace(-ext, ext, 361)
X, Y = np.meshgrid(xs, ys)
vmax = None
for k, st in enumerate(steps):
    fn = glob.glob('%s/hdf5/*Plt_%06d.2d.hdf5' % (run, int(st)))[0]
    v, t = sample(fn, 'rsf', X, np.abs(Y))
    if vmax is None:
        vmax = np.nanmax(np.abs(v))
    ax = axes[0][k]
    ax.imshow(v, origin='lower', extent=[-ext, ext, -ext, ext], cmap='RdBu_r',
              vmin=-vmax, vmax=vmax)
    try:
        rho, _ = sample(fn, 'rho', X, np.abs(Y))
        ax.contour(xs - xc, ys, rho, levels=[0.1 * np.nanmax(rho)], colors='k',
                   linewidths=0.8)
    except ValueError:
        pass
    ax.set_title('t = %g' % t, fontsize=10)
    ax.set_xlabel('x (axis)')
    if k == 0:
        ax.set_ylabel('y')
fig.suptitle('real scalar field (colour, range +-%.2g); star: rho = 0.1 max (black)' % vmax,
             fontsize=10)
fig.tight_layout()
fig.savefig(out, dpi=130)
print('wrote', out)
