#!/usr/bin/env python3
"""compare two RHS dumps (one line per point, 29 columns in twist-cartoon order)"""
import sys
import numpy as np
names = ("chi h11 h12 h13 h22 h23 h33 K A11 A12 A13 A22 A23 A33 Theta G1 G2 G3 "
         "lapse s1 s2 s3 B1 B2 B3 phi phi_Im Pi Pi_Im").split()
a, b = np.atleast_2d(np.loadtxt(sys.argv[1])), np.atleast_2d(np.loadtxt(sys.argv[2]))
cols = [names.index(c) for c in sys.argv[4].split(',')] if len(sys.argv) > 4 else range(29)
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-12
worst = 0
for i in cols:
    scale = max(np.abs(a[:, i]).max(), np.abs(b[:, i]).max(), 1e-300)
    rel = np.abs(a[:, i] - b[:, i]).max() / scale
    worst = max(worst, rel)
    print(f'  {names[i]:7s} max|rhs| = {scale:.3e}   max rel diff = {rel:.2e}')
print(f'  worst relative difference {worst:.2e} ->', 'PASS' if worst < tol else 'FAIL')
sys.exit(0 if worst < tol else 1)
