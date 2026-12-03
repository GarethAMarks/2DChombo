#!/usr/bin/env python3
"""
Explicit component form of the generalised cartoon rules (the "twist
corrections"), printed as a Markdown table.  For every evolved component F,
the out-of-plane derivatives on z = 0 are

    d_z F  = (L F)/y,  d_xz F = (L d_x F)/y,  d_yz F = (L d_y F)/y - (L F)/y^2,
    d_zz F = (L^2 F)/y^2 + (d_y F)/y,

(verified in cartoon_rules.py).  Terms that contain a twist component
(T_xz, T_yz, V^z) or the azimuthal number m vanish in the twist-free,
m = 0 case; those are the corrections the original cartoon code lacks.
"""
import sympy as sp

y, m = sp.symbols('y m', positive=True)
G = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])


def table_sym(name):
    T = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'{name}_{"xyz"[min(i,j)]}{"xyz"[max(i,j)]}'))
    dT = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'd_y{name}_{"xyz"[min(i,j)]}{"xyz"[max(i,j)]}'))
    L = lambda X: G * X + X * G.T
    rows = []
    for i, j in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]:
        comp = f'{name}_{"xyz"[i]}{"xyz"[j]}'
        dz = sp.simplify(L(T)[i, j] / y)
        dzz = sp.expand(L(L(T))[i, j] / y**2 + dT[i, j] / y)
        rows.append((comp, dz, dzz))
    return rows


def table_vec(name):
    V = sp.Matrix([sp.Symbol(f'{name}^{c}') for c in 'xyz'])
    dV = sp.Matrix([sp.Symbol(f'd_y{name}^{c}') for c in 'xyz'])
    return [(f'{name}^{"xyz"[i]}', sp.simplify((G * V)[i] / y),
             sp.expand((G * G * V)[i] / y**2 + dV[i] / y)) for i in range(3)]


def table_scalar():
    a, b, da, db = sp.symbols('phi phi_Im d_yphi d_yphi_Im')
    v = sp.Matrix([a, b])
    Lm = sp.Matrix([[0, -m], [m, 0]])
    dv = sp.Matrix([da, db])
    return [(n, sp.simplify((Lm * v)[i] / y), sp.expand((Lm * Lm * v)[i] / y**2 + dv[i] / y))
            for i, n in enumerate(['phi', 'phi_Im'])]


twist_syms = set()
for nm in ['h', 'A']:
    twist_syms |= {sp.Symbol(f'{nm}_xz'), sp.Symbol(f'{nm}_yz'),
                   sp.Symbol(f'd_y{nm}_xz'), sp.Symbol(f'd_y{nm}_yz')}
for nm in ['beta', 'Gamma']:
    twist_syms |= {sp.Symbol(f'{nm}^z'), sp.Symbol(f'd_y{nm}^z')}


def split(expr):
    """(twist-free part, twist/m correction)"""
    sub = {s: 0 for s in twist_syms}
    sub[m] = 0
    free = sp.expand(expr).subs(sub)
    return sp.simplify(free), sp.simplify(sp.expand(expr) - free)


print('| component | d_z F | d_zz F | twist-free part of d_zz F | twist / m correction to d_zz F |')
print('|---|---|---|---|---|')
for rows in [table_sym('h'), table_vec('beta'), table_scalar()]:
    for comp, dz, dzz in rows:
        free, corr = split(dzz)
        f = lambda e: '`' + sp.sstr(e) + '`'
        print(f'| {comp} | {f(dz)} | {f(dzz)} | {f(free)} | {f(corr)} |')
print('\n(A_ij is treated exactly like h_ij, and Gamma^i and B^i like beta^i.)')
