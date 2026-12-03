#!/usr/bin/env python3
"""
Symbolic verification of the generalised ("twist-compatible") cartoon rules.

Setting.  Cartesian coordinates (x, y, z); the symmetry axis is x, the
computational half-plane is z = 0, y > 0 (the 2DChombo convention: the
cartoon coordinate is y, the suppressed direction is called w = z).
The rotation about x by an angle p is

    R(p) = [[1, 0, 0], [0, cos p, -sin p], [0, sin p, cos p]],

so the Killing vector is xi = d_p = -z d_y + y d_z.

Every evolved object is assumed to obey

    T(R(p) X) = R(p) . T(X) . R(p)^T       (rank-2, any index position)
    V(R(p) X) = R(p) . V(X)                (vectors / covectors)
    s(R(p) X) = s(X)                       (scalars: chi, K, Theta, lapse)
    Phi(R(p) X) = exp(i m p) Phi(X)        (the boson-star field, charge m)

i.e. the geometry is axisymmetric (the Lie derivative along xi vanishes) but
*nothing* is assumed about reflection z -> -z, so the "twist" components
T_xz, T_yz, V^z are allowed to be non-zero.  Write L for the infinitesimal
generator acting on the *values* of a field (index rotation + charge):

    L s = 0,  L V = G V,  L T = G T + T G^T,  L Phi = i m Phi,
    G = dR/dp |_{p=0} = [[0,0,0],[0,0,-1],[0,1,0]].

CLAIM (checked below for completely generic fields): on the plane z = 0, y > 0,

    d_z  F = (L F) / y
    d_xz F = (L d_x F) / y
    d_yz F = (L d_y F) / y - (L F) / y^2
    d_zz F = (L^2 F) / y^2 + (d_y F) / y

where on the right-hand side only values and x,y-derivatives *on the plane*
appear.  These are all the z-derivatives a second-order system needs.

The script builds each field from arbitrary functions of (x, rho) via the
symmetry, differentiates the full 3D expression, sets z = 0 and compares.
"""
import sympy as sp

x, z = sp.symbols('x z', real=True)
y = sp.symbols('y', positive=True)
m = sp.symbols('m', integer=True)

rho = sp.sqrt(y**2 + z**2)
p = sp.atan2(z, y)


def R(a):
    return sp.Matrix([[1, 0, 0], [0, sp.cos(a), -sp.sin(a)], [0, sp.sin(a), sp.cos(a)]])


G = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
assert sp.simplify(sp.diff(R(sp.Symbol('a')), sp.Symbol('a')).subs(sp.Symbol('a'), 0) - G) == sp.zeros(3)

# plane values of a generic field: arbitrary functions f(x, y)
def gen(name):
    return sp.Function(name)(x, y)


def on_plane(expr):
    """value of a 3D expression at z = 0 (y > 0)"""
    return sp.simplify(expr.subs(z, 0))


def lift(fbar):
    """f(x,y) -> f(x,rho) : plane field evaluated off-plane via rho"""
    return fbar.subs(y, rho)


def check(name, F3d, Fbar, Lop):
    """F3d: 3D field (sympy Matrix or scalar); Fbar: plane values (same shape)
    Lop: generator acting on plane values"""
    as_mat = lambda e: e if isinstance(e, sp.MatrixBase) else sp.Matrix([e])
    F3d, Fbar = as_mat(F3d), as_mat(Fbar)
    LF = as_mat(Lop(Fbar))
    LLF = as_mat(Lop(LF))
    L_dx = as_mat(Lop(Fbar.diff(x)))
    L_dy = as_mat(Lop(Fbar.diff(y)))
    rules = {
        'd_z ': (F3d.diff(z), LF / y),
        'd_xz': (F3d.diff(x, z), L_dx / y),
        'd_yz': (F3d.diff(y, z), L_dy / y - LF / y**2),
        'd_zz': (F3d.diff(z, 2), LLF / y**2 + Fbar.diff(y) / y),
        # sanity: the plane is reproduced and in-plane derivatives commute
        'value': (F3d, Fbar),
        'd_y ': (F3d.diff(y), Fbar.diff(y)),
        'd_xy': (F3d.diff(x, y), Fbar.diff(x, y)),
        'd_yy': (F3d.diff(y, 2), Fbar.diff(y, 2)),
    }
    ok = True
    for k, (full, rule) in rules.items():
        diff = (full.applyfunc(on_plane) - rule).applyfunc(sp.simplify)
        good = diff == sp.zeros(*diff.shape)
        ok &= good
        print(f'  {name:22s} {k}: {"OK" if good else "FAIL"}')
        if not good:
            print(diff)
    return ok


all_ok = True

# --- scalar (chi, K, Theta, lapse) -----------------------------------------
s = gen('s')
all_ok &= check('scalar', lift(s), s, lambda f: 0 * f)

# --- charged scalar Phi = exp(i m p) F(x, rho), F complex ------------------
a, b = gen('a'), gen('b')
Phi3d = sp.exp(sp.I * m * p) * (lift(a) + sp.I * lift(b))
all_ok &= check('charged scalar (cplx)', Phi3d, a + sp.I * b, lambda f: sp.I * m * f)
# real form used in the code: L(phi_Re, phi_Im) = (-m phi_Im, m phi_Re)
re_im_3d = sp.Matrix([sp.cos(m * p) * lift(a) - sp.sin(m * p) * lift(b),
                      sp.sin(m * p) * lift(a) + sp.cos(m * p) * lift(b)])
all_ok &= check('charged scalar (Re,Im)', re_im_3d, sp.Matrix([a, b]),
                lambda v: sp.Matrix([-m * v[1], m * v[0]]))

# --- vector (shift, B, Gamma^i, d_i of scalars) -----------------------------
vbar = sp.Matrix([gen('v1'), gen('v2'), gen('v3')])
V3d = R(p) * vbar.applyfunc(lift)
all_ok &= check('vector', V3d, vbar, lambda v: G * v)

# --- symmetric rank-2 tensor (h_ij, A_ij) ----------------------------------
names = [['t11', 't12', 't13'], ['t12', 't22', 't23'], ['t13', 't23', 't33']]
Tbar = sp.Matrix(3, 3, lambda i, j: gen(names[i][j]))
T3d = R(p) * Tbar.applyfunc(lift) * R(p).T
all_ok &= check('sym tensor', T3d, Tbar, lambda T: G * T + T * G.T)

# --- explicit component form of L on a symmetric tensor (used in the code) -
T = sp.Matrix(3, 3, lambda i, j: sp.Symbol(names[i][j]))
LT = G * T + T * G.T
expected = sp.Matrix([[0, -T[0, 2], T[0, 1]],
                      [-T[0, 2], -2 * T[1, 2], T[1, 1] - T[2, 2]],
                      [T[0, 1], T[1, 1] - T[2, 2], 2 * T[1, 2]]])
good = sp.simplify(LT - expected) == sp.zeros(3)
print('  explicit L(T) component table:', 'OK' if good else 'FAIL')
all_ok &= good

# --- parity across the axis: T(x,-y,0) = R(pi) T(x,y,0) R(pi)^T -------------
Rpi = R(sp.pi)
print('  parity under y -> -y (R(pi) = diag(1,-1,-1)):')
print('    vector  :', [Rpi[i, i] for i in range(3)])
print('    tensor  :', {f'{"xyz"[i]}{"xyz"[j]}': Rpi[i, i] * Rpi[j, j]
                        for i in range(3) for j in range(i, 3)})
print('    Phi     : (-1)^m')

print('\nALL CARTOON RULES VERIFIED' if all_ok else '\nSOME CHECKS FAILED')
raise SystemExit(0 if all_ok else 1)
