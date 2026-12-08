# Twist-compatible cartoon method

This branch (`twist`) extends 2DChombo's axisymmetric (cartoon) CCZ4 evolution so that it can
evolve spacetimes **with twist**, in particular rotating boson stars with azimuthal number
$m\ge 1$, whose scalar field is $\Phi\propto e^{i(m\varphi+\omega t)}$.

Contents

1. [The existing, twist-free cartoon method](#1-the-existing-twist-free-cartoon-method)
2. [What rotation breaks](#2-what-rotation-breaks)
3. [Generalised cartoon rules](#3-generalised-cartoon-rules)
4. [Implementation](#4-implementation)
5. [Verification](#5-verification)
6. [Initial data from the rotating BS solver](#6-initial-data-from-the-rotating-bs-solver)
7. [Example: a diffuse rotating boson star](#7-example-a-diffuse-rotating-boson-star)
8. [Notes and limitations](#8-notes-and-limitations)

---

## 1. The existing, twist-free cartoon method

Code: `Source/Cartoon/` (`CCZ4Cartoon`, `CCZ4CartoonGeometry`, `ConstraintsCartoon`, ...), used by
`Examples/ScalarField_2D`.

**Geometry of the grid.** The 2D grid is the half plane $z=0$, $y>0$ of 3D Cartesian
coordinates, with $x$ the symmetry axis and $y$ the cylindrical radius (`coords.y` is the
"cartoon coordinate", `dI = 1`). The suppressed direction $z$ is called $w$. Cells are
cell-centred, so $y\ge \Delta x/2$ and the $1/y$ factors below are never evaluated on the axis.
Across the axis a reflective boundary with per-variable parity is used.

**Assumptions.** The method of Pretorius (2005) / Cook et al. (2016) ("modified cartoon") assumes
two symmetries:

* **axisymmetry**, the Lie derivative along $\xi=y\partial_z - z\partial_y$ vanishes, *and*
* **reflection symmetry** $z\to -z$ (equivalently $\varphi\to-\varphi$): no rotation.

With both, on the plane the components with one $z$ index vanish,
$\gamma_{xz}=\gamma_{yz}=K_{xz}=K_{yz}=\beta^z=\tilde\Gamma^z=0$, and the only extra-dimensional
component is $\gamma_{zz}=\gamma_{\varphi\varphi}/y^2$. The evolved set is therefore
$\chi,\ \tilde h_{xx},\tilde h_{xy},\tilde h_{yy},\ \tilde h_{ww},\ K,\ \tilde A_{xx},\tilde A_{xy},
\tilde A_{yy},\ \tilde A_{ww},\ \Theta,\ \tilde\Gamma^{x,y},\ \alpha,\ \beta^{x,y},\ B^{x,y}$ and the
complex scalar $(\phi,\phi_{\rm Im},\Pi,\Pi_{\rm Im})$.

**Extra-dimensional terms.** All $z$-derivatives are eliminated with the symmetry, e.g.
$\partial_z\beta^z=\beta^y/y$, $\partial_z^2 f=\partial_y f/y$ for scalars, and
$\Gamma^i{}_{ww}$, $R_{ww}$ written with $1/y$, $1/y^2$ "regularisation" terms (`chris_ww`,
`reg_03`, `reg_04`, `reg_08`, `reg_09`, `reg12`, `divshift`, `divshift_w` in
`CCZ4Cartoon.impl.hpp` and `CCZ4CartoonGeometry.hpp`), written for a general number
`nS = GR_SPACEDIM - CH_SPACEDIM` of suppressed dimensions. The ww-equations are evolved
separately (`rhs.hww`, `rhs.Aww`). The scalar field is assumed axisymmetric as well, i.e.
$m=0$: its only cartoon term is $\gamma^{ww}\partial_z^2\phi = \chi\tilde h^{ww}\partial_y\phi/y$.

**What the tests show about it** (Section 5, test 3): on data that obey the algebraic identities of
CCZ4 ($\det\tilde h=1$, $\tilde h^{ij}\tilde A_{ij}=0$, $\tilde\Gamma^i=\tilde h^{jk}\tilde\Gamma^i{}_{jk}$),
the existing code agrees with a genuine 3D CCZ4 evaluation to round-off in every equation. Two
points are worth knowing:

* The cartoon Ricci and $\tilde\Gamma^i$ equations use those identities implicitly. On data that
  violate them (e.g. $\det\tilde h\ne1$ in the derivatives) they differ from the 3D equations by
  terms of the size of the violation. This is harmless in practice because `TraceARemovalCartoon`
  enforces them, but it means the old and new code agree only up to constraint violations
  during an evolution.
* The scalar-field Laplacian uses the *evolved* $\tilde\Gamma^i$, while GRChombo's 3D
  `ComplexScalarField` uses $\tilde h^{jk}\tilde\Gamma^i{}_{jk}$ computed from the metric. They differ
  by the $Z^i$ constraint only.

## 2. What rotation breaks

For a rotating star the metric has $g_{t\varphi}\neq0$, i.e. a shift $\beta^\varphi$: on the plane
this is $\beta^z = y\,\beta^\varphi\ne0$. Then $K_{x\varphi},K_{\rho\varphi}\ne0$, i.e.
$K_{xz},K_{yz}\neq0$, and during the evolution the Gamma-driver also generates $\tilde\Gamma^z$,
$B^z$ and, in general, $\tilde h_{xz},\tilde h_{yz}$. The field
$\Phi = e^{im\varphi}F(x,\rho)$ is **not** axisymmetric: $\partial_z\Phi = im\Phi/y\ne0$, so its
momentum density has a $z$ component, $S_z \ne 0$, which sources $K_{xz},K_{yz}$ through the
momentum constraint. None of these can be represented by the twist-free variables: setting them to
zero (`zero_twist = true` in the example) violates the $z$ momentum constraint by
$-8\pi S_z$ (Section 7).

## 3. Generalised cartoon rules

Keep axisymmetry, drop the reflection symmetry. Let $R(p)$ be the rotation by $p$ about $x$ and
$G = R'(0) = \begin{pmatrix}0&0&0\\0&0&-1\\0&1&0\end{pmatrix}$. Every evolved object obeys

| object | symmetry | generator $L$ acting on the values |
|---|---|---|
| scalar $s$ ($\chi,K,\Theta,\alpha$) | $s(RX)=s(X)$ | $Ls=0$ |
| vector $V$ ($\beta^i,B^i,\tilde\Gamma^i$) | $V(RX)=RV(X)$ | $LV=GV=(0,-V^z,V^y)$ |
| sym. tensor $T$ ($\tilde h_{ij},\tilde A_{ij}$) | $T(RX)=RT(X)R^{\rm T}$ | $LT=GT+TG^{\rm T}$ |
| boson-star field $\Phi=\phi+i\phi_{\rm Im}$ (and $\Pi$) | $\Phi(RX)=e^{imp}\Phi(X)$ | $L\Phi=im\Phi$, i.e. $L(\phi,\phi_{\rm Im})=(-m\phi_{\rm Im},m\phi)$ |

($\tilde\Gamma^i$ is not a tensor, but it transforms as a vector under the *linear* map $R$.)
Writing a field off the plane as $F(x,\rho\cos p,\rho\sin p)=e^{pL}F(x,\rho,0)$ and using, at $z=0$,
$\partial_z p = 1/y$, $\partial_z\rho=0$, $\partial_z^2\rho=1/y$, $\partial_z^2p=0$,
$\partial_y\partial_z p=-1/y^2$, one gets for **any** of the objects above

$$
\partial_z F=\frac{LF}{y},\qquad
\partial_x\partial_z F=\frac{L\,\partial_xF}{y},\qquad
\partial_y\partial_z F=\frac{L\,\partial_yF}{y}-\frac{LF}{y^2},\qquad
\partial_z^2F=\frac{L^2F}{y^2}+\frac{\partial_yF}{y},
$$

with only plane values and $x,y$ derivatives on the right. These are all the $z$-derivatives a
second-order system needs. They are verified symbolically for completely generic fields in
[`derivations/cartoon_rules.py`](derivations/cartoon_rules.py) (sympy builds the full 3D field
from arbitrary functions of $(x,\rho)$, differentiates it and compares on $z=0$).

**The twist corrections.** In components (from
[`derivations/twist_terms_table.py`](derivations/twist_terms_table.py); $A_{ij}$ like $h_{ij}$,
$\tilde\Gamma^i, B^i$ like $\beta^i$):

| component | $\partial_z F$ | $\partial_z^2F$ | twist / $m$ correction to $\partial_z^2F$ |
|---|---|---|---|
| $h_{xx}$ | $0$ | $\partial_yh_{xx}/y$ | $0$ |
| $h_{xy}$ | $-h_{xz}/y$ | $\partial_yh_{xy}/y-h_{xy}/y^2$ | $0$ |
| $h_{xz}$ | $h_{xy}/y$ | $\partial_yh_{xz}/y-h_{xz}/y^2$ | all of it |
| $h_{yy}$ | $-2h_{yz}/y$ | $\partial_yh_{yy}/y+2(h_{zz}-h_{yy})/y^2$ | $0$ |
| $h_{yz}$ | $(h_{yy}-h_{zz})/y$ | $\partial_yh_{yz}/y-4h_{yz}/y^2$ | all of it |
| $h_{zz}$ | $2h_{yz}/y$ | $\partial_yh_{zz}/y+2(h_{yy}-h_{zz})/y^2$ | $0$ |
| $\beta^x$ | $0$ | $\partial_y\beta^x/y$ | $0$ |
| $\beta^y$ | $-\beta^z/y$ | $\partial_y\beta^y/y-\beta^y/y^2$ | $0$ |
| $\beta^z$ | $\beta^y/y$ | $\partial_y\beta^z/y-\beta^z/y^2$ | all of it |
| $\phi$ | $-m\phi_{\rm Im}/y$ | $\partial_y\phi/y-m^2\phi/y^2$ | $-m^2\phi/y^2$ |
| $\phi_{\rm Im}$ | $m\phi/y$ | $\partial_y\phi_{\rm Im}/y-m^2\phi_{\rm Im}/y^2$ | $-m^2\phi_{\rm Im}/y^2$ |

Twist-free and with $m=0$, the first $z$-derivatives of the even components
($h_{xx},h_{xy},h_{yy},h_{zz},\beta^{x,y},\phi$) vanish and only their second derivatives
survive, which is what the original code implements. With twist, also the first derivatives
$\partial_zh_{xy}=-h_{xz}/y$, $\partial_zh_{yy}=-2h_{yz}/y$, $\partial_z\beta^y=-\beta^z/y$,
$\partial_z\phi=-m\phi_{\rm Im}/y$, ... are non-zero, and they enter every Christoffel symbol,
$\partial_i\beta^i$, the advection $\beta^z\partial_z$, the stress tensor ($S_z$) and so on. The
mixed derivatives $\partial_x\partial_z$, $\partial_y\partial_z$ (zero without twist) are needed
as well, e.g. in $\tilde h^{xz}\partial_x\partial_z\alpha$-type terms of the Ricci tensor and
$\tilde h^{jk}\partial_j\partial_k\beta^i$.

**Regularity / parity across the axis.** The point $(x,-y,0)$ is $R(\pi)(x,y,0)$ with
$R(\pi)=\mathrm{diag}(1,-1,-1)$, so $T_{ij}\to s_is_jT_{ij}$, $V^i\to s_iV^i$ with $s=(+,-,-)$, and
$\Phi\to(-1)^m\Phi$. Hence $h_{xy},h_{xz}$ (and $A$) are odd, $h_{yz}$ is **even**; $\beta^y,\beta^z$
odd; $\phi,\Pi$ odd for odd $m$, even for even $m$. These go into `vars_parity`.

## 4. Implementation

Rather than adding hand-derived twist terms to each equation of `CCZ4Cartoon`, the new code
stores **all 3D Cartesian components on the plane** and evaluates the ordinary 3D equations, with
the $z$-derivatives supplied by the rules above. This keeps every equation identical to 3D GRChombo
and makes each piece testable on its own.

| file (`Source/CartoonTwist/`) | content |
|---|---|
| `CCZ4CartoonTwistUserVariables.hpp` | 29 variables: `chi`, `h11 h12 h13 h22 h23 h33`, `K`, `A11..A33`, `Theta`, `Gamma1..3`, `lapse`, `shift1..3`, `B1..3`, `phi phi_Im Pi Pi_Im` (index 3 = $w=z$; this is exactly GRChombo's 3D layout) |
| `CartoonTwistLift.hpp` | the generator $L$ on the whole variable array and the lift (values, $\partial_{x,y}$, $\partial^2_{xx,xy,yy}$) → full 3D first and second derivatives; $\beta^z\partial_z$ advection |
| `CCZ4CartoonTwistCore.hpp` | point-wise 3D CCZ4 + moving-puncture gauge + complex scalar RHS and constraints, a 3D transcription of GRChombo's `CCZ4RHS`, `CCZ4Geometry::compute_ricci_Z`, `MovingPunctureGauge`, `MatterCCZ4RHS`, `ComplexScalarField`. Chombo-independent. |
| `CCZ4CartoonTwist.hpp` | Chombo compute classes: `CCZ4CartoonTwist<potential_t>` (RHS), `GammaCartoonTwistCalculator`, `TraceARemovalTwist`, `ConstraintsCartoonTwist` |
| `RotatingBSInitialData.hpp` | reader/interpolator for the rotating BS solver's `bs3d_cartesian.dat` and the initial-data compute class |
| `AHFunctionTwist.hpp` | expansion function for the apparent horizon finder (section 4.1) |
| `KerrTwistInitialData.hpp` | quasi-isotropic Kerr with its spin along the axis (test data for the horizon finder) |

Per cell: load the 29 variables, take the usual 4th-order $x,y$ derivatives (all variables),
lift, evaluate the 3D RHS, add Kreiss–Oliger dissipation in $x,y$. The azimuthal number $m$ is a
run-time parameter (`m_azimuthal`); $m=0$ with zero twist reproduces the old method.
The original `Source/Cartoon` code is untouched.

### 4.1 Apparent horizons

The 2D finder (`Source/ApparentHorizonFinder`, GRChombo's, with PETSc) solves for a curve
$r=F(\theta)$ in the $(x,y)$ half plane; the horizon is its surface of revolution. Its level
function $\mathcal L(x,\rho)=r-F(\theta)$ is a scalar, so on the plane $\partial_z\mathcal L=
\partial_{xz}\mathcal L=\partial_{yz}\mathcal L=0$ and $\partial_{zz}\mathcal L=\partial_y\mathcal L/y$,
while the metric's $z$-derivatives come from the same rule as the evolution,
$\partial_z\gamma_{ij}=(L\gamma)_{ij}/y$. `ExpansionFunctionTwist` then evaluates
$\Theta=(\gamma^{ab}-s^as^b)D_aD_b\mathcal L/|D\mathcal L|-K+s^as^bK_{ab}$ with full 3D tensors, so
$\gamma_{xz},\gamma_{yz},K_{xz},K_{yz}$ (the twist) enter exactly. The area element of the surface
of revolution includes the cross term: with $t^a$ the curve's tangent and
$\varphi^a=(0,0,y)$, $dA=\sqrt{q_{uu}q_{\varphi\varphi}-q_{u\varphi}^2}\,du\,d\varphi$ with
$q_{u\varphi}=y\,\gamma_{az}t^a$. The horizon angular momentum is
$J=\frac1{8\pi}\oint\varphi^as^bK_{ab}\,dA$ (the 3D finder's formula), the mass the
Christodoulou mass $M^2=M_{\rm irr}^2+J^2/(4M_{\rm irr}^2)$, $M_{\rm irr}=\sqrt{A/16\pi}$, and a second
spin estimate comes from the area and the equator length (the longest rotation orbit). For the
2D cartoon with this function the stats file `stats_AH1.dat` gains the columns irreducible mass,
J (axis), dimensionless spin and dimensionless spin (equator); the existing twist-free cartoon
`ExpansionFunction` is unchanged.

Test (`Examples/RotatingBS_2D/params_kerr_ah_test.txt`, finest $\Delta x=1/32$, 41 points):

| $a/M$ | area (exact) | $M$ | $J$ | spin from equator |
|---|---|---|---|---|
| 0 | 50.26549 (50.26548) | 1.0000001 | 0 | 0.001 |
| 0.7 | 43.08109 (43.08111) | 0.9999989 | 0.699995 | 0.699995 |
| 0.95 | 32.98033 (32.98044) | 0.9999945 | 0.949986 | 0.949980 |

With $\varphi\to\varphi-\epsilon x$ ($\epsilon=0.5, 2$; nonzero $\gamma_{xz},\gamma_{yz}$) the $a=0.7$
results are unchanged to $10^{-6}$. Evolving $a=0.7$ to $t=60$ keeps $M$ to $5\times10^{-4}$ and $J$
to $2\times10^{-3}$ while the horizon grows to its trumpet size ($r\approx0.8$). Applied to the
collapse of an unstable $m=1$ star, the outer horizon has the star's $M$ and $J$ to $10^{-3}$
(`Examples/RotatingBS_2D/README.md`).

### 4.2 ADM mass and angular momentum

`ADMQuantitiesTwist` stores the integrands of GRChombo's 3D ADM mass and of the ADM angular
momentum about the axis,
$$M=\frac{1}{16\pi}\oint \chi^{-3/2}\,s^l\gamma^{jk}(\partial_j\gamma_{lk}-\partial_l\gamma_{jk})\,dA,\qquad
J=\frac{1}{8\pi}\oint s^i(K_{ij}-K\gamma_{ij})\,\phi^j\,dA,\quad \phi=(0,-z,y),$$
with full 3D tensors on $z=0$ ($\partial_z\gamma_{ij}=(\mathcal L\gamma)_{ij}/y$). They are per unit
flat area of a coordinate sphere, with no $2\pi y$ factor: `ADMQuantitiesExtraction` integrates them
over $\theta$ and $\varphi$ at `extraction_radii` and extrapolates in $1/r$.

**What was wrong with the old 2D ADM mass.** The original cartoon `ADMQuantities` integrand is
right (it agrees with the twist one to all digits on Kerr), but `ScalarField_2D` multiplied it by
$2\pi y$ and summed it over the *volume* with `AMRReductions::sum`, which is not the mass (for Kerr
$M=1$ on a $128\times 64$ box it gives 100). It also stored it in diagnostic variable 0 (`c_Ham`).
Now the integrand has no measure factor and the example integrates it over spheres
(`extraction_radii_ADM`).

| test (initial data) | $M_{\rm ADM}$ | expected | $J_{\rm ADM}$ | expected |
|---|---|---|---|---|
| Kerr $a=0.7$, unit test (`Tests/CartoonTwistTest`) | 0.99965 | 1 | 0.69956 | 0.7 |
| Kerr $a=0.7$, `params_adm_kerr_test.txt` | 0.99981 | 1 | 0.69995 | 0.7 |
| $m=1$ diffuse star ($\omega=0.9$) | 1.11847 | 1.11860 | 1.15204 | 1.15241 |
| $m=1$ unstable star ($\omega=0.6895$) | 1.24233 | 1.24248 | 1.28838 | 1.27955 |
| `ScalarField_2D`, spherical mini BS ($\phi_c=0.17$) | 0.71305 | 0.71305 (aspect) | | |

Radii 150 and 200 (from 25 to 200), extrapolated in $1/r$; $J$ is negative in the cartoon frame for
the solver's stars. The finite-radius values approach the limit as $\approx 1.5M^2/r$.
The boson-star numbers needed one fix in `RotatingBSInitialData`: it now interpolates the solver's
data in $u=r/(r+r_{\rm half})$ instead of $r$. The solver's radial nodes are compactified, with
spacing 30 to 170 at $r\sim 100$ to $300$, and cubics in $r$ on those nodes gave the far-field
derivatives errors of several per cent (the old mass at $r=200$ was 1.145 for the diffuse star and
0.41 for the unstable one). Near the star the change is negligible: $Q$ changes by $10^{-7}$ and
the initial $\|\mathcal H\|_2$ halves.

### 4.3 Performance

The right-hand side (`CCZ4CartoonTwist::compute`) is written for speed in a
few places where the straightforward form was costly. None of this changes
the equations or the stencils; results agree with the straightforward form
to rounding.

- **Direct lift.** `lift()` in `CartoonTwistLift.hpp` is the reference
  implementation of the rules of section 3: it builds every derivative of
  every variable through temporary copies. The evolution uses `lift_fast()`,
  which writes the 3D structs directly and builds second derivatives only for
  the variables whose second derivatives enter the equations (`Diff2Vars3`:
  chi, h, lapse, shift, the scalar fields). The unit tests check that the two
  give identical numbers.
- **Combined stencils.** For `FourthOrderDerivatives`, `in_plane_stencils()`
  loads the seven points of a variable along a direction once and forms the
  first and second derivative, the upwinded advection and the Kreiss-Oliger
  dissipation from the sums and differences of opposite points. The advection
  is written as `beta C + |beta| S`, where `C + S` and `C - S` are the two
  one-sided GRChombo stencils. Any other derivative class (or
  `-DCARTOONTWIST_GENERIC_STENCILS`) uses GRChombo's own routines.
- **No scalar `pow`.** `TraceARemovalTwist` needs `det(h)^(-1/3)` at every
  point several times per step; `inverse_cbrt()` uses four Newton iterations
  when `|det h - 1| < 0.1` (correct to rounding) and `pow` otherwise. The
  lapse condition skips `pow` when `lapse_power = 1`.
- **No zeroing of work arrays.** `simd<double>` zeroes itself on
  construction, and the work arrays of one grid point are about 45 kB with
  AVX-512. They are declared through `uninitialised<T>`; every entry is
  assigned before use.

Measured on one core (AVX-512, GCC 13) against the code before these
changes: 1.7 times faster for the m = 1, 2, 3 examples (1.5 to 1.7 on four
MPI ranks), with final states equal to about 1e-13. About half of the
remaining time is ghost-cell filling, copies and Runge-Kutta bookkeeping in
Chombo. That part shrinks with larger boxes: `max_box_size = 64` instead of
32 gave a further 1.2 on the 7-level m = 3 run on one core (fewer ghost
cells per interior cell). With many MPI ranks larger boxes leave fewer boxes
to distribute, so this is a choice per run.

## 5. Verification

`Tests/CartoonTwistTest/` (`build_tests.sh`, then `run_tests.sh`). Test data come from
`make_test_data.py`: every variable is a genuinely 3D, axisymmetric, *twisting* field built from
random smooth functions of $(x,\rho)$, evaluated in 100-digit arithmetic, so its exact plane
values, in-plane derivatives and full 3D derivatives are known.

| test | compares | result |
|---|---|---|
| `derivations/cartoon_rules.py` | the four rules vs differentiation of the full 3D field, for scalars, charged scalars, vectors, symmetric tensors (symbolic, generic) | exact |
| 1. `test_lift` | full RHS (all 29 equations) and constraints from 2D data + rules vs the same 3D core fed the exact 3D derivatives; $m=0,1,2,3$, with twist, with and without consistent data | $\le 7\times10^{-15}$ relative |
| 2. `test_grchombo3d` | the new 3D core vs **GRChombo's own 3D `CCZ4RHS::rhs_equation`** compiled with `CH_SPACEDIM = 3` (vacuum CCZ4 + gauge), both covariantZ4 settings | $\le 1.3\times10^{-14}$ |
| 3. `test_old_cartoon` | new code with zero twist, $m=0$ vs the **original** `CCZ4Cartoon::rhs_equation` (including the scalar field) | $1.5\times10^{-15}$ |
| example, $t=0$ | constraints of the interpolated rotating star, stationarity of the evolution | Section 7 |

Test 2 checks the geometric transcription; the matter terms are checked by test 3 (against the
existing 2D implementation) and by the stationary-star evolution (Section 7), which exercises
$S_z$, $K_{xz}$, $K_{yz}$, $\beta^z$ and the $m$ terms together.

## 6. Initial data from the rotating BS solver

The solver ([rotating_bs_solver](https://github.com/garethamarks/rotating_bs_solver)) writes,
with `output_cartesian_values = 1`, the file `bs3d_cartesian.dat`: lapse, shift, $\gamma_{ij}$,
$K_{ij}$, $\Phi$, $\Pi$ in its Cartesian components ($z_s$ = rotation axis) on its $(r,\theta)$
nodes in the half plane $\varphi_s=0$. `RotatingBSInitialData` reads it once, interpolates
(bicubic Lagrange in $u=r/(r+r_{\rm half})$ and $\theta$) to each cell and maps

* coordinates: $(x,y,z)=(z_s,x_s,y_s)$, a cyclic relabelling, so the rotation angle and the
  $e^{im\varphi}$ convention are the same;
* field normalisation: the solver's action is $-\partial\bar\Phi\partial\Phi-U$ with
  $\Pi_s=n^a\partial_a\Phi$; GRChombo's is $-\tfrac12|\partial\phi|^2-\tfrac12V$ with
  $\Pi=-n^a\partial_a\phi$, so $\phi+i\phi_{\rm Im}=\sqrt2\,\Phi$, $\Pi+i\Pi_{\rm Im}=-\sqrt2\,\Pi_s$;
* conformal variables: $\chi=\det\gamma^{-1/3}$, $\tilde h=\chi\gamma$, $K=\gamma^{ij}K_{ij}$,
  $\tilde A_{ij}=\chi(K_{ij}-\tfrac13\gamma_{ij}K)$, $\Theta=B^i=0$, $\tilde\Gamma^i$ from
  `GammaCartoonTwistCalculator`; the stationary lapse and shift are kept.

The checks in Section 7 confirm the mapping: the evolved Noether charge equals the solver's $Q$
and the phase advances at the solver's $\omega$.

`Examples/RotatingBS_2D/make_initial_data.sh /path/to/rotating_bs_solver` regenerates the file.

### 6.1 Real scalar field perturbations

With `make all RSF=TRUE` (which defines `CARTOONTWIST_RSF`) the core carries a massless real scalar
field `rsf`, `rsf_Pi`. It has GRChombo's `ScalarField` conventions, with action
$-\frac12(\partial\psi)^2$ and $\Pi=-n^a\partial_a\psi$:

* it is axisymmetric ($m=0$), so the generator acts on it as $\mathcal L\psi=0$;
* its stress-energy is added to that of the complex field in `emtensor3`, and its equations to
  `rhs3`;
* builds without the flag are unchanged: 29 variables, and the tests are unaffected.

The solver's `rsf_ring = 1` writes it as extra columns `psi_rsf`, `Pi_rsf`. That data is a
time-symmetric shell or ring around the star, with the constraints solved again with the matter
held fixed (a conformal factor and a rotational shift potential on the star's maximal slice). The
solver README has the equations. `RotatingBSInitialData` reads the columns. A file with them stops a
build without RSF, so the ring cannot be dropped silently.

Example `params_rsf_ring.txt`: the $m=1$, $\omega=0.9$ star with a ring of $a=0.005$, $r_0=30$,
$w=4$, $p=2$ (peak $\psi=0.0053$). The Hamiltonian constraint at $t=0$:

| data | $\|\mathcal H\|_2$, ring region $22<r<40$ | $\max|\mathcal H|$ there | star region $r<18$ |
|---|---|---|---|
| star alone | $1.6\times10^{-9}$ | $1.7\times10^{-8}$ | $5.2\times10^{-6}$ |
| ring superposed, not solved | $9.0\times10^{-6}$ | $3.1\times10^{-5}$ ($=16\pi\rho$) | $5.2\times10^{-6}$ |
| ring, solved (physical matter) | $8.6\times10^{-8}$ | $4.6\times10^{-7}$ | $5.2\times10^{-6}$ |
| ring, solved (`rsf_conformal_matter`) | $8.6\times10^{-8}$ | $4.6\times10^{-7}$ | $5.1\times10^{-6}$ |

These are level-2 cells ($dx=1$). The solve removes 99% of the ring's violation. The remainder is
the interpolation from the solver's sparse radial nodes plus the grid's truncation error, and the
star's own violation is unchanged. With the physical matter fixed, $Q$ rises by $0.32\%$: the ring's
$\psi^6$ times the fixed $\Pi$. With `rsf_conformal_matter = 1` it is unchanged
($1.1524077$ against $1.1524095$ from the solver).

In the evolution (`results/ring_snapshots.png`, `results/ring_vs_star_diagnostics.png`) the inner
half of the ring focuses through the star at $t\approx30$–$45$; $\max|\psi|$ there reaches $0.022$.
The star is compressed: $\max|\phi|$ grows by $5\%$ up to $t\approx120$, then turns over. The
oscillation frequency drops by $0.5\%$ while the pulse passes. $Q$ is conserved as well as without
the ring ($10^{-5}$ to $t=150$), and the constraints stay below $1.5\times10^{-6}$.

## 7. Example: a diffuse rotating boson star

See `Examples/RotatingBS_2D/README.md` for how to run it and for the results. In short: a
diffuse $m=1$ mini star ($\omega=0.9$, $M=1.12$) stays stationary to $t=500$ with the twist terms
(phase rate 0.89997–0.90001, drifts in $Q$ and $\max|\phi|$ converging at about 4th order,
constraints $\sim10^{-8}$). With the twist dropped it collapses and bounces, and the momentum
constraint is $10^4$ times worse.

The same holds at larger $m$: an $m=2$ star ($\omega=0.9$) is stationary to $t=500$, and four
$m=3$ stars from $C=0.26$ down to $2\omega M/m-1=0.02$ ($\omega=0.4287$, $C=0.49$, centre lapse
0.017) evolve stably with the charge loss converging at 4th–5th order. Without the twist both
the $m=2$ and $m=3$ stars collapse. Close to the extremal end the stars shrink into a throat in
the solver's coordinates, so the finest grid spacing has to follow them (1/256 at $\omega=0.4287$);
that cost, not the method, is what stops the tests short of the last solver model.

## 8. Notes and limitations

* Cost: 29 instead of 22 variables and second derivatives of all of them; the example runs at a
  few thousand $M$/hour on one core at the default (low) resolution.
* The $1/y$, $1/y^2$ terms are as singular as in the original cartoon code; they are evaluated
  only at cell centres $y\ge\Delta x/2$ and rely on the parity ghost cells for regularity.
* The twist-compatible versions of the Weyl scalar / ADM-mass diagnostics of `Source/Cartoon` are
  not written yet; the example reports constraints, Noether charge, $\max|\phi|$, $\min\chi$,
  $\min\alpha$, $\max|\beta^z|$, $\max|A_{yz}|$ and the phase of the field.
* $m$ must be an integer (the parity rule uses $(-1)^m$); Proca/Dirac matter is not included.
