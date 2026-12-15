# Constraint-preserving outer boundary for the twist cartoon

Boundary type 5 (`CONSTRAINT_PRESERVING_BC`) of `BoundaryConditions`, used by
`Examples/RotatingBS_2D`:

    hi_boundary = 5 5
    lo_boundary = 5 2        # the axis stays reflective

It follows the constraint-preserving, radiation-controlling conditions of
Ruiz, Hilditch & Bernuzzi (2011) and Hilditch et al. (2013) for Z4c, adapted
to CCZ4 with the moving-puncture gauge and the Gamma driver with the
auxiliary variable B^i. All formulas act on the lifted 3D Cartesian
components, so the twist needs no special treatment.

Files

| file | content |
|---|---|
| `Source/CartoonTwist/CPBoundaryRHS.hpp` | the boundary right-hand side at one point (`cpbc_rhs3`) |
| `Source/CartoonTwist/CCZ4CartoonTwist.hpp` | compute class `CPBoundaryRHS` (normal, corner rule, dissipation) |
| `Source/GRChomboCore/BoundaryConditions.*` | boundary type 5: ghost cells by polynomial extrapolation |
| `Examples/RotatingBS_2D/RotatingBS2DLevel.cpp` | `constraintPreservingBoundaryRHS`, flat-space test data, diagnostics |
| `Docs/cpbc/ccz4_pointwise.py` | Python model of the bulk and boundary right-hand sides |
| `Docs/cpbc/linear_analysis.py` | speeds, constraint closure, structure, reflection coefficients |
| `Docs/cpbc/semidiscrete.py`, `corner_model.py` | eigenvalues of the discretised boundary problem (face, box with corners) |
| `Tests/CartoonTwistTest/test_cpbc.cpp`, `check_cpbc.py` | C++ against the Python model |

## 1. Conditions

s^i is the unit outward normal (physical metric), q_ij = gamma_ij - s_i s_j,
r the distance from the centre. About flat space the system has 10 incoming
modes at a boundary: 4 constraint modes (Theta, Z_i; speed 1), 1 lapse mode
(speed sqrt(2 alpha)), 3 shift modes (speeds sqrt(4 mu/3 chi), sqrt(mu/chi),
mu = shift_Gamma_coeff), 2 gravitational wave modes. Ten conditions, applied
as right-hand sides in the outermost layer of interior cells; chi, h_ij, the
lapse, the shift and phi keep the bulk equations there.

- Theta: `d_t Theta = beta.d Theta - alpha (d_s Theta + Theta/r) - damping`.
  W_Theta = (bulk - boundary right-hand side)/alpha is the incoming field.
- K: K - 2 Theta leaves at the lapse speed v = sqrt(lapse_coeff alpha^p):
  `d_t (K - 2 Theta) = beta.d(...) - v (d_s + 1/r)(K - 2 Theta)`
  (optional tangential Laplacian of the lapse, `cpbc_lapse_tangential`).
- A_ij: bulk equation minus `alpha chi C_ij`,

      C_ij = c_ss (s_i s_j - q_ij/2) + s_i w_j + w_i s_j
             + P^TF [ E_ij + s^k (D_k K_ij - D_(i K_j)k) ]
      W_i  = M_i + d_i Theta + d_s Z_i + Z_i/r - (kappa1/alpha) Z_i
      c_ss = s.W + W_Theta/3,   w_i = q_i^j W_j

  M_i the momentum constraint, Z_i = h_ij (Gamma^j - Gamma~^j)/2, E_ij the
  electric Weyl tensor built from the metric alone, P^TF the tangential
  trace-free projection. The first line is the incoming constraint field
  `(d_t + alpha d_s) Z_i`, the last term is Psi_0 (no incoming radiation).
  Subtracting them removes every second normal derivative of the metric from
  the A_ij equation; only `d_s^2 lapse` is left (`linear_analysis.py`,
  section 3).
- B^i: `d_t B^i = -(v_L s^i s_j + v_T q^i_j)(d_s B^j + B^j/r)`; with
  `cpbc_shift_mode 1` (default) the part of the longitudinal shift driven by
  the outgoing lapse wave is accounted for,
  `- s^i (4 alpha / 3 chi) v/(v + v_L) (d_s + 1/r)(K - 2 Theta)`.
  Gamma^i follows the bulk relation `d_t Gamma^i = d_t B^i + eta B^i`.
- Pi: outgoing at the speed of light (`cpbc_matter_speed`).

## 2. Linear analysis (`python3 linear_analysis.py`)

- The Python bulk right-hand side agrees with the C++ `rhs3` to 5e-16.
- Speeds about flat space: 0 (x5), sqrt(mu) (x4), 1 (x14), sqrt(2) (x2);
  10 incoming. With mu = 0.75 exactly the longitudinal shift speed equals
  the speed of light and the principal symbol has a 2x2 Jordan block.
- The constraint subsystem (Theta, Z_i, H, M_i) closes with speeds +-1.
- Reflection coefficients (plane boundary, principal part): gauge waves
  generate no constraint violation and no Weyl curvature at any angle; a
  gravitational wave at angle theta from the normal is reflected with
  amplitude ((1 - cos)/(1 + cos))^2 (3e-4 at 15 deg, 3e-2 at 45 deg);
  constraint-violating waves with (1 - cos)/(1 + cos). A plain outgoing
  condition on all A_ij gives 3% constraint violation from a normal lapse
  wave and 17% from a gravitational wave at 45 deg.
- The boundary determinant vanishes only for s -> 0. Those are static gauge
  modes, see below. No rigorous well-posedness proof is claimed.

## 3. Numerical stability: what had to be added

The conditions alone are unstable when discretised in the obvious way. The
eigenvalues of the method of lines (`semidiscrete.py`, `corner_model.py`)
reproduce what the code does and were used to find the cures.

1. **Static gauge modes on a face.** h_ij = d_i d_j f with harmonic f
   (f = exp(i k y - k x) decays into the grid) is pure gauge and static, and
   A_ij = d_i d_j g with harmonic g is a slicing of flat space in which h_ij
   changes linearly in time. So s = 0 is a double root of the continuum
   problem for every k. The one-sided stencils at the boundary perturb it to
   s = +-sqrt(eps): one root grows, with rate up to 0.26/dx at k dx = pi/2,
   whatever the Kreiss-Oliger dissipation. Cure: dissipation of A_ij along
   the boundary, `c dx d_T^2 A_ij` with c = `cpbc_tangential_dissipation`
   (0.6), in the boundary cells only. This turns the pair into one damped
   root and one of size eps/c (growth < 1.3e-3/dx in the model).
2. **Oblique normal.** With the radial direction as the normal on the faces
   of the box the same modes grow at well resolved wavelengths (0.04/dx at
   45 deg, falling only linearly with dx). So the normal of the face is the
   default (`cpbc_normal_mode 1`).
3. **Corners.** With the face normals the faces are stable but the corner
   cell is not, for either choice of normal there (growth 0.12/dx, a static
   h_12 mode). Cure (`cpbc_corner_mode 1`): the cells within
   `cpbc_corner_width` cells of both faces use the plain outgoing condition
   on every variable along the radial direction, as the Sommerfeld boundary
   does. Growth in the box model drops to 2e-3/dx.
4. One-sided dissipation stencils in the corner cell are anti-diffusive, so
   the boundary dissipation is switched off there.

5. **Slow drift.** A real mode in which the shift slowly drives the
   static gauge modes (e-folding about 700 dx) remains; the same dissipation
   on the in-plane shift components removes it in the model
   (`cpbc_tangential_dissipation_shift 2`). It needs a corner width of at
   least 2 (width 1 is then unstable).

6. **Box-scale gauge mode driven by the constraint damping.** After 1 to 5
   a growth of 5e-4 to 7e-4 per M was left at kappa1 = 0.1 (-3e-4, +7e-4,
   +2.7e-3 for kappa1 = 0.05, 0.1, 0.2; none at kappa1 = 0). It is not grid
   noise and does not converge away: a static gauge mode with a wavelength
   of the size of the box (h_12 largest at the boundary), the same rate at
   dx = 1, 0.5 and 0.25. Two sources:
   - a term -(kappa1/alpha) Z_i in the incoming constraint field W_i, put
     there to match the damped evolution of Z_i in the bulk. Without it the
     face model has no growing mode (`cpbc_z_damping 0`, default);
   - the outgoing rule in the corner cells: the rate rises with the width of
     the patch (8e-4, 2e-3, 4.5e-3 per M for 2, 3, 6 cells at kappa1 = 0.2).
     Width 2 is the default; width 1 is unstable with the shift dissipation,
     and keeping the bulk equations for the metric there (`cpbc_corner_mode
     2`) is worse.

With these defaults the noise test (64 x 32, dx = 1, noise 1e-10, t = 6000)
has A_ij decaying at kappa1 = 0.1, while h_ij still drifts at a rate that
falls from 6e-4 to 3e-4 per M over the run; at kappa1 = 0.2 about 6e-4 per
M is left in A_ij. The Sommerfeld boundary has no such drift.

Kreiss-Oliger dissipation is required (sigma = 0 is unstable, a 1D grid mode
of the one-sided closure).

## 3b. Static backgrounds: the freezing condition

On a stationary star the conditions above gave 30 times more Theta than the
Sommerfeld boundary. Two static sources act at the boundary:

- The normal of a face is not the radial direction, so the tangential
  trace-free projection of the static tidal field M/R^3 (gamma_ij - 3 r_i r_j)
  does not vanish: Psi_0 = 0 then demands incoming radiation for ever.
- The one-sided stencils evaluate the constraint fields (Hamiltonian
  constraint in W_Theta, d_s Z_i) with a truncation error that does not
  vanish on constraint-satisfying data.

Cure (`cpbc_freeze_background 1`, default): the incoming field C_ij keeps the
value it has in the initial data, C_ij -> C_ij - C_ij(t = 0); the boundary
dissipation acts on the difference to the initial A_ij and shift; the corner
rule acts on the difference to its initial value (as the background
subtraction of the Sommerfeld boundary). The values are computed in the
first right-hand side evaluation of a new run, kept per boundary cell, and
written to `cpbc_background_<rank>.dat` in the run directory, from which a
restart reads them (keep these files with the checkpoints).
`cpbc_background_mass` subtracts only the analytic tidal field instead (for
runs without the freezing).

The remaining static error is the truncation error of the bulk equations of
chi, h_ij, lapse and shift at the boundary; a higher
`cpbc_extrapolation_order` lowers it (see the results).

## 4. Parameters (RotatingBS_2D)

| parameter | default | meaning |
|---|---|---|
| `cpbc_extrapolation_order` | 5 | points used to extrapolate into the ghost cells |
| `cpbc_normal_mode` | 1 | 1 face normal, 0 radial direction (unstable on a box) |
| `cpbc_corner_mode`, `cpbc_corner_width` | 1, 2 | outgoing rule in the boundary cells within this many cells of a corner |
| `cpbc_tangential_dissipation` | 0.6 | c of the boundary dissipation of A_ij |
| `cpbc_tangential_dissipation_shift` | 2 | also on the shift: 0 no, 1 all, 2 in-plane components |
| `cpbc_freeze_background` | 1 | freezing condition (section 3b) |
| `cpbc_background_mass` | 0 | analytic tidal subtraction, without the freezing |
| `cpbc_shift_mode` | 1 | lapse-driven part in the shift condition |
| `cpbc_lapse_tangential` | 0 | tangential Laplacian in the K condition |
| `cpbc_theta_falloff`, `cpbc_z_falloff` | 1 | factors of the 1/r terms |
| `cpbc_z_damping` | 0 | factor of the kappa1 Z_i term in the A_ij condition (section 3, item 6) |
| `cpbc_matter_speed` | 1 | speed of the outgoing condition on Pi |
| `cpbc_constraints`, `cpbc_psi0`, `cpbc_sommerfeld_A`, `cpbc_debug_A_mix` | 1, 1, 0, 0 | switches for tests |
| `cpbc_allow_refined_boundary` | 0 | allow refined levels to touch the boundary (untested) |

Flat-space tests: `flat_test 1` with `flat_{lapse,theta,momentum,gw,scalar}_amplitude`,
`flat_width`, `flat_noise_amplitude`; `boundary_test_diagnostics 1` adds
maxima of the main variables to the diagnostics file.

## 5. Limitations

- Refined levels must stay away from the boundary.
- The scalar field uses a plain outgoing condition (no treatment of the
  massive tail).
- The corner rule and the boundary dissipation are first-order accurate
  modifications at the boundary.

## 6. Results (stock Chombo, cloud, December 2026)

The tables below are from commit adfd1d7, before `cpbc_z_damping = 0` and
`cpbc_corner_width = 2` became the defaults (section 3, item 6). With the
current defaults: Kerr a = 0.9 (box 64, dx 1/32, t = 200) dA -0.14 %, dJ
-0.66 %, momentum constraint near the boundary 3e-7; stationary star L2 Theta
5.7e-8, L2 Ham 3.0e-8; pulses at t = 200: lapse L2 Ham 8.4e-10, max K 1.0e-9;
Theta 8.4e-8, 1.6e-8; momentum L2 Ham 4.5e-9, max A_ij 7.4e-8; gravitational
wave max A_ij 7.3e-10. Noise test to t = 6000 at kappa1 = 0.1: A_ij decays,
h_ij drifts at 3.5e-4 per M and falling.

Flat space, 128 x 64 cells, dx = 0.5, Gaussian pulses of amplitude 1e-3 and
width 3 at the centre, values at t = 200 (Sommerfeld / this boundary):

| pulse | L2 Ham | max K | max A_ij |
|---|---|---|---|
| lapse (gauge) | 4.6e-8 / 2.3e-10 | 8.6e-7 / 1.7e-9 | 3.4e-7 / 3.6e-9 |
| Theta (constraint violating) | 1.1e-7 / 2.6e-8 | 2.3e-6 / 6.0e-8 | 8.6e-7 / 6.4e-7 |
| A_12 (momentum constraint) | 1.4e-9 / 1.2e-9 | 1.6e-8 / 5.3e-10 | 1.1e-8 / 3.5e-8 |
| odd-parity gravitational wave | 2.0e-11 / 7.0e-12 | 2.6e-10 / 1.5e-10 | 1.2e-7 / 1.4e-9 |

A static gauge distortion of h_ij (1e-6 to 1e-4 here) stays behind with this
boundary; the Sommerfeld boundary radiates it away.

Stationary m = 1 mini boson star (omega 0.9), box 128, finest dx 0.5,
t = 400: L2 Theta 4.1e-8 with A4; 3.2e-7, 1.2e-7, 4.2e-8 with this boundary
at extrapolation order 4, 5, 6 (1.6e-6 without the freezing condition). Q is
the same to 6 digits.

Kerr a = 0.9, box 64 (boundary 32 M from the hole), finest dx 1/32, kappa1
0.1, sigma 0.1, t = 200: change of the horizon area / angular momentum

| run | dA/A | dJ/J |
|---|---|---|
| reference, box 256 | -0.12% | -0.55% |
| A4 (Sommerfeld with background subtraction) | -0.29% | -1.15% |
| this boundary without the freezing condition | -0.67% | -2.81% |
| this boundary, extrapolation order 4 / 5 / 6 | -0.16% / -0.15% / -0.16% | -0.74% / -0.70% / -0.73% |

Momentum constraint (rms over 20 < r < 31) at t = 200: 6e-6 with A4, 4e-7
with this boundary.
