# RotatingBS_2D: rotating boson star with the twist-compatible cartoon

Evolves a rotating ($m\ge1$) boson star in axisymmetry with the twist-compatible cartoon method
(`Source/CartoonTwist`, derivation and tests in `Docs/CartoonTwist/README.md`). Initial data come
from the rotating BS solver ([rotating_bs_solver](https://github.com/garethamarks/rotating_bs_solver)).

## Run it

```bash
# 1. initial data: build the solver, then (in the run directory)
/path/to/2DChombo/Examples/RotatingBS_2D/make_initial_data.sh /path/to/rotating_bs_solver   # ~5 s, writes bs3d_cartesian.dat
# 2. build and run (CHOMBO_HOME = your Chombo/lib, DIM = 2, MPI)
make all
mpirun -np 1 ./Main_RotatingBS2D2d*.ex params.txt
# 3. plot (one or more runs)
python3 plot_diagnostics.py out.png "my run=."
```

`rotating_bs_diagnostics.dat` holds, every coarse step: $\|\mathcal H\|_2$, $\|\mathcal M\|_2$, the
Noether charge $Q$, $\max|\phi|$, $\min\chi$, $\min\alpha$, $\max|\beta^z|$, $\max|\tilde A_{yz}|$ and
the phase of the field.

Parameters specific to this example: `rotating_bs_file`, `m_azimuthal` (must match the file; it
also sets the parity of $\phi,\Pi$ across the axis in `vars_parity`: odd for odd $m$),
`star_center_x`, `tag_radius` (level $l$ covers $r<$ `tag_radius`$/2^l$), `tag_radii` (one
radius per level, overriding `tag_radius`, for compact stars), and `zero_twist` (drops the twist
components; for comparisons only).

Apparent horizons: `make all AHFINDER=TRUE` builds with GRChombo's horizon finder (needs PETSc;
`PETSC_DIR` defaults to Ubuntu's `petsc-dev`), using the twist-compatible expansion
(`Source/CartoonTwist/AHFunctionTwist.hpp`). Set `AH_activate = 1`, `AH_initial_guess`, and for a
collapse `AH_outer_start_time`/`AH_outer_initial_guess` (a second search for the outer horizon,
written to `data/stats_AH2.dat`). `kerr_test = true` (with `kerr_mass`, `kerr_spin`) replaces the
star by a Kerr black hole along the axis (`params_kerr_ah_test.txt`). `tag_chi_from_level`,
`tag_chi_max` limit the finer levels to $\chi<$ `tag_chi_max` (with regridding);
`phi_amplitude_factor` scales $\phi,\Pi$ of the initial data.

Parameter files: `params.txt` ($m=1$, $\omega=0.9$), `params_m2.txt` ($m=2$, $\omega=0.9$),
`params_m3_compact.txt` ($m=3$, $\omega=0.462$, near the extremal end), `params_m1_collapse.txt`
(unstable $m=1$ star collapsing to a black hole, horizon finder on). Solver inputs for the
$m=2$ and $m=3$ models are in `initial_data/`.

ADM mass and angular momentum: set `activate_extraction = 1`, `extraction_center` (the star's
centre on the axis), `extraction_radii` and `extraction_levels`, with `num_points_theta` around
129 and `num_points_phi = 2`. The surface integrals and their extrapolation in $1/r$
(`extraction_extrapolation_order = 2`, `extraction_extrapolation_radii`) go to
`data/IntegralADMQuantities.dat`. `params_adm_kerr_test.txt` is the Kerr test (expect
$M=1$, $J=0.7$); see `Docs/CartoonTwist/README.md` section 4.2.

Real scalar field ring: build with `make realclean; make all RSF=TRUE`, make the data with the
solver's `examples/rsf_ring_m1.par` (which re-solves the constraints), then run
`params_rsf_ring.txt`. `plot_rsf_snapshots.py` draws the field from the plot files. Results are in
`Docs/CartoonTwist/README.md` section 6.1.

## Results: diffuse $m=1$ mini boson star

Model: $\mu=1$, $\omega=0.9$, $M=1.119$, $Q=J=1.152$, $R_{99}=15.3$, $C=0.07$ (solver 200×41).
Grid: $L=256$ ($x\in[0,256]$, $y\in[0,128]$), 4 levels, star on the axis at $x=128$.

| run | finest $\Delta x$ | wall time to $t=500$ | $\omega$ (phase fit) | $\Delta Q/Q$ at $t=500$ | spread of $\max|\phi|$ | $\|\mathcal M\|_2$ at $t=500$ |
|---|---|---|---|---|---|---|
| with twist | 0.5 | 4 min, 1 core | 0.900005 | $-3.1\times10^{-4}$ | $1.0\times10^{-3}$ | $2.9\times10^{-8}$ |
| with twist | 0.25 | 14 min, 2 threads | 0.899969 | $-1.3\times10^{-5}$ | $6.3\times10^{-5}$ | $1.5\times10^{-8}$ |
| twist dropped | 0.5 | 4 min, 1 core | 0.875 | $-1.4\times10^{-3}$ | 0.76 | $2.7\times10^{-4}$ |

![diagnostics](results/rotating_bs_m1_evolution.png)

* With the twist terms the star stays stationary for 500 $M$-ish time units (~70 oscillation
  periods): the phase advances at the solver's $\omega$, $Q$ starts at the solver's value, and
  the drifts in $Q$ and $\max|\phi|$ fall by factors of 23 and 16 when $\Delta x$ is halved,
  i.e. they are truncation error, converging at about 4th order.
* Dropping the twist ($\beta^z$, $K_{xz}$, $K_{yz}$, ...) removes the frame dragging and the
  momentum constraint along $\varphi$ is violated by $-8\pi S_z$ ($\|\mathcal M\|_2$ is
  $10^4$ times larger from $t=0$). The star is then out of equilibrium: it contracts and bounces
  ($\max|\phi|$ 0.023 → 0.040, $\min\chi$ 0.70 → 0.57, period ≈ 330).

## Results: diffuse $m=2$ mini boson star

Model: $\omega=0.9$, $M=1.608$, $Q=1.659$, $J=3.318$, $R_{99}=20.3$ (solver 200×41). Same grid as
$m=1$ (`params_m2.txt`).

| run | finest $\Delta x$ | $\omega$ (phase fit, $t>50$) | $\Delta Q/Q$ at $t=500$ | spread of $\max|\phi|$ |
|---|---|---|---|---|
| with twist | 0.5 | 0.89995 | $-2.3\times10^{-4}$ | $4\times10^{-4}$ |
| with twist | 0.25 | 0.89993 | $-9\times10^{-6}$ | $6\times10^{-5}$ |
| twist dropped | 0.5 | – | contracts, then collapses at $t\approx250$ | |

![m=2](results/rotating_bs_m2_evolution.png)

The $Q$ drift falls by 26 when $\Delta x$ is halved. Without the twist the star contracts
steadily and collapses at $t\approx250$: all the charge disappears within $\Delta t\approx20$ and the
lapse falls to 0.19 (the black hole is too small for this grid and has dissolved again by $t=300$). The small step in the frequency at $t\approx100$
is the same at both resolutions: the initial gauge pulse coming back from the outer boundary.

## Results: $m=3$ stars toward the extremal end of the family

The $m=3$ mini family has no mass maximum: $M$ rises monotonically to the extremal-Kerr limit
$2\omega M/m\to1$, $J/M^2\to1$ (solver ends at $\omega=0.4192$, $M=3.579$). Models (solver
600×31, `initial_data/rotating_mini_m3_compact.par` with `single_model_phi_max`):

| model | $\omega$ | $M$ | $C$ | $2\omega M/m-1$ | star inside $r<$ | centre $\chi$, $\alpha$ | finest $\Delta x$ (low / med) | levels | $t_{\rm end}$ (low / med) |
|---|---|---|---|---|---|---|---|---|---|
| A | 0.7011 | 3.053 | 0.26 | 0.43 | 12 | 0.30, 0.50 | 1/4, 1/8 | 5, 6 | 300 / 300 |
| B | 0.5501 | 3.386 | 0.40 | 0.24 | 5.7 | 0.083, 0.23 | 1/8, 1/16 | 6, 7 | 200 / 200 |
| C | 0.4616 | 3.529 | 0.48 | 0.086 | 2.3 | 0.012, 0.075 | 1/32, 1/64 | 8, 9 | 100 / 50 |
| D | 0.4287 | 3.571 | 0.49 | 0.021 | 0.68 | 7.6e-4, 0.017 | 1/128, 1/256 | 10, 11 | 40 / 20 |
| end | 0.4192 | 3.579 | 0.49 | 3.4e-4 | 0.01 | ~1e-7, 3e-4 | not evolved | | |

("star inside $r<$": $|\Phi|$ above 1% of its maximum, in the solver's quasi-isotropic coordinate.)

| model | $\dot Q/Q$ low | $\dot Q/Q$ med | ratio | $\omega$ error med | $\max|\phi|$ spread med | $\|\mathcal H\|_2$ med |
|---|---|---|---|---|---|---|
| A | $-4.8\times10^{-6}$ | $-1.6\times10^{-7}$ | 31 | $-1.3\times10^{-4}$ | $2\times10^{-4}$ | $2\times10^{-7}$ |
| B | $-6.2\times10^{-5}$ | $-1.9\times10^{-6}$ | 32 | $-1.6\times10^{-5}$ | $4\times10^{-4}$ | $4\times10^{-7}$ |
| C | $-6.6\times10^{-5}$ | $-2.2\times10^{-6}$ | 30 | $1.6\times10^{-5}$ | $8\times10^{-5}$ | $8\times10^{-7}$ |
| D | $-3.2\times10^{-4}$ | $-1.4\times10^{-5}$ | 23 | $2.9\times10^{-5}$ | $1.4\times10^{-3}$ | $5\times10^{-6}$ |

![m=3 resolution study](results/rotating_bs_m3_extremal_resolution.png)

* All four stars, up to $2\omega M/m-1=0.02$, evolve stably and converge: the charge loss falls by
  23–32 when $\Delta x$ is halved (the 5th-order Kreiss–Oliger dissipation gives 32), the
  oscillation frequency matches the solver to $\lesssim10^{-4}$, and the medium runs hold
  $\max|\phi|$ and $\min\chi$ to $10^{-3}$ or better. The low-resolution run of B shows what
  under-resolution looks like: a growing Hamiltonian constraint and a slow contraction that
  disappear at the next resolution.
* The cost is set by the star shrinking in these coordinates. Toward the extremal end the star
  falls into a throat ($\chi$ and $\alpha$ at the centre go to zero), so the finest $\Delta x$
  must follow the star's coordinate size: 1/8 at A, 1/256 at D, and about $10^{-4}$ for the last
  solver model, which is out of reach here. Wall time on one core: A ~25 min (low) / 2.7 h (med)
  for $t=300$; D ~4 h for $t=40$ (low) and ~7 h on 2 threads for $t=20$ (med).
* D was evolved for only 1.4 oscillation periods at medium resolution (2.7 at low), and its
  central lapse is 0.017, so a slow instability there would not have shown up yet.
* Without the twist the $m=3$ star A collapses to a black hole by $t\approx50$ (the charge is
  gone by $t=60$; $\min\chi$ stays at 0.002 and the lapse at 0.015 afterwards):
  `results/rotating_bs_m3_w0701_evolution.png`.

## Results: collapse of an unstable-branch $m=1$ star to a Kerr black hole

Model (`initial_data/rotating_mini_m1_unstable.par`): $\omega=0.6895$, $M=1.2425$, $Q=J=1.2796$,
$J/M^2=0.829$, past the mass maximum of the $m=1$ family ($M=1.315$ at $\omega=0.77$). Grid as for
$m=1$ with 7 levels, finest $\Delta x=1/16$ (low) and 8 levels, $1/32$ (medium).

* Unperturbed, the star does not collapse at low resolution: it migrates (expands; $\max|\phi|$
  falls from 0.092 to 0.012 by $t=370$ with $Q$ conserved to $10^{-3}$).
* With $\phi,\Pi$ scaled by 1.005 ($Q=J=1.2924$, $M\approx1.251$ from $dM=\omega\,dQ$) it
  collapses: a horizon appears at $t\approx72$ and all the scalar charge is inside by $t\approx90$.
* The outer horizon settles at $M=1.2510$, $|J|=1.2916$, $\chi=0.8253$ (medium; low:
  1.2503, 1.2894, 0.8248), i.e. the black hole takes essentially all of the star's mass and angular
  momentum ($J_{\rm BH}/J_\star=0.999$, $\chi$ equal to the star's $J/M^2$ to $10^{-3}$). The spin
  from the equator length agrees to $10^{-3}$. The horizon is at $r\approx0.66$ (pole) to $0.80$
  (equator), 10–25 cells across.
* The sign of $J$ is negative in the cartoon frame: the solver's $\Phi\propto e^{i(\omega t+m\varphi)}$
  rotates toward $-\varphi$, and the frame dragging of the star has the same sense (its $\beta^z>0$,
  Kerr with $a>0$ has $\beta^z<0$).
* The first horizon search, continued from its first solution, follows the inner marginally
  trapped surface, which shrinks to the grid scale with area 36 instead of 61.5; hence the second,
  outer search.
* At low resolution the outer horizon mass drifts by $-1.3\%$ from $t=100$ to $t=400$; at medium
  resolution it is constant to $10^{-4}$ from $t=100$ to $150$. Adding finer levels only where
  $\chi<0.05$ (to resolve the inner region) made the horizon drift by up to 4% (regridding around
  the puncture), so the fixed grids are the reliable ones.

![collapse](results/rotating_bs_m1_collapse_ah.png)

Horizon finder tests: Kerr ($M=1$) with $a=0, 0.7, 0.95$ at $t=0$ gives area, $M$, $J$ exact to
$\sim10^{-5}$, also after relabelling $\varphi\to\varphi-\epsilon x$ (which makes
$\gamma_{xz},\gamma_{yz}\neq0$; `kerr_twist_eps`); evolved to $t=60$, $a=0.7$ keeps $M$ to
$5\times10^{-4}$ and $J$ to $2\times10^{-3}$.
