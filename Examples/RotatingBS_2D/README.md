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
`star_center_x`, `tag_radius` (level $l$ covers $r<$ `tag_radius`$/2^l$), and `zero_twist`
(drops the twist components; for comparisons only).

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
