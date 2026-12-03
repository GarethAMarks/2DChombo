#!/bin/bash
# Builds the initial data with the rotating BS solver
# (https://github.com/garethamarks/rotating_bs_solver):
#   ./make_initial_data.sh /path/to/rotating_bs_solver [Nr] [Ntheta]
# writes bs3d_cartesian.dat (and the solver's bs2d.dat, families2d.dat, log)
# to the current directory.  Model: rotating mini boson star, m = 1,
# omega = 0.9 (diffuse: M = 1.119, Q = J = 1.152, R99 = 15.3).
set -e
SOLVER=${1:?path to the rotating_bs_solver executable}
cat > rotating_bs.par <<PAR
sequence_mode = rotating
potential = mini
matter = scalar
m_azimuthal = 1
Nr = ${2:-200}
Ntheta = ${3:-41}
radial_grid = adaptive
kappa_target = 25.132741228718345
omega_target = 0.9
rot_seed_amp = 0.02
rot_seed_width = 6
continuation_mode = omega
delta_omega = 0
output_cartesian_values = 1
PAR
"$SOLVER" rotating_bs.par > rotating_bs.log
tail -1 families2d.dat
