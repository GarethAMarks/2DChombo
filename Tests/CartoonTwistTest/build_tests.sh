#!/bin/bash
# Builds the CartoonTwist unit tests.  Needs CHOMBO_HOME (Chombo/lib) built
# for DIM=2 and DIM=3 with the same Make.defs.local as the examples (MPI).
set -e
cd "$(dirname "$0")"
CH=${CHOMBO_HOME:?set CHOMBO_HOME}
S=../../Source
CXX=${MPICXX:-mpicxx}
CFG=${CHOMBO_CONFIG:-Linux.64.mpicxx.gfortran.OPTHIGH.MPI.OPENMPCC}
HDF=${HDF_INC:--I/usr/include/hdf5/openmpi}
HDFLIB=${HDF_LIB:--L/usr/lib/x86_64-linux-gnu/hdf5/openmpi -lhdf5 -lz}
common="-std=c++14 -O1 -fopenmp -DCH_Linux -DNDEBUG -DCH_MPI -DMPICH_SKIP_MPICXX -DMPI_NO_CPPBIND -DCH_USE_COMPLEX -DCH_NAMESPACE -DCH_USE_64 -DCH_USE_DOUBLE -DCH_USE_HDF5 -DCH_LANG_CC $HDF -I$CH/include"
libs() { echo "-L$CH -lboxtools${1}d_ch.$CFG -lbasetools${1}d_ch.$CFG $HDFLIB -lgfortran -llapack -lblas"; }

# 1. standalone tests of the new code (no Chombo needed)
g++ -std=c++17 -O1 -DCH_SPACEDIM=2 -I$S/utils -I$S/CartoonTwist test_lift.cpp -o test_lift
g++ -std=c++17 -O1 -DCH_SPACEDIM=2 -I$S/utils -I$S/CartoonTwist dump_new.cpp -o dump_new
g++ -std=c++17 -O1 -DCH_SPACEDIM=2 -I$S/utils -I$S/CartoonTwist test_cpbc.cpp -o test_cpbc
# 2. GRChombo's own 3D CCZ4RHS (CH_SPACEDIM = 3)
$CXX $common -DCH_SPACEDIM=3 -Ireference3d -I$S/CartoonTwist -I$S/utils -I$S/simd -I$S/CCZ4 -I$S/BoxUtils -I$S/GRChomboCore \
    test_grchombo3d.cpp -o test_grchombo3d $(libs 3)
# 3. the original twist-free cartoon (CH_SPACEDIM = 2, original variables)
$CXX $common -DCH_SPACEDIM=2 -I. -I../../Examples/ScalarField_2D -I$S/utils -I$S/simd -I$S/CCZ4 -I$S/Matter \
    -I$S/Cartoon -I$S/BoxUtils -I$S/GRChomboCore test_old_cartoon.cpp -o test_old_cartoon $(libs 2)
# 4. ADM mass / angular momentum integrands on Kerr (both layouts)
$CXX $common -DCH_SPACEDIM=2 -I. -I../../Examples/RotatingBS_2D -I$S/CartoonTwist -I$S/utils -I$S/simd -I$S/CCZ4 \
    -I$S/Matter -I$S/BoxUtils -I$S/GRChomboCore test_adm_twist.cpp -o test_adm_twist $(libs 2)
$CXX $common -DCH_SPACEDIM=2 -I. -I../../Examples/ScalarField_2D -I$S/utils -I$S/simd -I$S/CCZ4 -I$S/Matter \
    -I$S/Cartoon -I$S/BoxUtils -I$S/GRChomboCore test_adm_old.cpp -o test_adm_old $(libs 2)
# 5. the evolution's combined stencils vs FourthOrderDerivatives (vectorised:
#    needs -march=native or similar to exercise the simd classes)
$CXX $common -O2 ${TEST_ARCH_FLAGS:--march=native} -DCH_SPACEDIM=2 -I. -I../../Examples/RotatingBS_2D -I$S/CartoonTwist -I$S/utils -I$S/simd -I$S/CCZ4 \
    -I$S/Matter -I$S/BoxUtils -I$S/GRChomboCore test_stencils.cpp -o test_stencils $(libs 2)
echo "built"
