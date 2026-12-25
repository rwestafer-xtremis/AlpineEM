#!/bin/bash

# GNU build (gfortran + cc) of the CPU solver variants. SPICE variants link an installed ngspice shared library.
# Run it from the folder that holds fdtd_solver.f90 (and the four SPICE interface files for SPICE builds).
#
#   ./compile_gnu.sh [kmax] [spice] [mp]
#
# Examples:
#   ./compile_gnu.sh             -> FDTD
#   ./compile_gnu.sh spice mp    -> FDTD-SPICE-MP
#
# kmax cannot be combined with mp: gfortran rejects the array elements in the kmax OpenMP reductions.
#
# Optional environment variables:
#   FC, CC          compilers (default gfortran, cc)
#   OPT             optimization flags (default -O3)
#   NGSPICE_LIBS    linker flags for ngspice (default: pkg-config --libs ngspice, else -lngspice)

set -e

FC=${FC:-gfortran}
CC=${CC:-cc}

KMAX=""; SPICE=""; MP=""
for arg in "$@"; do
    case "$arg" in
        kmax)  KMAX=1 ;;
        spice) SPICE=1 ;;
        mp)    MP=1 ;;
        *) echo "Unknown option: $arg (use any of: kmax spice mp)" >&2; exit 1 ;;
    esac
done

if [ -n "$KMAX" ] && [ -n "$MP" ]; then
    echo "kmax with mp does not compile with gfortran; use compile_kmax_mp.sh or compile_kmax_spice_mp.sh (Intel) instead" >&2
    exit 1
fi

# "-cpp" is needed for conditional compilation and "-ffree-line-length-none" for the long source lines
FLAGS="${OPT:--O3} -cpp -ffree-line-length-none"
TARGET="FDTD"
if [ -n "$KMAX" ];  then FLAGS="$FLAGS -Duse_kmax_version";  TARGET="$TARGET-KMAX";  fi
if [ -n "$SPICE" ]; then FLAGS="$FLAGS -Duse_spice_version"; TARGET="$TARGET-SPICE"; fi
if [ -n "$MP" ];    then FLAGS="$FLAGS -fopenmp";            TARGET="$TARGET-MP";    fi

if [ -z "$SPICE" ]; then
    $FC $FLAGS fdtd_solver.f90 -o "$TARGET"
else
    if [ -z "$NGSPICE_LIBS" ]; then
        NGSPICE_LIBS=$(pkg-config --libs ngspice 2>/dev/null || echo "-lngspice")
    fi
    $CC -O2 -c ngspice_interfaces.c
    $FC -c ngspice_interface.F90
    $FC -c circuit.F90
    $FC $FLAGS -c fdtd_solver.f90
    $FC $FLAGS fdtd_solver.o circuit.o ngspice_interface.o ngspice_interfaces.o $NGSPICE_LIBS -o "$TARGET"
fi
echo "Built $TARGET"
