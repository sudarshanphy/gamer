#!/bin/sh
# Run from the GAMER src directory, beside configure.py.
exec python3 configure.py --model=HYDRO --eos=USER --flu_scheme=MHM_RP \
    --hdf5=true --double=true --gpu=false --mpi=false --openmp=false \
    --gravity=false --mhd=false --nlevel=5 --passive=14 "$@"
