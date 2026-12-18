#!/bin/sh
# Run from the GAMER src directory, beside configure.py.
# Ten selected isotopes plus X_aux, Ye, SumY, and Cutout.
#exec python3 configure.py --machine=eureka_gnu --model=HYDRO --eos=USER --flu_scheme=MHM_RP \
#    --hdf5=true --double=true --gpu=false --mpi=true --openmp=true \
#    --gravity=true --fftw=FFTW3 --mhd=false --nlevel=9 --patch_size=8 --passive=14 "$@"
exec python3 configure.py --machine=local_gnu --model=HYDRO --eos=USER --flu_scheme=MHM_RP \
    --hdf5=true --double=true --gpu=false --mpi=true --openmp=true \
    --gravity=true --fftw=FFTW3 --mhd=false --nlevel=9 --patch_size=8 --passive=14 "$@"
