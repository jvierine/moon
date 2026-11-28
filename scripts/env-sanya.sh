# Source within Slurm jobs on the Sanya cluster. Native Rust + MPICH; no Python runtime.
export PATH=/home/juha/.cargo/bin:/home/juha/texlive/bin/x86_64-linux:/opt/slurm/slurm-22.05.11/bin:/opt/soft/anaconda3/envs/py311/bin:$PATH
export HDF5_DIR=/opt/soft/anaconda3
export MPICC=/opt/soft/anaconda3/envs/py311/bin/mpicc
export MPICH_CC=gcc
export LIBCLANG_PATH=/opt/rh/llvm-toolset-7.0/root/usr/lib64
export LD_LIBRARY_PATH=/opt/rh/llvm-toolset-7.0/root/usr/lib64:/opt/soft/anaconda3/lib:/opt/soft/anaconda3/envs/py311/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
