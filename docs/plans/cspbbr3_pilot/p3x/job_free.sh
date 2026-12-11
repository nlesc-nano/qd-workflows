#!/bin/bash
#SBATCH -J pvk_p3x_free
#SBATCH --partition=gpu_a100
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH -t 02:00:00
#SBATCH -o slurm-%j.out
set -o pipefail
module load 2025 GCC/14.2.0 CUDA/12.8.0   # symmetrix links libcudart.so.12 from this module
export OMP_NUM_THREADS=18
cd ~/cspbbr3/p3x
export PYTHONPATH=$HOME/cspbbr3/pilot/pylib:$PYTHONPATH
$HOME/software/mlip-bench/bin/python -u run_free.py $HOME/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json \
  CsX Cs2X2 PbBrX PbX2 PbBrX_L1 PbX2_L1 PbX2_L2
