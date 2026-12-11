#!/bin/bash
#SBATCH -J pvk_p3x_a
#SBATCH --partition=gpu_a100
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH -t 04:00:00
#SBATCH -o slurm-%j.out
set -o pipefail
module load 2025 GCC/14.2.0 CUDA/12.8.0
export OMP_NUM_THREADS=18
cd ~/cspbbr3/p3x
export PYTHONPATH=$HOME/cspbbr3/pilot/pylib:$PYTHONPATH
$HOME/software/mlip-bench/bin/python -u relax_dots.py $HOME/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json $(cat tasks_a.txt)
