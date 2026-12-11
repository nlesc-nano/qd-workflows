#!/bin/bash
#SBATCH -J pvk_steps
#SBATCH --partition=gpu_a100
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH -t 12:00:00
#SBATCH -o slurm-%j.out
set -o pipefail
module load 2025 GCC/14.2.0 CUDA/12.8.0
export OMP_NUM_THREADS=18
cd ~/cspbbr3/p4relax_steps
export PYTHONPATH=$HOME/cspbbr3/pilot/pylib:$PYTHONPATH
$HOME/software/mlip-bench/bin/python -u relax_map.py $HOME/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json tasks_$1.txt $1
