#!/bin/bash
#SBATCH -J pvk_subunit
#SBATCH --partition=gpu_a100
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH -t 05:00:00
#SBATCH --array=0-3
#SBATCH -o slurm-%A_%a.out
set -o pipefail
module load 2025 GCC/14.2.0 CUDA/12.8.0
export OMP_NUM_THREADS=18
cd ~/cspbbr3/p12_subunit
export PYTHONPATH=$HOME/cspbbr3/pilot/pylib:$PYTHONPATH
$HOME/software/mlip-bench/bin/python -u subunit.py $HOME/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json $SLURM_ARRAY_TASK_ID 4
