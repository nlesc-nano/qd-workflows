#!/bin/bash
#SBATCH -J pvk_pilot2
#SBATCH --partition=gpu_a100
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH -t 04:00:00
#SBATCH -o slurm-%j.out
set -o pipefail
module load 2025 GCC/14.2.0 CUDA/12.8.0   # symmetrix links libcudart.so.12 from this module
export OMP_NUM_THREADS=18
cd ~/cspbbr3/pilot2
export PYTHONPATH=$HOME/cspbbr3/pilot/pylib:$PYTHONPATH
PY=$HOME/software/mlip-bench/bin/python
nvidia-smi -L
# small first, ligated last
$PY -u relax_md.py $HOME/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json \
  $(ls in | sed 's/.xyz//' | grep -v '^L_' | xargs -I{} sh -c 'echo $(sed -n 1p in/{}.xyz) {}' | sort -n | awk '{print $2}') \
  $(ls in | sed 's/.xyz//' | grep '^L_')
