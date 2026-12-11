#!/bin/bash
#SBATCH -J pvk_dftchk2
#SBATCH --partition=genoa
#SBATCH -N 1
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH -t 04:00:00
#SBATCH -o slurm-%j.out
module load 2025 CP2K/2025.2-foss-2025a
export OMP_NUM_THREADS=1
cd ~/cspbbr3/dft_check
for t in relax anneal; do
  srun cp2k.psmp -i ${t}_sm.inp -o ${t}_sm.out
  grep -E "SCF run converged|NOT converged|ENERGY\| Total FORCE_EVAL" ${t}_sm.out
done
