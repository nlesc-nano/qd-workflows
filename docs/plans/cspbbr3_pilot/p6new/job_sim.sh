#!/bin/bash
#SBATCH -J pvk_sim
#SBATCH -p general
#SBATCH --qos=test
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 00:10:00
#SBATCH -o /scratch/iinfante/cspbbr3_p2b/sim/slurm-%j.out
# sbatch job_sim.sh prep | sbatch job_sim.sh old|new NAME [simulator flags]
set -o pipefail
export LD_LIBRARY_PATH=$HOME/.conda/envs/qdw-compute/lib:$LD_LIBRARY_PATH OMP_NUM_THREADS=4
PY=$HOME/.conda/envs/qdw-compute/bin/python
R=/scratch/iinfante/cspbbr3_p2b/sim/root
if [ "$1" = prep ]; then $PY -u $R/p6new/prep_new.py $R 2>&1 | grep -v -i warn; exit; fi
map=$1; name=$2; shift 2
[ "$map" = new ] && export PVK_NET=$R/p6new
mkdir -p $R/runs_$map; cd $R/p6cal
$PY -u network_growth_pvk.py "$@" --json $R/runs_$map/$name.json 2>&1 | grep -v -i warn | tail -40
