#!/bin/bash
#SBATCH -J pvk_sx
#SBATCH -p general
#SBATCH --qos=test
#SBATCH --gres=gpu:1
#SBATCH --constraint=a100
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=12G
#SBATCH -t 00:10:00
#SBATCH -o /scratch/iinfante/cspbbr3_p2b/relax/slurm-sx-%j.out
# one link of a chain of 10-min test-QoS jobs: relax_map_sx.py over TASKS (keys already done are skipped)
# sbatch job_chain_sx.sh TASKS TAG
set -o pipefail
source /etc/profile >/dev/null 2>&1; module load GCC/14.2.0 CUDA/12.8.0
export LD_LIBRARY_PATH=$HOME/.conda/envs/qdw-compute/lib:$LD_LIBRARY_PATH
export PYTHONPATH=/scratch/iinfante/qdw_tests/carbox/pylib OMP_NUM_THREADS=8 RELAX_DIR=/scratch/iinfante/cspbbr3_p2b/relax/new
cd /scratch/iinfante/cspbbr3_p2b/relax
left=$(python3 -c "
import json,glob,sys
d={json.loads(l)['key'] for f in glob.glob('new/out/rows_*.jsonl') for l in open(f) if json.loads(l).get('status')=='ok'}
print(sum(k not in d for k in open('$1').read().split()))")
echo "left $left"; [ "$left" = 0 ] && exit 0
timeout 560 /scratch/iinfante/software/symx-env/bin/python -u relax_map_sx.py /scratch/iinfante/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json $1 $2 2>&1 | grep -v -i warn
exit 0
