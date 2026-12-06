#!/bin/bash
# Step 08 on Koa: classify one marker's ASVs as 20 jobs that run at the same time.
# Each job takes every 20th ASV (see --part/--parts in 08_classify_asvs.py).
#
# From the project folder on Koa:
#   sbatch scripts/koa_classify.slurm 16S
#   squeue -u $USER                                                      # watch the jobs
#   .venv/bin/python scripts/08_classify_asvs.py --marker 16S --merge    # after all 20 finish
#
# kill-shared jobs can be stopped early when the cluster needs the cores. --requeue puts
# them back in the queue, and finished ASVs are kept, so nothing is lost. To re-send one part:
#   sbatch --array=7 scripts/koa_classify.slurm 16S
#
# Memory: the largest library (COI) used 1.3 GB on the laptop, so 8 GB leaves room.

#SBATCH --job-name=sw_classify
#SBATCH --partition=kill-shared
#SBATCH --array=0-19
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/%x-%A_part%a.log

set -euo pipefail
MARKER=$1
PARTS=20   # must match the size of --array above

module load PYTHON_MODULE   # the same module the .venv was made with (see README)
export NUMBA_NUM_THREADS=$SLURM_CPUS_PER_TASK   # numba uses only the cores this job was given
.venv/bin/python scripts/08_classify_asvs.py --marker "$MARKER" --part "$SLURM_ARRAY_TASK_ID" --parts "$PARTS"
