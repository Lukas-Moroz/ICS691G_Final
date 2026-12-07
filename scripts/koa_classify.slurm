#!/bin/bash
# Step 08 on Koa: classify one marker's ASVs as 20 jobs (each takes every 20th ASV,
# see --part/--parts in 08_classify_asvs.py). At most 4 run at once (%4), so classmates
# can still use the ics691g nodes. From the project folder:
#   sbatch scripts/koa_classify.slurm 16S
#   (anything after the marker goes to step 08, e.g. sbatch scripts/koa_classify.slurm COI --top 40)
#   squeue -u $USER                                          # watch the jobs
#   sbatch scripts/koa_run.slurm python scripts/08_classify_asvs.py --marker 16S --merge   # after all 20 finish
#
# A stopped job can be sent again; finished ASVs are kept. To re-send only part 7:
#   sbatch --array=7 scripts/koa_classify.slurm 16S
# Faster: all 20 parts at once on the shared nodes. A stopped part is put back in the queue.
#   sbatch -p kill-shared -A uh --requeue --array=0-19 scripts/koa_classify.slurm 16S
# Memory: the largest library (COI) used 1.3 GB on the laptop, so 8 GB leaves room.

#SBATCH --job-name=sw_classify
#SBATCH --partition=ics691g
#SBATCH --account=ics691g
#SBATCH --array=0-19%4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=data/logs/%x-%A_part%a.log

set -euo pipefail
MARKER=$1
PARTS=20   # must match the size of --array above

module load lang/Python/3.13.5-GCCcore-14.3.0   # .venv's Python lives inside this module
export NUMBA_NUM_THREADS=$SLURM_CPUS_PER_TASK   # numba uses only the cores this job was given
.venv/bin/python scripts/08_classify_asvs.py --marker "$MARKER" --part "$SLURM_ARRAY_TASK_ID" --parts "$PARTS" "${@:2}"
