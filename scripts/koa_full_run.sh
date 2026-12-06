#!/bin/bash
# The whole final run on Koa (all 358 birds), submitted as a chain of jobs.
# Each job starts only after the one it needs has finished without errors.
# Run from the project folder, after the setup job (sbatch scripts/koa_run.slurm setup):
#   bash scripts/koa_full_run.sh          # the final run, results in results/final/
#   bash scripts/koa_full_run.sh test     # same chain on the 40 checkpoint birds and the
#                                         # 40 most common ASVs per marker, in results/test/
# Watch with squeue -u $USER; each job's output is in data/logs/.
# If a job fails, Koa cancels the jobs that were waiting for it. Fix the problem and
# submit the failed step and the ones after it by hand
# (README, "If a job fails"). Do not re-run this whole script: step 07 would make new
# ASVs and throw away the finished Smith–Waterman results.

set -euo pipefail
reads_option=""
top_option=""
out=results/final
if [[ "${1:-}" == "test" ]]; then
    reads_option="--subset"
    top_option="--top 40"
    out=results/test
fi

merged=""
after_reads=""   # download one marker at a time: ENA refuses connections when too many come at once
after_align=""   # Smith-Waterman one marker at a time, so at most 4 class nodes are busy
for marker in COI ITS2 16S; do
    reads=$(sbatch --parsable $after_reads scripts/koa_run.slurm python scripts/05_download_reads.py --marker $marker $reads_option)
    after_reads="--dependency=afterany:$reads"
    trim=$(sbatch --parsable --dependency=afterok:$reads scripts/koa_run.slurm python scripts/06_trim_primers.py --marker $marker)
    asvs=$(sbatch --parsable --dependency=afterok:$trim scripts/koa_run.slurm Rscript scripts/07_make_asvs.R $marker)
    align=$(sbatch --parsable --dependency=afterok:$asvs$after_align scripts/koa_classify.slurm $marker $top_option)
    after_align=",afterany:$align"
    merge=$(sbatch --parsable --dependency=afterok:$align scripts/koa_run.slurm python scripts/08_classify_asvs.py --marker $marker $top_option --merge)
    merged="$merged:$merge"
    echo "$marker: download $reads, trim $trim, ASVs $asvs, Smith-Waterman $align (20 parts), merge $merge"
done

# Comparisons and figures, once all three markers are merged.
compare=$(sbatch --parsable --dependency=afterok$merged scripts/koa_run.slurm python scripts/10_compare_birds.py --out $out)
paper=$(sbatch --parsable --dependency=afterok:$compare scripts/koa_run.slurm python scripts/11_compare_to_paper.py --out $out)
white_eye=$(sbatch --parsable --dependency=afterok:$compare scripts/koa_run.slurm python scripts/12_white_eye_overlap.py --out $out)
genus=$(sbatch --parsable --dependency=afterok$merged scripts/koa_run.slurm python scripts/10_compare_birds.py --rank genus --out $out/genus)
echo "comparisons: birds $compare, paper $paper, white-eyes $white_eye, genus level $genus"
