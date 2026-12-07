# What Shapes Ecological Similarity Among Hawaiian Forest Birds?

ICS691G final project. Fecal DNA from 16 Hawaiian forest bird species
(Costantini et al. 2024, NCBI BioProject PRJNA1135247) was sequenced for three markers:
**COI** (arthropod diet), **ITS2** (plant diet) and **16S** (gut bacteria).
Every DNA sequence is named with a **Smith–Waterman aligner written from scratch**
([scripts/smith_waterman.py](scripts/smith_waterman.py)). Then we test whether birds on
the same island are more alike than birds with the same feeding guild or native status.

The core code is [Smith–Waterman](scripts/smith_waterman.py), the
[taxonomic assignment rules](scripts/classifier.py) and the [bird comparison](scripts/10_compare_birds.py).
The [data notes](docs/data_notes.md) explain how the workflow adapts the published methods.
The mid-term checkpoint (40 birds) is in [results/checkpoint/](results/checkpoint/checkpoint_draft.md).

## Steps

| Step | Script | What it does |
|---|---|---|
| 01–02 | `01_download_metadata.py`, `02_build_bird_table.py` | sample records → `birds.tsv` (358 study birds), `runs.tsv` |
| 03–04 | `03_download_references.py`, `04_prepare_references.py` | BOLD, DB4Q2 and SILVA in one simple format |
| 05–07 | `05_download_reads.py`, `06_trim_primers.py`, `07_make_asvs.R` | reads → primer trimming → DADA2 ASVs |
| 08 | `08_classify_asvs.py` | Smith–Waterman: every ASV against its whole reference library |
| 09 | `09_tune_scoring.py` | Week 12: compare match/mismatch/gap scores on held-out references |
| 10 | `10_compare_birds.py` | bird profiles, Jaccard distances, PERMANOVA (plain and controlled), figures 1–4 |
| 11 | `11_compare_to_paper.py` | my results vs. every number the paper reports, figure 5 |
| 12 | `12_white_eye_overlap.py` | optional: native species vs. Warbling White-eyes on the same island, figure 6 |
| Koa | `koa_run.slurm`, `koa_classify.slurm`, `koa_full_run.sh` | run any step as a job; step 08 as 20 jobs; the whole final run as one chain |

## Running on Koa

Everything runs as Slurm jobs on the `ics691g` class partition, from
`/mnt/lustre/koa/scratch/lmoroz/ICS691G_Final`. Koa's software modules exist only on the
compute nodes, so even setup is a job. [koa_run.slurm](scripts/koa_run.slurm) runs any one
step; Python steps use `.venv`, and R steps use Koa's Bioconductor module (DADA2 1.24).

**Once: copy the code and prepare the inputs** (about 5 minutes).

```
# Laptop
rsync -a --exclude __pycache__ README.md requirements.txt scripts config tests docs results \
      koa:/mnt/lustre/koa/scratch/lmoroz/ICS691G_Final/

# Koa
cd /mnt/lustre/koa/scratch/lmoroz/ICS691G_Final
mkdir -p data/logs
sbatch scripts/koa_run.slurm setup                                   # .venv from requirements.txt
sbatch scripts/koa_run.slurm python -m unittest discover -s tests
sbatch scripts/koa_run.slurm python scripts/01_download_metadata.py  # run list + sample records
sbatch scripts/koa_run.slurm python scripts/02_build_bird_table.py   # birds.tsv, runs.tsv
sbatch scripts/koa_run.slurm python scripts/03_download_references.py   # BOLD, DB4Q2, SILVA
sbatch scripts/koa_run.slurm python scripts/04_prepare_references.py    # one format for all three
```

Wait for each job to finish before the next (`squeue -u $USER`), or chain them with
`--dependency=afterok:<job number>`.

**The final run.** [koa_full_run.sh](scripts/koa_full_run.sh) submits every remaining step
as a chain of jobs, each starting when the one it needs is done: reads → primer trimming →
DADA2 ASVs → Smith–Waterman (20 jobs per marker, at most 4 at once) → merge → comparisons.
The `test` version runs the same chain on the 40 checkpoint birds and the 40 most common
ASVs per marker, into `results/test/`.

```
bash scripts/koa_full_run.sh test     # about 30 minutes
bash scripts/koa_full_run.sh          # the final run, into results/final/
```

Step 08 uses match 1, mismatch −3 and gap −5. Week 12's test (`results/week12/`) ranked
these first for all three markers: they named 2–3 more held-out genera of 300 than the
checkpoint's 2/−3/−5, with no more wrong genera.

**Fetch the results** to the laptop:

```
rsync -a koa:/mnt/lustre/koa/scratch/lmoroz/ICS691G_Final/results/ results/
```

**If a job fails**, Koa cancels the jobs that were waiting for it (`sacct -X` shows which
step failed). Read its log in `data/logs/`, fix the problem, and submit the failed step and
the ones after it by hand. Do not re-run `koa_full_run.sh`: step 07 would
make new ASVs and throw away the finished Smith–Waterman results. For example:

```
sbatch scripts/koa_run.slurm python scripts/05_download_reads.py --marker 16S   # finished files are kept
sbatch --array=7 scripts/koa_classify.slurm 16S                                 # re-send one Smith–Waterman part
sbatch scripts/koa_run.slurm python scripts/08_classify_asvs.py --marker 16S --merge
sbatch scripts/koa_run.slurm python scripts/10_compare_birds.py                 # then 11, 12
```

**To finish faster**, send a Smith–Waterman array to `kill-shared` (Koa's free-for-all
partition, with newer and idle nodes) and let all 20 parts run at once. Koa may stop
(preempt) a part there; `--requeue` puts it back in the queue and it carries on where it
stopped. The final 16S run went from about 5.5 h on the class nodes to about 1 h this way.

```
sbatch -p kill-shared -A uh --requeue --array=0-19 scripts/koa_classify.slurm 16S
```

**Without Koa**, run the same Python and R commands directly, e.g.
`.venv/bin/python scripts/08_classify_asvs.py --marker 16S` (about 35 h on the laptop for 16S;
a stopped run picks up where it left off).

## Outputs in `results/final/`

| File | Content |
|---|---|
| `bird_taxa.tsv` | every taxon found in every bird, with reads (the bird profiles) |
| `permanova.tsv` | R², pseudo-F and two p-values per marker and grouping: `p_value` shuffles labels over all birds; `p_controlled` shuffles island only within a species, and guild/native status only within an island |
| `figure1_classification.png` | how deeply each ASV was named |
| `figure2_within_vs_between.png` | distances between birds in the same vs. different groups |
| `figure3_factor_effects.png` | variation explained (R²) by island, guild, native status |
| `figure4_pcoa_by_island.png` | PCoA of the birds, one panel per island |
| `paper_comparison.tsv`, `figure5_paper_comparison.png` | ASV counts, naming depth, main taxa and R² vs. Costantini et al. 2024 |
| `white_eye_overlap.tsv`, `figure6_white_eye_overlap.png` | white-eyes vs. each native species on the same island |
| `../benchmark.tsv` | ASVs, letters, runtime and peak memory of every step 08 run (the checkpoint's laptop runs, then one line per Koa job) |
