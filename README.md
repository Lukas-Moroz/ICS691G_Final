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
| 08 | `08_classify_asvs.py` (+ `koa_classify.slurm`) | Smith–Waterman: every ASV against its whole reference library |
| 09 | `09_tune_scoring.py` | Week 12: compare match/mismatch/gap scores on held-out references |
| 10 | `10_compare_birds.py` | bird profiles, Jaccard distances, PERMANOVA (plain and controlled), figures 1–4 |
| 11 | `11_compare_to_paper.py` | my results vs. every number the paper reports, figure 5 |
| 12 | `12_white_eye_overlap.py` | optional: native species vs. Warbling White-eyes on the same island, figure 6 |

## Setup

```
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
Rscript -e 'install.packages("BiocManager"); BiocManager::install("dada2")'
.venv/bin/python -m unittest discover -s tests -v
```

The project folder is in iCloud-synced `~/Documents`, and the disk is nearly full, so macOS
offloads files (including parts of `.venv`) and scripts then stall. Before the big run,
move the data out of iCloud:

```
mv data ~/ics691g_data && ln -s ~/ics691g_data data
```

## Final run (all 358 birds)

Steps 01–04 are done already (`data/processed/birds.tsv`, `data/reference/`).

**1. Reads and ASVs (laptop, about 3 h of downloading plus about 1 h of DADA2 per marker).**
Re-running step 07 replaces the 40-bird ASVs and deletes their old classifications.

```
for m in COI ITS2 16S; do
  .venv/bin/python scripts/05_download_reads.py --marker $m     # no --subset = all birds
  .venv/bin/python scripts/06_trim_primers.py --marker $m
  Rscript scripts/07_make_asvs.R $m
done
```

**2. Smith–Waterman classification on Koa.** Each ASV is compared with its whole reference
library: about 9 s (COI), 8 s (ITS2) or 6 s (16S) per ASV on the laptop. The paper found about
1,800 COI, 1,200 ITS2 and 21,000 16S ASVs (~42 h on the laptop), so each marker is split into
20 Koa jobs that run at the same time. Step 08 uses match 1, mismatch −3 and gap −5.
Week 12's test (`results/week12/`) ranked these first for all three markers: they named 2–3
more held-out genera of 300 than the checkpoint's 2/−3/−5, with no more wrong genera.

```
# Laptop: copy the code, the ASVs and the references to Koa scratch (-R keeps the folder layout)
KOA=koa.its.hawaii.edu:/mnt/lustre/koa/scratch/lmoroz/ICS691G_Final
rsync -aR scripts requirements.txt data/processed/COI data/processed/ITS2 data/processed/16S \
      data/reference/COI data/reference/ITS2 data/reference/16S $KOA/

# Koa, once: make the Python environment
ssh koa.its.hawaii.edu
cd /mnt/lustre/koa/scratch/lmoroz/ICS691G_Final
module avail lang/Python      # pick a Python 3.11+ module, write its name in place of
                              # PYTHON_MODULE in scripts/koa_classify.slurm, then load it:
module load <that module>
python3 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
mkdir -p data/logs results

# Koa: 20 jobs per marker; merge each marker once its 20 jobs are done (squeue -u $USER is empty)
sbatch scripts/koa_classify.slurm COI
sbatch scripts/koa_classify.slurm ITS2
sbatch scripts/koa_classify.slurm 16S
.venv/bin/python scripts/08_classify_asvs.py --marker COI --merge
.venv/bin/python scripts/08_classify_asvs.py --marker ITS2 --merge
.venv/bin/python scripts/08_classify_asvs.py --marker 16S --merge
exit

# Laptop: fetch the classifications and the per-job benchmark lines
for m in COI ITS2 16S; do rsync -a $KOA/data/processed/$m/classifications.tsv data/processed/$m/; done
rsync -a $KOA/results/benchmark.tsv results/benchmark_koa.tsv   # keeps the laptop benchmarks
```

If `--merge` says ASVs are missing, a job was stopped and not re-queued: `grep -L "'part'" data/logs/sw_classify-*`
lists logs without a final benchmark line; re-send that part with `sbatch --array=<part> scripts/koa_classify.slurm <MARKER>`.
For other scores, add `--match/--mismatch/--gap` to the last line of `koa_classify.slurm`.
Without Koa, the same step runs on the laptop: `.venv/bin/python scripts/08_classify_asvs.py --marker 16S`.

**3. Comparisons and figures (minutes).** These write to `results/final/`.

```
.venv/bin/python scripts/10_compare_birds.py           # profiles at family level
.venv/bin/python scripts/11_compare_to_paper.py
.venv/bin/python scripts/12_white_eye_overlap.py
.venv/bin/python scripts/10_compare_birds.py --rank genus --out results/final/genus   # same tests at genus level
```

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
| `../benchmark.tsv`, `../benchmark_koa.tsv` | ASVs, letters, runtime and peak memory of every step 08 run (laptop, and one line per Koa job) |
