# Step 07. Infer amplicon sequence variants with DADA2
# Reads trimmed FASTQs from data/work/<MARKER>/trimmed/.
# Writes ASV sequences and counts under data/processed/<MARKER>/.
# Writes read counts for each stage to results/<MARKER>_read_tracking.tsv.

library(dada2)
set.seed(1)

# Set up paths for one marker
marker <- commandArgs(trailingOnly = TRUE)[1]
trimmed <- file.path("data", "work", marker, "trimmed")
filtered <- file.path("data", "work", marker, "filtered")
output <- file.path("data", "processed", marker)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
paired <- marker == "COI"  # ITS2 and 16S use read 1 only (docs/data_notes.md)

# 1. Filter reads with ambiguous bases or more than two expected errors.
forward_in <- sort(list.files(trimmed, pattern = "_R1.fastq.gz$", full.names = TRUE))
samples <- sub("_R1.fastq.gz$", "", basename(forward_in))
forward_out <- file.path(filtered, basename(forward_in))
names(forward_out) <- samples
if (paired) {
  reverse_in <- sub("_R1.fastq.gz$", "_R2.fastq.gz", forward_in)
  reverse_out <- file.path(filtered, basename(reverse_in))
  names(reverse_out) <- samples
  counts <- filterAndTrim(forward_in, forward_out, reverse_in, reverse_out,
                          maxN = 0, maxEE = c(2, 2), truncQ = 2, minLen = 50, multithread = TRUE)
} else {
  counts <- filterAndTrim(forward_in, forward_out,
                          maxN = 0, maxEE = 2, truncQ = 2, minLen = 50, multithread = TRUE)
}
keep <- counts[, "reads.out"] > 0
forward_out <- forward_out[keep]

# 2. Learn error rates, denoise each sample, and merge the paired COI reads.
errors_f <- learnErrors(forward_out, multithread = TRUE)
dada_f <- dada(forward_out, err = errors_f, multithread = TRUE)
if (paired) {
  reverse_out <- reverse_out[keep]
  errors_r <- learnErrors(reverse_out, multithread = TRUE)
  dada_r <- dada(reverse_out, err = errors_r, multithread = TRUE)
  merged <- mergePairs(dada_f, forward_out, dada_r, reverse_out)
  table <- makeSequenceTable(merged)
} else {
  table <- makeSequenceTable(dada_f)
}

# 3. Remove chimeras formed during PCR.
before_chimeras <- rowSums(table)
table <- removeBimeraDenovo(table, method = "consensus", multithread = TRUE)

# 4. Record read counts before filtering samples and ASVs.
tracking <- data.frame(sample_name = samples, after_trimming = counts[, "reads.in"],
                       after_filter = counts[, "reads.out"], after_denoise_merge = 0, after_chimeras = 0)
tracking$after_denoise_merge[keep] <- before_chimeras[samples[keep]]
tracking$after_chimeras[keep] <- rowSums(table)[samples[keep]]
dir.create("results", showWarnings = FALSE)
write.table(tracking, file.path("results", paste0(marker, "_read_tracking.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 5. Keep samples with at least 1,000 reads and ASVs with at least 10 reads.
table <- table[rowSums(table) >= 1000, , drop = FALSE]
table <- table[, colSums(table) >= 10, drop = FALSE]
table <- table[, order(colSums(table), decreasing = TRUE), drop = FALSE]

# 6. Save sequences and one count per sample and ASV.
ids <- sprintf("%s_ASV%04d", marker, seq_len(ncol(table)))
writeLines(paste0(">", ids, "\n", colnames(table)), file.path(output, "asv_sequences.fasta"))
rows <- which(table > 0, arr.ind = TRUE)
long <- data.frame(sample_name = rownames(table)[rows[, 1]],
                   asv_id = ids[rows[, 2]],
                   reads = table[rows])
long <- long[order(long$sample_name, long$asv_id), ]
write.table(long, file.path(output, "asv_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# New ASVs get new numbers, so old Smith–Waterman results (step 08) no longer match them.
unlink(c(file.path(output, "classifications.tsv"), file.path(output, "parts")), recursive = TRUE)

message(marker, ": ", nrow(table), " of ", length(samples), " samples kept, ", ncol(table), " ASVs")
unlink(filtered, recursive = TRUE)
