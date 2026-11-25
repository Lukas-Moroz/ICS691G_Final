# ==================================================================================
# 07_make_asvs_dada2.R — Turn the primer-trimmed reads of one marker into ASVs.
#
# WHAT IS AN ASV?
#   An "amplicon sequence variant" is one exact DNA sequence that is really present in
#   the samples, as opposed to a copy with sequencing errors in it. The sequencer makes
#   small mistakes, so the same real sequence shows up as thousands of reads with
#   occasional wrong letters. DADA2 learns how often this sequencer makes each kind of
#   mistake, and uses that to tell real sequences from error copies.
#
# THE STEPS (the standard DADA2 tutorial, https://benjjneb.github.io/dada2/tutorial.html)
#   1. Quality filter: drop reads with too many likely errors or with an "N".
#   2. Learn the error rates from the data (separately for forward and reverse reads).
#   3. Denoise: find the real sequences in each sample.
#   4. Merge pairs: overlap each forward read with its reverse read into one sequence.
#   5. Build the table of how many reads of each sequence are in each sample.
#   6. Remove chimeras: fake sequences glued together from two real ones during PCR.
#   7. The paper's filters: drop samples with fewer than 1,000 reads, then drop ASVs
#      with fewer than 10 reads in total.
#   8. Write the results in the format of docs/contract.md.
#
# This is the one R file in the project, because DADA2 only exists for R.
# The paper (Costantini et al. 2024) also used DADA2, through QIIME 2.
#
# HOW TO RUN IT (from the project folder)
#   Rscript scripts/07_make_asvs_dada2.R COI
#   Rscript scripts/07_make_asvs_dada2.R COI --smoke-test     # the 2 smoke-test samples
#
# INPUT    data/work/<MARKER>/trimmed/<sample>_R1.fastq.gz and _R2.fastq.gz  (from script 06)
# OUTPUT   data/processed/<MARKER>/asv_sequences.fasta    one sequence per ASV, most common first
#          data/processed/<MARKER>/asv_counts.tsv         sample_name, asv_id, reads
#          results/<MARKER>_read_tracking.tsv             reads kept at every step, per sample
#          results/<MARKER>_error_rates.pdf               DADA2's error-rate plots (should
#                                                         follow the black lines roughly)
#   With --smoke-test, "data/" becomes "data/smoke/" and "results/" becomes "results/smoke/".
#   After a full (non-smoke) run, the temporary trimmed/ and filtered/ folders are
#   deleted to free disk space. The raw FASTQ files are kept.
# ==================================================================================

library(dada2)

MINIMUM_READS_PER_SAMPLE <- 1000   # the paper's sample filter
MINIMUM_READS_PER_ASV <- 10        # the paper's ASV filter
set.seed(1)                         # makes any random choices repeatable


# ---------------------------------------------------------------------------------
# Settings from the command line, and the folders to use
# ---------------------------------------------------------------------------------
read_command_line <- function() {
  # Returns a list with the marker name and whether this is a smoke test.
  words <- commandArgs(trailingOnly = TRUE)
  if (length(words) < 1 || !(words[1] %in% c("COI", "ITS2", "16S"))) {
    stop("Usage: Rscript scripts/07_make_asvs_dada2.R COI|ITS2|16S [--smoke-test]")
  }
  list(marker = words[1], smoke_test = "--smoke-test" %in% words)
}

find_project_folder <- function() {
  # Rscript records the script's own path as "--file=..."; the project folder is one level up.
  all_words <- commandArgs(trailingOnly = FALSE)
  file_word <- all_words[grep("^--file=", all_words)]
  script_path <- sub("^--file=", "", file_word)
  normalizePath(file.path(dirname(script_path), ".."))
}

make_folders <- function(project_folder, marker, smoke_test) {
  # Returns a list of all folder and file paths this script uses.
  if (smoke_test) {
    data_folder <- file.path(project_folder, "data", "smoke")
    results_folder <- file.path(project_folder, "results", "smoke")
  } else {
    data_folder <- file.path(project_folder, "data")
    results_folder <- file.path(project_folder, "results")
  }
  output_folder <- file.path(data_folder, "processed", marker)
  dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
  dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)
  list(
    trimmed = file.path(data_folder, "work", marker, "trimmed"),
    filtered = file.path(data_folder, "work", marker, "filtered"),
    asv_fasta = file.path(output_folder, "asv_sequences.fasta"),
    asv_counts = file.path(output_folder, "asv_counts.tsv"),
    tracking = file.path(results_folder, paste0(marker, "_read_tracking.tsv")),
    error_plots = file.path(results_folder, paste0(marker, "_error_rates.pdf"))
  )
}


# ---------------------------------------------------------------------------------
# Step 1: quality filter
# ---------------------------------------------------------------------------------
quality_filter <- function(folders) {
  # Finds the trimmed files, filters them, and returns a list with the sample names,
  # the filtered file paths, and DADA2's table of reads in / reads out per sample.
  forward_files <- sort(list.files(folders$trimmed, pattern = "_R1.fastq.gz$", full.names = TRUE))
  reverse_files <- sort(list.files(folders$trimmed, pattern = "_R2.fastq.gz$", full.names = TRUE))
  sample_names <- sub("_R1.fastq.gz$", "", basename(forward_files))
  if (length(forward_files) == 0) stop("No trimmed reads found in ", folders$trimmed)
  if (!identical(sample_names, sub("_R2.fastq.gz$", "", basename(reverse_files)))) {
    stop("The forward and reverse files do not list the same samples")
  }

  filtered_forward <- file.path(folders$filtered, paste0(sample_names, "_R1.fastq.gz"))
  filtered_reverse <- file.path(folders$filtered, paste0(sample_names, "_R2.fastq.gz"))
  names(filtered_forward) <- sample_names
  names(filtered_reverse) <- sample_names

  # maxEE = 2: drop a read if its quality scores suggest more than 2 errors.
  # maxN = 0: drop reads containing an "N" (DADA2 needs this).
  # truncQ = 2: cut a read where the quality drops to 2 (the lowest score).
  # minLen = 50: drop very short leftovers.
  # No fixed truncation length: script 06 already cut every read to the amplicon itself.
  counts <- filterAndTrim(forward_files, filtered_forward, reverse_files, filtered_reverse,
                          maxN = 0, maxEE = c(2, 2), truncQ = 2, minLen = 50,
                          rm.phix = TRUE, compress = TRUE, multithread = TRUE)
  rownames(counts) <- sample_names

  # A sample with no reads left would make the next steps fail, so set it aside.
  has_reads <- counts[, "reads.out"] > 0
  if (any(!has_reads)) {
    message("No reads left after filtering for: ", paste(sample_names[!has_reads], collapse = ", "))
  }
  list(sample_names = sample_names[has_reads],
       filtered_forward = filtered_forward[has_reads],
       filtered_reverse = filtered_reverse[has_reads],
       filter_counts = counts)
}


# ---------------------------------------------------------------------------------
# Steps 2-6: error rates, denoising, merging, table, chimeras
# ---------------------------------------------------------------------------------
count_reads <- function(dada_result) {
  # Number of reads in one sample's DADA2 result (or merge result).
  sum(getUniques(dada_result))
}

denoise_and_merge <- function(filtered, error_plot_file) {
  message("Learning the error rates (forward reads, then reverse reads)...")
  errors_forward <- learnErrors(filtered$filtered_forward, multithread = TRUE)
  errors_reverse <- learnErrors(filtered$filtered_reverse, multithread = TRUE)

  # Save DADA2's error plots: the fitted line should roughly follow the dots.
  pdf(error_plot_file)
  print(plotErrors(errors_forward, nominalQ = TRUE))
  print(plotErrors(errors_reverse, nominalQ = TRUE))
  dev.off()

  message("Denoising each sample...")
  dada_forward <- dada(filtered$filtered_forward, err = errors_forward, multithread = TRUE)
  dada_reverse <- dada(filtered$filtered_reverse, err = errors_reverse, multithread = TRUE)

  # With only one sample, dada() returns one result instead of a list; make it a list.
  if (length(filtered$sample_names) == 1) {
    dada_forward <- list(dada_forward)
    dada_reverse <- list(dada_reverse)
    names(dada_forward) <- filtered$sample_names
    names(dada_reverse) <- filtered$sample_names
  }

  message("Merging forward and reverse reads...")
  merged <- mergePairs(dada_forward, filtered$filtered_forward, dada_reverse, filtered$filtered_reverse)
  if (length(filtered$sample_names) == 1) {
    merged <- list(merged)
    names(merged) <- filtered$sample_names
  }

  sequence_table <- makeSequenceTable(merged)
  message("Removing chimeras...")
  without_chimeras <- removeBimeraDenovo(sequence_table, method = "consensus", multithread = TRUE)

  list(dada_forward = dada_forward, dada_reverse = dada_reverse, merged = merged,
       sequence_table = sequence_table, without_chimeras = without_chimeras)
}


# ---------------------------------------------------------------------------------
# Step 7: the paper's filters
# ---------------------------------------------------------------------------------
apply_paper_filters <- function(table) {
  # Rows are samples, columns are ASV sequences, cells are read counts.
  reads_per_sample <- rowSums(table)
  table <- table[reads_per_sample >= MINIMUM_READS_PER_SAMPLE, , drop = FALSE]
  reads_per_asv <- colSums(table)
  table <- table[, reads_per_asv >= MINIMUM_READS_PER_ASV, drop = FALSE]

  # Most common ASV first, so ASV0001 is the most common one.
  order_by_reads <- order(colSums(table), decreasing = TRUE)
  table[, order_by_reads, drop = FALSE]
}


# ---------------------------------------------------------------------------------
# Step 8: write the results
# ---------------------------------------------------------------------------------
make_asv_ids <- function(marker, number_of_asvs) {
  # COI_ASV0001, COI_ASV0002, ... (more digits if there are 10,000 or more ASVs).
  width <- max(4, nchar(as.character(number_of_asvs)))
  paste0(marker, "_ASV", formatC(seq_len(number_of_asvs), width = width, flag = "0"))
}

write_asv_fasta <- function(sequences, asv_ids, path) {
  # Two lines per ASV: ">ID" then the sequence. The vector is made full-size first,
  # because growing it one line at a time is very slow in R.
  lines <- character(2 * length(sequences))
  for (i in seq_along(sequences)) {
    lines[2 * i - 1] <- paste0(">", asv_ids[i])
    lines[2 * i] <- sequences[i]
  }
  writeLines(lines, path)
}

write_asv_counts <- function(table, asv_ids, path) {
  # One row per (sample, ASV) with at least one read: the "long" layout in docs/contract.md.
  pieces <- list()
  for (sample in rownames(table)) {
    counts <- table[sample, ]
    present <- counts > 0
    pieces[[sample]] <- data.frame(sample_name = sample, asv_id = asv_ids[present],
                                   reads = as.integer(counts[present]))
  }
  long_table <- do.call(rbind, pieces)   # stack the per-sample pieces into one table
  write.table(long_table, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

write_read_tracking <- function(filtered, steps, final_table, path) {
  # How many reads each sample kept after every step. Big drops point to problems.
  all_samples <- rownames(filtered$filter_counts)
  tracking <- data.frame(sample_name = all_samples,
                         after_primer_trimming = filtered$filter_counts[, "reads.in"],
                         after_quality_filter = filtered$filter_counts[, "reads.out"],
                         denoised_forward = 0, denoised_reverse = 0, merged = 0,
                         without_chimeras = 0, in_final_table = 0)
  for (sample in filtered$sample_names) {
    row <- which(all_samples == sample)
    tracking$denoised_forward[row] <- count_reads(steps$dada_forward[[sample]])
    tracking$denoised_reverse[row] <- count_reads(steps$dada_reverse[[sample]])
    tracking$merged[row] <- count_reads(steps$merged[[sample]])
    tracking$without_chimeras[row] <- sum(steps$without_chimeras[sample, ])
    if (sample %in% rownames(final_table)) {
      tracking$in_final_table[row] <- sum(final_table[sample, ])
    }
  }
  write.table(tracking, path, sep = "\t", quote = FALSE, row.names = FALSE)
  tracking
}


main <- function() {
  settings <- read_command_line()
  folders <- make_folders(find_project_folder(), settings$marker, settings$smoke_test)
  message("DADA2 ", packageVersion("dada2"), ": making ASVs for ", settings$marker,
          if (settings$smoke_test) " (smoke test)" else "")

  filtered <- quality_filter(folders)
  steps <- denoise_and_merge(filtered, folders$error_plots)
  final_table <- apply_paper_filters(steps$without_chimeras)

  asv_ids <- make_asv_ids(settings$marker, ncol(final_table))
  write_asv_fasta(colnames(final_table), asv_ids, folders$asv_fasta)
  write_asv_counts(final_table, asv_ids, folders$asv_counts)
  tracking <- write_read_tracking(filtered, steps, final_table, folders$tracking)

  message("")
  message("Samples: ", nrow(tracking), " in, ", nrow(final_table), " kept (at least ",
          MINIMUM_READS_PER_SAMPLE, " reads)")
  message("ASVs: ", ncol(steps$without_chimeras), " after chimera removal, ", ncol(final_table),
          " kept (at least ", MINIMUM_READS_PER_ASV, " reads)")
  message("Reads kept overall: ", round(100 * sum(tracking$in_final_table) /
                                          sum(tracking$after_primer_trimming), 1), "%")
  message("Wrote ", folders$asv_fasta)
  message("Wrote ", folders$asv_counts)
  message("Wrote ", folders$tracking)

  if (!settings$smoke_test) {
    message("Deleting the temporary trimmed/ and filtered/ folders to free disk space...")
    unlink(folders$trimmed, recursive = TRUE)
    unlink(folders$filtered, recursive = TRUE)
  }
}

main()
