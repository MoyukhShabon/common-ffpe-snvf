#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# MicroSEC Wrapper Script (Single Sample Mode)
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
	library(argparser)
	library(MicroSEC)
	library(dplyr)
	library(readr)
	library(stringr)
	library(Rsamtools)
	library(BiocGenerics)
	library(Biostrings)
	library(GenomicRanges)
	library(IRanges)
	library(tictoc)
	library(parallel)
})


# ------------------------------------------------------------------------------
# Argument Parsing
# ------------------------------------------------------------------------------

p <- arg_parser("MicroSEC: Mutation filtering pipeline (Single Sample)")
p <- add_argument(p, "--sample_info", help = "Path to the sample information TSV file (1 row)", type = "character")
p <- add_argument(p, "--output_dir", help = "Directory to save final outputs", type = "character")
p <- add_argument(p, "--progress", help = "Show progress bar (Y/N)", default = "N", type = "character")
p <- add_argument(p, "--chunk_size", help = "Number of variants per chunk. Mutations exceeding this count are processed in serial chunks.", default = 10000, type = "integer")
p <- add_argument(p, "--threads", help = "Number of chunks to process in parallel. 1 = serial; >1 processes that many chunks concurrently.", default = 4, type = "integer")
p <- add_argument(p, "--force", help = "Force rerun of all chunks, ignoring any cached chunk results on disk.", flag = TRUE)

argv <- parse_args(p)

# Validate inputs
if (is.na(argv$sample_info) || !file.exists(argv$sample_info)) {
	stop("Error: Sample info file not found.")
}

if (is.na(argv$chunk_size) || argv$chunk_size < 1) {
	stop("Error: --chunk_size must be a positive integer.")
}

if (is.na(argv$threads) || argv$threads < 1) {
	stop("Error: --threads must be a positive integer (>= 1).")
}

dir.create(argv$output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper Functions
# ------------------------------------------------------------------------------

#' Execute system command with error checking
run_cmd <- function(cmd) {
	exit_code <- system(cmd)
	if (exit_code != 0) {
		stop(paste("Command failed with exit code", exit_code, ":", cmd))
	}
}

#' Calculate download regions using GenomicRanges
get_target_regions <- function(df_mutation) {
	# Create GRanges object from mutations
	gr <- GRanges(
		seqnames = df_mutation$Chr,
		ranges = IRanges(start = df_mutation$Pos, end = df_mutation$Pos)
	)

	# Merge features within 400bp of each other
	gr_reduced <- reduce(gr, min.gapwidth = 400)

	# Add padding (200bp on both sides)
	start(gr_reduced) <- pmax(1, start(gr_reduced) - 200)
	end(gr_reduced) <- end(gr_reduced) + 200

	# Convert to data frame for BED format
	df_bed <- data.frame(
		chrom = seqnames(gr_reduced),
		chromStart = start(gr_reduced) - 1, # BED format uses 0-based start
		chromEnd = end(gr_reduced) # BED format uses 1-based end
	)

	return(df_bed)
}


#' Process BAM file: Sort, Index, Subset (Slim)
#' Saves files directly to inputs_dir/slim-bam/filename.bam
subset_bam <- function(bam_file, sample_name, df_mutation, ref_genome_path, inputs_dir) {

	bam_basename <- sub("\\.bam$|\\.cram$", "", basename(bam_file))
	bam_file_slim <- file.path(inputs_dir, paste0(bam_basename, ".SLIM.bam"))
	bam_file_tmp <- file.path(inputs_dir, paste0(bam_basename, ".tmp.bam"))
	bed_file <- file.path(inputs_dir, paste0(bam_basename, ".bed"))

	# Check if SLIM BAM already exists
	if (file.exists(bam_file_slim) && file.exists(paste0(bam_file_slim, ".bai"))) {
		message(paste("Slim BAM already exists:", bam_file_slim))
		return(bam_file_slim)
	}

	# 1. Handle Indexing / Sorting of original file if needed
	is_cram <- tools::file_ext(bam_file) == "cram"
	index_ext <- if (is_cram) ".crai" else ".bai"

	# Check for index file (either file.bam.bai or file.bai)
	if (!(file.exists(paste0(bam_file, index_ext)) || file.exists(gsub("\\.bam$|\\.cram$", index_ext, bam_file)))) {
		message(paste("Sorting/Indexing original file:", bam_file))

		sorted_path <- file.path(sorted_bam_dir, paste0(bam_basename, "_sort", if (is_cram) ".cram" else ".bam"))

		# Sort
		sort_cmd <- paste("samtools sort -@ 4",
						if (is_cram) "-O cram" else "",
						"-o", sorted_path, bam_file)
		run_cmd(sort_cmd)

		# Index
		run_cmd(paste("samtools index -@ 4", sorted_path))

		# Update bam_file to point to the new sorted file
		bam_file <- sorted_path
	}

	# 2. Create BED file
	message("Calculating target regions...")
	df_bed <- get_target_regions(df_mutation)
	# write_tsv is from readr, ensures tab separation
	write_tsv(df_bed, file = bed_file, col_names = FALSE, progress = FALSE)

	# 3. Subset (Slim) the BAM
	message(paste("Subsetting BAM to:", bam_file_slim))

	ref_opt <- if (is_cram && !is.null(ref_genome_path)) paste("-T", ref_genome_path) else ""

	# View regions to Temporary BAM
	cmd_view <- paste("samtools view -b -h --no-PG", ref_opt,
						"-L", bed_file,
						bam_file, ">", bam_file_tmp)
	run_cmd(cmd_view)

	# 4. Sort and Index the Slim BAM
	cmd_sort_slim <- paste("samtools sort -@ 4 -o", bam_file_slim, bam_file_tmp)
	run_cmd(cmd_sort_slim)

	cmd_index_slim <- paste("samtools index -@ 4", bam_file_slim)
	run_cmd(cmd_index_slim)

	# Cleanup
	if (file.exists(bam_file_tmp)) file.remove(bam_file_tmp)

	return(bam_file_slim)
}


#' Split a mutation data frame into a list of chunks of at most `chunk_size` rows.
#' Returns a list with a single element (all rows) if the data frame does not
#' exceed `chunk_size`.
split_into_chunks <- function(df_mutation, chunk_size) {
	n_mut <- nrow(df_mutation)

	if (n_mut == 0) {
		return(list(df_mutation))
	}

	if (n_mut <= chunk_size) {
		return(list(df_mutation))
	}

	# Group row indices into contiguous blocks of size `chunk_size`
	chunk_groups <- ceiling(seq_len(n_mut) / chunk_size)
	idx_list <- split(seq_len(n_mut), chunk_groups)

	lapply(idx_list, function(idx) df_mutation[idx, , drop = FALSE])
}


#' Run the full MicroSEC analysis pipeline on a single mutation chunk.
#' All shared resources (df_bam, ref_genome, etc.) are passed in explicitly.
process_chunk <- function(df_mutation_chunk,
							df_bam,
							ref_genome,
							chr_no,
							sample_name,
							read_length,
							adapter_1,
							adapter_2,
							progress_bar) {

	read_check_res <- fun_read_check(
		df_mutation = df_mutation_chunk,
		df_bam = df_bam,
		ref_genome = ref_genome,
		sample_name = sample_name,
		read_length = read_length,
		adapter_1 = adapter_1,
		adapter_2 = adapter_2,
		short_homology_search_length = 4,
		min_homology_search = 40,
		progress_bar = progress_bar
	)

	msec <- read_check_res[[1]]
	homology_search <- read_check_res[[2]]
	mut_depth <- read_check_res[[3]]

	homology_res <- fun_homology(
		msec,
		homology_search,
		min_homology_search = 40,
		ref_genome = ref_genome,
		chr_no = chr_no,
		progress_bar = progress_bar
	)

	summary_res <- fun_summary(homology_res)

	msec_final <- fun_analysis(
		msec = summary_res,
		mut_depth = mut_depth,
		short_homology_search_length = 4,
		min_homology_search = 40,
		threshold_p = 10^(-6),
		threshold_hairpin_ratio = 0.50,
		threshold_short_length = 0.75,
		threshold_distant_homology = 0.15,
		threshold_soft_clip_ratio = 0.50,
		threshold_low_quality_rate = 0.1,
		homopolymer_length = 15
	)

	return(msec_final)
}


# ------------------------------------------------------------------------------
# Main Execution
# ------------------------------------------------------------------------------

tic("Total Execution")

# Load Sample Info
sample_info <- read_tsv(argv$sample_info, show_col_types = FALSE)

if (nrow(sample_info) != 1) {
	stop(paste("Expected exactly 1 row in sample_info, found:", nrow(sample_info)))
}

# Extract Row Data
row <- sample_info[1, ]
s_name <- row$sample_name
mut_file <- row$mutation_file
bam_path <- row$bam_file
read_len <- as.integer(row$read_length)
adapt1   <- row$adapter_1
adapt2   <- if ("adapter_2" %in% colnames(row) && !is.na(row$adapter_2)) row$adapter_2 else adapt1
organism_id <- row$genome_build
ref_genome_path <- if ("ref_genome" %in% colnames(row)) row$ref_genome else NULL

message(paste0("Processing Sample: ", s_name))


# --- 1. Load Genome & Mutations ---
tic("Data Loading")

ref_genome <- fun_load_genome(organism_id)
chr_no <- fun_load_chr_no(organism_id)

df_mutation <- fun_load_mutation(
	mut_file,
	s_name,
	ref_genome,
	chr_no
)

toc(log = TRUE)

# --- 2. Prepare BAM ---
tic("BAM Processing")
# Determine inputs directory based on mutation file location
inputs_dir <- dirname(argv$sample_info)

# Note: BAM subsetting uses the full mutation set so the slimmed BAM covers
# every region needed by all chunks.
final_bam_path <- subset_bam(
	bam_file = bam_path,
	sample_name = s_name,
	df_mutation = df_mutation,
	ref_genome_path = ref_genome_path,
	inputs_dir = inputs_dir
)

toc(log = TRUE)

# --- 3. MicroSEC Analysis (Chunked, serial or parallel) ---
tic("Main Analysis")

# Directory for per-chunk result caching.
chunks_dir <- file.path(argv$output_dir, "chunks")
dir.create(chunks_dir, recursive = TRUE, showWarnings = FALSE)

# Split mutations into chunks.
chunks <- split_into_chunks(df_mutation, argv$chunk_size)
n_chunks <- length(chunks)

# Cap the worker count so we never spawn more workers than chunks.
n_workers <- min(argv$threads, n_chunks)

message(paste0(
	"Total variants: ", nrow(df_mutation),
	" | Chunk size: ", argv$chunk_size,
	" | Number of chunks: ", n_chunks,
	" | Requested threads: ", argv$threads,
	" | Effective workers: ", n_workers
))

# Determine which chunk result files already exist on disk.
chunk_files <- file.path(
	chunks_dir,
	paste0(s_name, ".chunk_", sprintf("%04d", seq_len(n_chunks)), ".tsv")
)
existing <- file.exists(chunk_files)

if (argv$force) {
	message("--force supplied: rerunning all chunks (ignoring cached results).")
} else if (any(existing)) {
	message(paste0(
		"Found ", sum(existing), " of ", n_chunks,
		" cached chunk result(s); these will be skipped."
	))
}

# Indices of chunks that actually need computing.
to_run <- which(argv$force | !existing)

# Only load the slimmed BAM if at least one chunk must be (re)computed.
# In parallel mode it is loaded once in the parent and shared with forked
# workers via copy-on-write, so it is never read more than once.
df_bam <- NULL
if (length(to_run) > 0) {
	print("Loading BAM...")
	df_bam <- fun_load_bam(final_bam_path)
} else {
	message("All chunks cached; skipping BAM load.")
}

# Progress bars from concurrent workers would interleave unreadably, so they
# are forced off whenever more than one worker is active.
chunk_progress <- if (n_workers > 1) "N" else argv$progress

#' Process a single chunk by index: honour the skip/cache logic, run the
#' pipeline if needed, write the result to disk, and return a timing record.
process_chunk_to_file <- function(i) {
	chunk_file <- chunk_files[i]

	if (!argv$force && existing[i]) {
		message(paste0(
			"--- Skipping chunk ", i, " of ", n_chunks,
			" (cached result found: ", basename(chunk_file), ") ---"
		))
		return(NULL)
	}

	df_mut_chunk <- chunks[[i]]

	message(paste0(
		"--- Processing chunk ", i, " of ", n_chunks,
		" (", nrow(df_mut_chunk), " variants) ---"
	))

	start_time <- Sys.time()

	chunk_result <- process_chunk(
		df_mutation_chunk = df_mut_chunk,
		df_bam = df_bam,
		ref_genome = ref_genome,
		chr_no = chr_no,
		sample_name = s_name,
		read_length = read_len,
		adapter_1 = adapt1,
		adapter_2 = adapt2,
		progress_bar = chunk_progress
	)

	# Write this chunk's result to disk immediately.
	write.table(chunk_result, chunk_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

	elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

	data.frame(
		section = paste0("Chunk ", i),
		seconds = elapsed,
		stringsAsFactors = FALSE
	)
}

# Dispatch chunks either serially or in parallel.
if (n_workers <= 1) {
	message("Running chunks serially (threads = 1).")
	chunk_timing_list <- lapply(seq_len(n_chunks), process_chunk_to_file)
} else {
	message(paste0("Running chunks in parallel across ", n_workers, " workers."))
	chunk_timing_list <- mclapply(
		seq_len(n_chunks),
		process_chunk_to_file,
		mc.cores = n_workers,
		mc.preschedule = FALSE
	)

	# mclapply returns try-error objects for any worker that failed; surface them.
	failed <- vapply(chunk_timing_list, function(x) inherits(x, "try-error"), logical(1))
	if (any(failed)) {
		stop(paste0(
			"Parallel processing failed for chunk(s): ",
			paste(which(failed), collapse = ", "), "\n",
			paste(unlist(chunk_timing_list[failed]), collapse = "\n")
		))
	}
}

# Collect per-chunk timing records (skipped chunks contribute NULL).
chunk_timings_df <- dplyr::bind_rows(Filter(Negate(is.null), chunk_timing_list))

# Combine results from all chunks by reading them back from disk. This ensures
# the final output is identical whether a chunk was just computed or loaded
# from a cached file, and works regardless of serial/parallel execution.
chunk_results <- lapply(chunk_files, function(f) {
	read_tsv(f, show_col_types = FALSE)
})
msec_final <- dplyr::bind_rows(chunk_results)

toc(log = TRUE)

# --- 4. Save Results ---
out_file <- file.path(argv$output_dir, paste0(s_name, ".microsec.tsv"))
write.table(msec_final, out_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

message(paste("Finished:", s_name))

toc(log = TRUE)

# --- 5. Process Timing Logs ---
raw_log <- tic.log(format = FALSE)
timings_df <- do.call(rbind, lapply(raw_log, function(x) {
	data.frame(
		section = x$msg,
		seconds = x$toc - x$tic,
		stringsAsFactors = FALSE
	)
}))

# Append per-chunk timings (captured manually so they survive parallel forks).
if (nrow(chunk_timings_df) > 0) {
	timings_df <- rbind(timings_df, chunk_timings_df)
}

timings_df$minutes <- round(timings_df$seconds / 60, 4)
timings_df$seconds <- round(timings_df$seconds, 4)

write.table(timings_df, file.path(argv$output_dir, paste0(s_name, ".runtime.tsv")), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
