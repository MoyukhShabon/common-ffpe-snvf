#!/usr/bin/env Rscript
# Build FFPE SNV training tables from evaluation outputs.
#
# Model scores come from model-scores_truths.  Model features come from the
# same tables, except FIFA, whose inference features live in the
# *_extracted_features.csv files under the FIFA output directory.
#
# Deduplication is currently disabled.  The commented feature vectors and
# select_features() calls below can be re-enabled to deduplicate overlapping
# features.

suppressPackageStartupMessages({
	library(arrow)
	library(dplyr)
	library(jsonlite)
})

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

RUN_DATASETS <- c(
	"ena_chong21", "ena_oh15", "ena_srp044740",
	"ega_bonnet18", "ega_luad", "gdc_tcga", "seqc2_wes", "seqc2_wgs"
)

DATASETS <- list(
	ena_chong21 = list(
		dataset = "ena_chong21",
		eval_dir = "../../analysis-ena-ffpe/eval/PRJEB44073/filtered_pass-orientation-exome-blacklist-macni-micr1234/model-scores_truths",
		fifa_dir = "../../analysis-ena-ffpe/ffpe-snvf/PRJEB44073/filtered_pass-orientation-exome/fifa",
		variant_set = "filtered_pass-orientation-exome-blacklist-macni-micr1234",
		feature_variant_set = "filtered_pass-orientation-exome-blacklist-macni-micr1234"
	),
	ena_oh15 = list(
		dataset = "ena_oh15",
		eval_dir = "../../analysis-ena-ffpe/eval/SRP065941/filtered_pass-orientation-exome-blacklist-micr1234/model-scores_truths",
		fifa_dir = "../../analysis-ena-ffpe/ffpe-snvf/SRP065941/filtered_pass-orientation-exome/fifa",
		variant_set = "filtered_pass-orientation-exome-blacklist-micr1234",
		feature_variant_set = "filtered_pass-orientation-exome-blacklist-micr1234"
	),
	ena_srp044740 = list(
		dataset = "ena_srp044740",
		eval_dir = "../../analysis-ena-ffpe/eval/SRP044740/filtered_pass-orientation-exome-blacklist-macni/model-scores_truths",
		fifa_dir = "../../analysis-ena-ffpe/ffpe-snvf/SRP044740/filtered_pass-orientation-exome/fifa",
		variant_set = "filtered_pass-orientation-exome-blacklist-macni",
		feature_variant_set = "filtered_pass-orientation-exome-blacklist-macni"
	),
	ega_bonnet18 = list(
		dataset = "ega_bonnet18",
		eval_dir = "../../analysis-ega-ffpe/eval/EGAD00001004066/somatic_filtered-exome-blacklist-micr1234/model-scores_truths",
		fifa_dir = "../../analysis-ega-ffpe/ffpe-snvf/EGAD00001004066/somatic_filtered-exome/fifa",
		variant_set = "somatic_filtered-exome-blacklist-micr1234",
		feature_variant_set = "somatic_filtered-exome-blacklist-micr1234"
	),
	ega_luad = list(
		dataset = "ega_luad",
		eval_dir = "../../analysis-ega-ffpe/eval/EGAD50000001950/filtered_pass-alignment-exome-blacklist-micr1234/model-scores_truths",
		fifa_dir = "../../analysis-ega-ffpe/ffpe-snvf/EGAD50000001950/filtered_pass-orientation-exome/fifa",
		variant_set = "filtered_pass-alignment-exome-blacklist-micr1234",
		feature_variant_set = "filtered_pass-alignment-exome-blacklist-micr1234"
	),
	gdc_tcga = list(
		dataset = "gdc_tcga",
		eval_dir = "../../analysis-tcga-ffpe/gdc/vcf-tumor-only-eval/filtered_pass-orientation-dp15pileup-blacklist-macni-micr1234/model-scores_truths",
		fifa_dir = "../../analysis-tcga-ffpe/gdc/vcf-tumor-only-ffpe-snvf/filtered_pass-orientation-dp15pileup/fifa",
		variant_set = "filtered_pass-orientation-dp15pileup-blacklist-macni-micr1234",
		feature_variant_set = "filtered_pass-orientation-dp15pileup-blacklist-macni-micr1234"
	),
	seqc2_wes = list(
		dataset = "seqc2_wes",
		eval_dir = "../../analysis-seqc2-ffpe/eval_wes-wgs-gt-union/FFX/mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234/model-scores_truths",
		fifa_dir = "../../analysis-seqc2-ffpe/ffpe-snvf/FFX/mutect2-tn_filtered_pass-orientation-exome/fifa",
		variant_set = "mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234",
		feature_variant_set = "mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234"
	),
	seqc2_wgs = list(
		dataset = "seqc2_wgs",
		eval_dir = "../../analysis-seqc2-ffpe/eval_wes-wgs-gt-union/FFG/mutect2-tn_filtered_pass-orientation-blacklist/model-scores_truths",
		fifa_dir = "../../analysis-seqc2-ffpe/ffpe-snvf/FFG/mutect2-tn_filtered_pass-orientation-blacklist/fifa",
		variant_set = "mutect2-tn_filtered_pass-orientation-blacklist",
		feature_variant_set = "mutect2-tn_filtered_pass-orientation-blacklist"
	)
)

MODEL_STEMS <- list(
	ciscall = "ciscall",
	deepsomatic = "deepsomatic",
	ffperase = "ffperase",
	ffpolish = "ffpolish",
	ideafix = c("ideafix", "ideafix-xgboost"),
	fifa = "fifa",
	firevat = "firevat",
	gatk_fbob = "gatk-fbob",
	gatk_obmm = "gatk-obmm",
	mobsnvf = "mobsnvf",
	sobdetector = "sobdetector",
	vafsnvf = "vafsnvf"
)

BASE_MODEL <- "ffperase"
SCORE_MODELS <- names(MODEL_STEMS)
FEATURE_MODELS <- c("ffperase", "ffpolish", "ideafix", "fifa")
KEY <- c("sample_name", "chrom", "pos", "ref", "alt")

# Columns that are not inference features for the four ML models.  The other
# filters contribute only their score column.
EXCLUDE <- list(
	ffperase = c("dataset", "end", "artifact_raw_predicts", "artifact_predicts"),
	ffpolish = c("dataset", "filter", "ffpolish_pred"),
	ideafix = c("dataset", "filter", "deamination"),
	fifa = c("dataset", "sample", "cohort", "predicted", "probability")
)

# ---------------------------------------------------------------------------
# Deduplication selection (DISABLED)
#
# The feature vectors and the select_features() calls in process_dataset()
# are commented out.  Every model feature is currently carried through.
# To re-enable deduplication, uncomment these vectors and replace the active
# select_all_features() calls with select_features().
#
# Assessment of overlapping features (checked across EGA, ENA, SEQC2 WES):
#   * FFPOLISH 5p-end distances are all zero in every dataset; FIFA has values.
#   * FIFA is also more complete for ref/var base quality and ref/var
#     position-as-fraction (full non-NA coverage, many more distinct values).
#   * FFPOLISH is better for 3p-end distances, mismatch fractions, sum
#     mismatch qualities, and variable clipped length; the FIFA duplicates of
#     those are all zero or less variable.
#   * Counts, depth, VAF, strand counts and mapping quality are equivalent.
#   * FFG and TCGA have no FIFA run.  If dedup is enabled, keep the FFPOLISH
#     copies for those datasets.
# ---------------------------------------------------------------------------
#
# FFPERASE_FEATURES <- c(
# 	"5_base", "3_base",
# 	"vaf", "strand_bias",
# 	"avg_bq", "avg_alt_bq", "avg_mq", "avg_alt_mq", "avg_alt_mate_mq",
# 	"log_is_ratio", "log_alt_is_ratio", "avg_edit_dist", "avg_read_bal",
# 	"depth", "log_depth_ratio", "variant_reads", "variant_alleles",
# 	"pa_base_change_error", "pa_trinucleo_error",
# 	"bb_base_change_error", "bb_trinucleo_error"
# )
#
# FFPOLISH_FEATURES <- c(
# 	"tumor_ref_count",
# 	"tumor_ref_avg_mapping_quality",
# # 	"tumor_ref_avg_basequality",  # FIFA duplicate is more complete
# 	"tumor_ref_avg_se_mapping_quality",
# 	"tumor_ref_num_plus_strand", "tumor_ref_num_minus_strand",
# # 	"tumor_ref_avg_pos_as_fraction",  # FIFA duplicate is more complete
# 	"tumor_ref_avg_num_mismaches_as_fraction",
# 	"tumor_ref_avg_sum_mismatch_qualities",
# 	"tumor_ref_num_q2_containing_reads",
# 	"tumor_ref_avg_distance_to_q2_start_in_q2_reads",
# 	"tumor_ref_avg_clipped_length",
# 	"tumor_ref_avg_distance_to_effective_3p_end",
# # 	"tumor_ref_avg_distance_to_effective_5p_end",  # all zero in FFPOLISH
# 	"tumor_var_count",
# 	"tumor_var_avg_mapping_quality",
# # 	"tumor_var_avg_basequality",  # FIFA duplicate is more complete
# 	"tumor_var_avg_se_mapping_quality",
# 	"tumor_var_num_plus_strand", "tumor_var_num_minus_strand",
# # 	"tumor_var_avg_pos_as_fraction",  # FIFA duplicate is more complete
# 	"tumor_var_avg_num_mismaches_as_fraction",
# 	"tumor_var_avg_sum_mismatch_qualities",
# 	"tumor_var_num_q2_containing_reads",
# 	"tumor_var_avg_distance_to_q2_start_in_q2_reads",
# 	"tumor_var_avg_clipped_length",
# 	"tumor_var_avg_distance_to_effective_3p_end",
# # 	"tumor_var_avg_distance_to_effective_5p_end",  # all zero in FFPOLISH
# 	"tumor_other_bases_count", "tumor_depth", "tumor_VAF"
# )
#
# IDEAFIX_FEATURES <- c("deam_score")
#
# FIFA_FEATURES <- c(
# 	# FIFA-unique
# 	"FDeamC", "SOB",
# 	"trinucleotide_context", "pentanucleotide_context",
# 	"window_gc_cont", "window_seq_entropy", "window_median_cov",
# 	"window_cov_variance", "window_min_cov_ratio", "window_max_cov_ratio",
# 	"window_median_frag_len", "window_dup_frac", "window_multi_frac",
# 	"window_improper_frac", "window_median_mapq", "window_read_filter_frac",
# 	"tumor_ref_base_quality_frac", "num_total_reads", "tumor_reads_filtered",
# 	"avg_num_mismatches", "avg_sum_mismatch_base_quals",
# 	"tumor_ref_med_base_quality", "tumor_ref_med_mapping_quality",
# 	"tumor_ref_med_frag_len", "tumor_ref_med_distance_to_effective_3p_end",
# 	"tumor_ref_med_distance_to_effective_5p_end",
# 	"tumor_ref_normmed_distance_to_effective_3p_end",
# 	"tumor_ref_normmed_distance_to_effective_5p_end",
# 	"tumor_var_med_base_quality", "tumor_var_med_mapping_quality",
# 	"tumor_var_med_frag_len", "tumor_var_med_distance_to_effective_3p_end",
# 	"tumor_var_med_distance_to_effective_5p_end",
# 	"tumor_var_normmed_distance_to_effective_3p_end",
# 	"tumor_var_normmed_distance_to_effective_5p_end",
# 	"Tail",
# 	# FIFA-better duplicates (FFPOLISH copies disabled above)
# 	"tumor_ref_avg_base_quality", "tumor_var_avg_base_quality",
# 	"tumor_ref_avg_pos_as_fraction", "tumor_var_avg_pos_as_fraction",
# 	"tumor_ref_avg_distance_to_effective_5p_end",
# 	"tumor_var_avg_distance_to_effective_5p_end"
# 	# Remaining duplicates of FFPOLISH (omit when deduplicating):
# 	# "tumor_other_bases_count", "tumor_depth", "tumor_VAF",
# 	# "tumor_ref_count", "tumor_ref_num_plus_strand",
# 	# "tumor_ref_num_minus_strand",
# 	# "tumor_ref_avg_mapping_quality",
# 	# "tumor_ref_avg_num_mismatches_as_fraction",
# 	# "tumor_ref_avg_sum_mismatch_qualities",
# 	# "tumor_ref_avg_clipped_length",
# 	# "tumor_ref_avg_distance_to_effective_3p_end",
# 	# "tumor_var_count", "tumor_var_num_plus_strand",
# 	# "tumor_var_num_minus_strand",
# 	# "tumor_var_avg_mapping_quality",
# 	# "tumor_var_avg_num_mismatches_as_fraction",
# 	# "tumor_var_avg_sum_mismatch_qualities",
# 	# "tumor_var_avg_clipped_length",
# 	# "tumor_var_avg_distance_to_effective_3p_end"
# )

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

WARNINGS <- character(0)

warn <- function(dataset, fmt, ...) {
	msg <- sprintf(fmt, ...)
	full <- sprintf("[%s] %s", dataset, msg)
	message("WARNING: ", full)
	WARNINGS <<- c(WARNINGS, full)
	invisible(NULL)
}

as_flag <- function(x) {
	if (is.logical(x)) return(x)
	if (is.numeric(x)) return(x > 0)
	tolower(as.character(x)) %in% c("true", "t", "1")
}

normalise_table <- function(d) {
	d <- as.data.frame(d)
	d$chrom <- as.character(d$chrom)
	d$pos <- as.integer(d$pos)
	d$ref <- as.character(d$ref)
	d$alt <- as.character(d$alt)
	# read_delim_arrow keeps 5_BASE/3_BASE; old read.delim renamed them.
	names(d)[names(d) == "x5_base"] <- "5_base"
	names(d)[names(d) == "x3_base"] <- "3_base"
	for (col in grep("^in_ff_", names(d), value = TRUE)) {
		d[[col]] <- as_flag(d[[col]])
	}
	if ("truth" %in% names(d)) d$truth <- as_flag(d$truth)
	if ("sample_name" %in% names(d)) {
		d <- d[!grepl("^all-", d$sample_name), , drop = FALSE]
	}
	d
}

#' Read one eval model table: all-samples parquet, per-sample parquet, TSV.
read_model <- function(eval_dir, model, dataset) {
	for (stem in MODEL_STEMS[[model]]) {
		path <- file.path(eval_dir, sprintf("all-samples_%s-scores_truths.parquet", stem))
		if (file.exists(path)) {
			return(normalise_table(as.data.frame(arrow::read_parquet(path))))
		}
	}
	for (stem in MODEL_STEMS[[model]]) {
		paths <- Sys.glob(file.path(
			eval_dir, "*", sprintf("*_%s-scores_truths.parquet", stem)
		))
		if (length(paths) > 0) {
			return(bind_rows(lapply(paths, function(path) {
				d <- as.data.frame(arrow::read_parquet(path))
				d$sample_name <- sub(
					sprintf("_%s-scores_truths\\.parquet$", stem),
					"", basename(path)
				)
				normalise_table(d)
			})))
		}
	}
	for (stem in MODEL_STEMS[[model]]) {
		path <- file.path(eval_dir, sprintf("all-samples_%s-scores_truths.tsv", stem))
		if (file.exists(path)) {
			warn(dataset, "%s parquet missing; reading TSV %s", model, path)
			return(normalise_table(
				as.data.frame(arrow::read_delim_arrow(path, delim = "\t"))
			))
		}
	}
	for (stem in MODEL_STEMS[[model]]) {
		paths <- Sys.glob(file.path(
			eval_dir, "*", sprintf("*_%s-scores_truths.tsv", stem)
		))
		if (length(paths) > 0) {
			warn(dataset, "%s parquet missing; reading %d per-sample TSV(s)",
				model, length(paths))
			return(bind_rows(lapply(paths, function(path) {
				d <- as.data.frame(arrow::read_delim_arrow(path, delim = "\t"))
				d$sample_name <- sub(
					sprintf("_%s-scores_truths\\.tsv$", stem),
					"", basename(path)
				)
				normalise_table(d)
			})))
		}
	}
	NULL
}

#' FIFA inference features live in *_extracted_features.csv, not eval tables.
read_fifa_features <- function(fifa_dir, dataset) {
	if (is.null(fifa_dir) || is.na(fifa_dir) || !dir.exists(fifa_dir)) {
		return(NULL)
	}
	paths <- Sys.glob(file.path(fifa_dir, "*", "*_extracted_features.csv"))
	if (length(paths) == 0) {
		warn(dataset, "no FIFA extracted feature CSVs under %s", fifa_dir)
		return(NULL)
	}
	frames <- lapply(paths, function(path) {
		d <- as.data.frame(arrow::read_delim_arrow(path, delim = ","))
		parsed <- utils::strcapture(
			"^([^:]+):([0-9]+)_([^>]+)>(.+)$",
			d$Variant,
			data.frame(
				chrom = character(), pos = integer(),
				ref = character(), alt = character()
			)
		)
		d <- cbind(d, parsed)
		# FIFA outputs are <sample>_extracted_features.csv.  For TCGA the
		# directory is the case id while the file is the BAM/sample id used
		# by the evaluation tables, so use the filename prefix.
		sample_name <- sub("_extracted_features\\.csv$", "", basename(path))
		if (identical(sample_name, basename(path))) {
			sample_name <- basename(dirname(path))
		}
		d$sample_name <- sample_name
		normalise_table(d)
	})
	d <- bind_rows(frames)
	d <- d[complete.cases(d[, KEY]), , drop = FALSE]
	d[!duplicated(d[, KEY]), , drop = FALSE]
}

#' All features except metadata/predictions, prefixed with the model name.
select_all_features <- function(d, model, dataset, exclude) {
	key_cols <- c(
		KEY, grep("^in_ff_", names(d), value = TRUE), "truth", "score"
	)
	feature_cols <- setdiff(names(d), c(key_cols, exclude))
	d <- d[, c(KEY, feature_cols, "score"), drop = FALSE]
	if (length(feature_cols) > 0) {
		names(d)[names(d) %in% feature_cols] <- paste0(model, "_", feature_cols)
	}
	names(d)[names(d) == "score"] <- paste0("score_", model)
	d[!duplicated(d[, KEY]), , drop = FALSE]
}

# Disabled deduplication selector.  Uncomment together with the vectors above.
# select_features <- function(d, features, model, dataset, score_col) {
# 	keep <- intersect(features, names(d))
# 	d <- d[, c(KEY, keep, "score"), drop = FALSE]
# 	names(d)[names(d) %in% keep] <- paste0(model, "_", keep)
# 	names(d)[names(d) == "score"] <- score_col
# 	d[!duplicated(d[, KEY]), , drop = FALSE]
# }

drop_dead_columns <- function(d, dataset) {
	protected <- c(
		KEY, "dataset", "variant_set", "ground_truth",
		grep("^in_ff_", names(d), value = TRUE),
		grep("^score_", names(d), value = TRUE)
	)
	dead <- names(d)[!names(d) %in% protected & vapply(d, function(x) {
		y <- x[!is.na(x)]
		length(y) == 0 || length(unique(y)) == 1
	}, logical(1))]
	if (length(dead) > 0) {
		warn(dataset, "dropping all-NA/constant feature columns: %s",
			paste(dead, collapse = ", "))
	}
	d[, setdiff(names(d), dead), drop = FALSE]
}

write_parquet_meta <- function(d, path, metadata) {
	schema <- arrow::schema(d)
	schema$metadata <- lapply(metadata, as.character)
	sink <- arrow::FileOutputStream$create(path)
	on.exit(try(sink$close(), silent = TRUE), add = TRUE)
	props <- arrow::ParquetWriterProperties$create(
		column_names = schema$names, compression = "snappy"
	)
	writer <- arrow::ParquetFileWriter$create(
		schema = schema, sink = sink, properties = props
	)
	writer$WriteTable(arrow::Table$create(d), 65536L)
	writer$Close()
	sink$close()
	invisible(path)
}

# ---------------------------------------------------------------------------
# Dataset assembly
# ---------------------------------------------------------------------------

process_dataset <- function(cfg) {
	message("\n=== ", cfg$dataset, " | ", cfg$variant_set, " ===")
	eval_dir <- normalizePath(cfg$eval_dir, mustWork = FALSE)
	if (!dir.exists(eval_dir)) {
		warn(cfg$dataset, "eval directory not found: %s", eval_dir)
		return(invisible(NULL))
	}

	tables <- list()
	for (model in SCORE_MODELS) {
		tables[[model]] <- read_model(eval_dir, model, cfg$dataset)
		if (is.null(tables[[model]])) {
			warn(cfg$dataset, "%s scores not found in %s", model, eval_dir)
		}
	}

	base <- tables[[BASE_MODEL]]
	if (is.null(base)) {
		warn(cfg$dataset, "base model '%s' missing; skipping dataset", BASE_MODEL)
		return(invisible(NULL))
	}

	# Base table: target rows, matched-FF flags, truth, FFPErase features/score.
	ff_cols <- grep("^in_ff_", names(base), value = TRUE)
	base <- normalise_table(base)
	base_features <- setdiff(
		names(base), c(KEY, ff_cols, "truth", "score", EXCLUDE[[BASE_MODEL]])
	)
	base <- base[, c(KEY, ff_cols, "truth", "score", base_features), drop = FALSE]
	names(base)[names(base) %in% base_features] <- paste0(BASE_MODEL, "_", base_features)
	names(base)[names(base) == "truth"] <- "ground_truth"
	names(base)[names(base) == "score"] <- paste0("score_", BASE_MODEL)

	out <- base

	for (model in setdiff(SCORE_MODELS, BASE_MODEL)) {
		tab <- tables[[model]]
		score_col <- paste0("score_", model)
		if (is.null(tab)) {
			out[[score_col]] <- NA_real_
			next
		}
		if (model %in% FEATURE_MODELS) {
			tab <- select_all_features(tab, model, cfg$dataset, EXCLUDE[[model]])
		} else {
			# Non-ML filters have no inference feature vector: score only.
			tab <- tab[, c(KEY, "score"), drop = FALSE]
			names(tab)[names(tab) == "score"] <- score_col
			tab <- tab[!duplicated(tab[, KEY]), , drop = FALSE]
		}
		out <- left_join(out, tab, by = KEY)
	}

	# FIFA inference features (extracted CSV), joined to the target rows.
	fifa <- read_fifa_features(cfg$fifa_dir, cfg$dataset)
	if (!is.null(fifa)) {
		fifa_features <- setdiff(
			names(fifa), c(KEY, "Variant", "Sample", "Cohort")
		)
		fifa <- fifa[, c(KEY, fifa_features), drop = FALSE]
		names(fifa)[names(fifa) %in% fifa_features] <-
			paste0("fifa_", fifa_features)
		out <- left_join(out, fifa, by = KEY)
	}

	out$dataset <- cfg$dataset
	out$variant_set <- cfg$variant_set
	out <- drop_dead_columns(out, cfg$dataset)

	front <- c(
		"dataset", "sample_name", "variant_set",
		"chrom", "pos", "ref", "alt",
		grep("^in_ff_", names(out), value = TRUE),
		"ground_truth",
		grep("^score_", names(out), value = TRUE)
	)
	out <- out[, c(intersect(front, names(out)), setdiff(names(out), front))]

	meta <- list(
		dataset = cfg$dataset,
		variant_set = cfg$variant_set,
		feature_variant_set = cfg$feature_variant_set,
		eval_dir = eval_dir,
		fifa_dir = ifelse(is.na(cfg$fifa_dir), "", cfg$fifa_dir),
		generator = "collect_2.R",
		generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
		n_rows = as.character(nrow(out)),
		n_samples = as.character(length(unique(out$sample_name))),
		models_found = toJSON(
			setNames(nm = SCORE_MODELS, lapply(SCORE_MODELS, function(m) !is.null(tables[[m]]))),
			auto_unbox = TRUE
		),
		scores = toJSON(grep("^score_", names(out), value = TRUE)),
		features = toJSON(setdiff(
			names(out),
			c(KEY, "dataset", "variant_set", "ground_truth",
				grep("^in_ff_", names(out), value = TRUE),
				grep("^score_", names(out), value = TRUE))
		))
	)

	path <- sprintf("%s_%s_var-annot_score_label.parquet", cfg$dataset, cfg$variant_set)
	write_parquet_meta(out, path, meta)
	message(sprintf("Wrote %s (%d rows x %d columns)", path, nrow(out), ncol(out)))

	rm(out, tables, fifa)
	gc()
	invisible(TRUE)
}

main <- function(datasets = RUN_DATASETS) {
	WARNINGS <<- character(0)

	for (ds in datasets) {
		cfg <- DATASETS[[ds]]
		if (is.null(cfg)) {
			warn(ds, "unknown dataset key; skipping")
			next
		}
		tryCatch(
			process_dataset(cfg),
			error = function(e) warn(ds, "dataset failed: %s", conditionMessage(e))
		)
		gc()
	}

	if (length(WARNINGS) > 0) {
		message(sprintf("\n%d warning(s):", length(WARNINGS)))
		for (w in WARNINGS) message("  - ", w)
	} else {
		message("\nNo warnings.")
	}
	invisible(NULL)
}

if (sys.nframe() == 0L) {
	main()
}
