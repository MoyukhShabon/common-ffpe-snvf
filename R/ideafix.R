#!/usr/bin/env Rscript
library(ideafix)
library(io)
library(argparser)
library(tidyr)
library(dplyr)
library(tibble)
library(tictoc)

#' Safe XGBoost classification for sparse samples.
#'
#' The packaged model expects a fixed one-hot column set. Samples with few
#' C>T variants can miss dummy columns, which makes predict.preProcess fail.
#' Pad missing model columns with zero and align to the expected column order.
classify_variants_safe <- function(variant_descriptors, algorithm = "XGBoost") {
	if (tolower(algorithm) != "xgboost") {
		return(classify_variants(variant_descriptors = variant_descriptors, algorithm = algorithm))
	}
	model <- readRDS(system.file("extdata", "XGBoost_final_model.RDS", package = "ideafix"))
	x <- ideafix:::one_hot_encoding(variant_descriptors)
	expected <- model$preProcess$method$center
	missing <- setdiff(expected, colnames(x))
	for (nm in missing) x[[nm]] <- 0
	x <- x[, expected, drop = FALSE]
	pred <- stats::predict(model, as.matrix(x), type = "prob")
	thr <- 0.9439658
	pred_class <- ifelse(pred$X1 > thr, "deamination", "non-deamination") %>%
		factor(levels = c("non-deamination", "deamination"))
	tibble(
		CHROM = gsub(":.*", "", variant_descriptors$id),
		POS = gsub(".*:", "", variant_descriptors$id),
		REF = variant_descriptors$ref.allele,
		ALT = variant_descriptors$alt.allele,
		DEAM_SCORE = pred$X1,
		DEAMINATION = pred_class
	)
}

#' Read a VCF File
#'
#' @param path [string] The path to the VCF file.
#' @param columns [vector] of column names to keep in lowercase (optional).
#' @param split_multiallelic [logical] Splits multiallelic sties into biallelic (optional).
#'
#' @return [data.frame] Table containing VCF columns
read_vcf <- function(path, columns = NULL, split_multiallelic = TRUE) {
	all_lines <- readLines(path)
	filtered_lines <- grep("^##", all_lines, value = TRUE, invert = TRUE)

	vcf <- read.delim(
		text = filtered_lines,
		sep = "\t",
		check.names = FALSE
	)

	names(vcf)[1] <- sub("^#", "", names(vcf)[1])
	names(vcf) <- tolower(names(vcf))

	if (!is.null(columns)) {
		vcf <- vcf[, columns]
	}

	if (split_multiallelic) {
		vcf <- separate_rows(vcf, alt, sep = ",")
	}

	return(vcf)
}

#' Filter C>T variants
#' @param d	[data.frame] of variants
#' @param ref_col	[string] containing Reference allele column name
#' @param alt_col	[string] containing Alternate allele column name
#' @returns [data.frame] with only C:G>T:A mutations
ct_filter <- function(d, ref_col = "ref", alt_col = "alt", invert = FALSE) {
	ct_mask = ((d[["ref"]] == "C") & (d[["alt"]] == "T")) | ((d[["ref"]] == "G") & (d[["alt"]] == "A"))
	if (invert){
		d[!ct_mask,]
	} else {
		d[ct_mask,]
	}
}

#' Ideafix only runs on variants with VAF < 0.3 and Filter == PASS.
#' Essentially, calling them VAF>0.3 non-demaination (real mutations) and Filter != PASS as artifacts.
#' Thus, the filtered variants are restored with a score of 0 i.e highest confidence non-deaminations.
#' @param result [data.frame] This is the result from ideafix's classify_variants function.
#' @param vcf [string] path to the vcf file for the sample being analyzed
#' @param apply_ct_filter (logical) if TRUE (default) retains only C:G>T:A variants
#' @return [data.frame] Table with the VAF filtered variants restored
postprocess <- function(result, vcf, apply_ct_filter=TRUE) {
	tic("Postprocessing")
	# changes ideafix result col names to lowercase (chrom	pos	ref	alt	deam_score	deamination)
	names(result) <- tolower(names(result))

	# Reads all variants from vcf and applies a C>T filter if specified
	all_vars <- read_vcf(vcf, c("chrom", "pos", "ref", "alt", "filter"))
	if (apply_ct_filter) {
		all_vars <- ct_filter(all_vars)
	}

	# Merges the result table with all variants in to restore variants filtered out by the VAF<0.30 filter
	if (nrow(result) != 0){
		result_all_var <- merge(x = all_vars, y = result, by = c("chrom", "pos", "ref", "alt"), all.x = TRUE)
	} else {
		all_vars$deam_score <- NA
		all_vars$deamination <- NA
		result_all_var <- all_vars
	}

	result_all_var$deamination <- as.character(result_all_var$deamination)

	# Score is deamination probability. Therefore hard filtered variants are set to 0 i.e non-deamination
	result_all_var$deam_score <- ifelse(
		!is.na(result_all_var$deam_score),
		result_all_var$deam_score,
		ifelse(result_all_var$filter == "PASS", 0, 1)
	)

	result_all_var$deamination <- ifelse(
		!is.na(result_all_var$deamination),
		result_all_var$deamination,
		ifelse(result_all_var$filter == "PASS", "vaf>0.3", "non-PASS")
	)
	toc(log=TRUE)
	return(result_all_var)
}

# Parse Command-Line Arguments
p <- arg_parser("Perform FFPE SNVF with IdeaFix")
p <- add_argument(p, "--vcf", help = "path to the VCF file")
p <- add_argument(p, "--ref", help = "path to the reference genome")
p <- add_argument(p, "--outdir", help = "Output directory for the results", default = ".")
p <- add_argument(p, "--sample_name", help = "Name of Sample being filtered", default = NA)
p <- add_argument(p, "--main-model", help = "Main Ideafix model: xgboost or rf", default = "xgboost")
argv <- parse_args(p)

main_model <- tolower(argv$main_model)
if (!main_model %in% c("xgboost", "rf")) {
	stop("--main-model must be one of: xgboost, rf")
}

tic("Total Execution")
tic("Preamble")
# Assign Variables
vcf_path <- argv$vcf
ref_genome <- argv$ref
sample_name <- ifelse(is.na(argv$sample_name), unlist(strsplit(basename(vcf_path), "\\."))[1], argv$sample_name)
outdir <- argv$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

toc(log=TRUE)
tic("Feature Extraction")
message(cat(sprintf("\nProcessing %s \n", sample_name)))

temp_vcf <- NULL
if(endsWith(basename(vcf_path), ".vcf.gz")){
	message(cat(sprintf("\nVCF is compressed. Decompressing to %s \n", outdir)))
	temp_vcf <- tempfile(pattern = paste0(sample_name, "_"), tmpdir = outdir, fileext = ".vcf")
	on.exit(if (!is.null(temp_vcf) && file.exists(temp_vcf)) unlink(temp_vcf), add = TRUE)
	status <- system2("bcftools", args = c("view", "-o", temp_vcf, vcf_path))
	if (status != 0) stop("bcftools view failed")
	vcf_path <- temp_vcf
}

message(cat("\tGetting descriptors from VCF \n"))
descriptors <- get_descriptors(vcf_filename = vcf_path, fasta_filename = ref_genome, tmpdir = outdir)
## An error is thrown if inf values exist in the descriptors They are removed
descriptors <- filter(descriptors, if_all(where(is.numeric), ~ !is.infinite(.)))
toc(log=TRUE)

qwrite(descriptors, file.path(outdir, sprintf("%s.ideafix.descriptors.tsv", sample_name)))

xgb_out <- file.path(outdir, sprintf("%s.ideafix-xgboost.tsv", sample_name))
rf_out <- file.path(outdir, sprintf("%s.ideafix-rf.tsv", sample_name))

## Ideafix imposes an AF <= 0.3 and Filter == PASS. If no variants pass these then an empty descriptor data.frame is returned.
if(nrow(descriptors) == 0){
	message("No variant descriptors pass the filters")
	results <- postprocess(data.frame(), vcf_path)
	qwrite(results, xgb_out)
	qwrite(results, rf_out)
} else {
	tic("Inference - XGBoost")
	message(cat("\n\tRunning IdeaFix XGBoost Model \n"))
	predictions_xgboost <- classify_variants_safe(variant_descriptors = descriptors, algorithm = "XGBoost")
	toc(log=TRUE)
	predictions_xgboost <- postprocess(predictions_xgboost, vcf_path)
	message(cat(sprintf("\n\tWriting outputs to: %s/ \n", outdir)))
	qwrite(predictions_xgboost, xgb_out)

	tic("Inference - RF")
	message(cat("\n\tRunning IdeaFix RF Model \n"))
	predictions_rf <- classify_variants(variant_descriptors = descriptors, algorithm = "RF")
	toc(log=TRUE)
	predictions_rf <- postprocess(predictions_rf, vcf_path)
	qwrite(predictions_rf, rf_out)
}

if (main_model == "xgboost") {
	main_filename <- basename(xgb_out)
} else {
	main_filename <- basename(rf_out)
}
main_out <- file.path(outdir, main_filename)
if (!file.exists(main_out)) {
	stop("Main model output was not created: ", main_out)
}
link_path <- file.path(outdir, sprintf("%s.ideafix.tsv", sample_name))
unlink(link_path)
if (!file.symlink(main_filename, link_path)) {
	stop("Failed to create ideafix symlink: ", link_path)
}

toc(log=TRUE)

message(cat("\n\tComplete"))

if (!is.null(temp_vcf) && file.exists(temp_vcf)) {
	message("Removing temporary decompressed vcf")
	unlink(temp_vcf)
	temp_vcf <- NULL
}

# Process Timing Logs ---
raw_log <- tic.log(format = FALSE)
timings_df <- do.call(rbind, lapply(raw_log, function(x) {
	data.frame(
		section = x$msg,
		seconds = x$toc - x$tic
	)
}))
timings_df$minutes <- round(timings_df$seconds / 60, 4)
timings_df$seconds <- round(timings_df$seconds, 4)

qwrite(timings_df, file.path(outdir, sprintf("%s.runtime.tsv", sample_name)))
