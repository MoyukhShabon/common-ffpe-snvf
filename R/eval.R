#!/usr/bin/env Rscript

# This script contains functions for evaluation

library(io)
library(precrec)
library(tidyr)
library(arrow)


# A list of Chromosomes 1-22, X and Y
standard_chromosomes <- paste0("chr", c(1:22, "X", "Y"))


#' Build the score/truth table filename for a model and sample.
scores_truth_filename <- function(sample_name, model_name, ext = "parquet") {
	sprintf("%s_%s-scores_truths.%s", sample_name, model_name, ext)
}


#' Write a score/truth table as parquet to avoid losing precision.
write_scores_truth <- function(d, path) {
	arrow::write_parquet(as.data.frame(d), path)
}


#' Read a score/truth table, preferring parquet and falling back to legacy TSV.
read_scores_truth <- function(path) {
	resolved <- resolve_coordinates_path(path)
	if (!file.exists(resolved)) {
		return(NULL)
	}
	if (grepl("\\.parquet$", resolved)) {
		return(as.data.frame(arrow::read_parquet(resolved)))
	}
	read.delim(resolved)
}


#' Resolve a path to a coordinate table, preferring parquet over legacy TSV.
resolve_coordinates_path <- function(path) {
	if (file.exists(path)) {
		return(path)
	}
	alternative <- if (grepl("\\.parquet$", path)) {
		sub("\\.parquet$", ".tsv", path)
	} else {
		sub("\\.tsv$", ".parquet", path)
	}
	if (file.exists(alternative)) {
		return(alternative)
	}
	path
}


#' Read a coordinate table, preferring parquet and falling back to legacy TSV.
read_coordinates <- function(path) {
	resolved <- resolve_coordinates_path(path)
	if (!file.exists(resolved)) {
		stop(sprintf("Coordinate table not found: %s", path))
	}
	if (grepl("\\.parquet$", resolved)) {
		return(as.data.frame(arrow::read_parquet(resolved)))
	}
	read.delim(resolved)
}


#' Write a coordinate table as parquet.
write_coordinates <- function(d, path) {
	path <- sub("\\.tsv$", ".parquet", path)
	if (!grepl("\\.parquet$", path)) {
		path <- paste0(path, ".parquet")
	}
	arrow::write_parquet(as.data.frame(d), path)
}


#' List coordinate tables, preferring parquet and falling back to legacy TSV.
#' When both formats exist for the same table, only the parquet path is returned.
list_coordinates <- function(dir, stem, recursive = TRUE) {
	parquet_paths <- list.files(
		dir, pattern = paste0(stem, "\\.parquet$"),
		recursive = recursive, full.names = TRUE
	)
	tsv_paths <- list.files(
		dir, pattern = paste0(stem, "\\.tsv$"),
		recursive = recursive, full.names = TRUE
	)
	if (length(parquet_paths) && length(tsv_paths)) {
		paired_parquet <- sub("\\.tsv$", ".parquet", tsv_paths)
		tsv_paths <- tsv_paths[!paired_parquet %in% parquet_paths]
	}
	sort(c(parquet_paths, tsv_paths))
}


#' List score/truth tables, preferring parquet and falling back to legacy TSV.
#' When both formats exist for the same table, only the parquet path is returned.
list_scores_truths <- function(dir, stem, recursive = TRUE) {
	parquet_paths <- list.files(
		dir, pattern = paste0(stem, "\\.parquet$"),
		recursive = recursive, full.names = TRUE
	)
	tsv_paths <- list.files(
		dir, pattern = paste0(stem, "\\.tsv$"),
		recursive = recursive, full.names = TRUE
	)
	if (length(parquet_paths) && length(tsv_paths)) {
		paired_parquet <- sub("\\.tsv$", ".parquet", tsv_paths)
		tsv_paths <- tsv_paths[!paired_parquet %in% parquet_paths]
	}
	sort(c(parquet_paths, tsv_paths))
}


#' Read variants from a VCF File
#' @param path [string] The path to the VCF file.
#' @param columns [vector] of column names to keep in lowercase (optional).
#' @param split_multiallelic [logical] Splits multiallelic sties into biallelic (optional).
#' @return [data.frame] Table containing VCF columns
read_variants <- function(path, columns = NULL, split_multiallelic = TRUE) {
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
#' @param d [data.frame] of variants
#' @param ref_col [string] containing Reference allele column name
#' @param alt_col [string] containing Alternate allele column name
#' @param invert [logical] invert the filter
#' @return [data.frame] with only C:G>T:A mutations
ct_filter <- function(d, ref_col = "ref", alt_col = "alt", invert = FALSE) {
	# Use the variables ref_col/alt_col, not the hardcoded strings "ref"/"alt"
	ct_mask <- ((d[[ref_col]] == "C") & (d[[alt_col]] == "T")) | 
				((d[[ref_col]] == "G") & (d[[alt_col]] == "A"))
	
	if (invert){
		return(d[!ct_mask,])
	} else {
		return(d[ct_mask,])
	}
}


#' Convert a Phred-scaled score to a probability
#' @param q [numeric] Phred score, -10 log10(p)
#' @return [numeric] p
anti_phred <- function(q) {
	return(10^(-q / 10))
}


#' Create variant ID based on chrom, pos, ref, and alt
#' @param d [data.frame] of variants
#' @return [data.frame] of variant with ID annotation
add_id <- function(d) {
	d$snv <- with(d, paste(chrom, pos, ref, alt, sep="_"))
	return(d)
}


#' Annotate called variant with whether each variant is in the ground truth
#' variant call set
#' @param d [data.frame] of called variants to be annotated
#' @param truth [data.frame] of ground truth variants
#' @return [data.frame] with annotated ground truth label
annotate_truth <- function(d, truth) {
	d$truth <- d$snv %in% truth$snv;
	return(d)
}


#' Create a set of SNVs across multiple samples
#' @param paths [list] of strings with vcf paths
#' @return [data.frame] of variant union set with ID annotation
snv_union <- function(paths) {
	# Combine SNVs from VCF if multiple exists
	combined <- do.call(
		rbind,
		lapply(paths, function(vcf_path) read_vcf(vcf_path, columns = c("chrom", "pos", "ref", "alt")))
	)
	# only keep one instance of each variant
	union <- add_id(unique(combined))
	return(union)
}


#' Function to classify variants based on a set of Q values and a False Positive cutoff threshold
#' @param q [vector] of FDR adjusted p-values i.e. q-values
#' @param fp.cut [numeric] False Positive cutoff threshold
#' @return [logical] a boolean vector
adaptive_fdr_cut <- function(q, fp.cut) {
	n <- length(q);
	# adaptive threshold chosen to expect less than one false positive
	idx <- order(q);
	under <- which((1:n) * q[idx] < fp.cut);
	if (length(under) > 0) {
		top <- under[length(under)];
		pred <- logical(n);
		# select the top significant results
		pred[idx[1:top]] <- TRUE;
		pred
	} else {
		# none passes
		rep(FALSE, n)
	}
}


#' Function to label the models prediction based on the adaptive_fdr_cut function
#' @param df [data.frame] with model's scores
#' @param score [string] column name of score column
#' @param fp.cut [numeric] the false positive cut off value. Default = 0.5
#' @return [data.frame] of model's score with annotated prediction based on fp-cut
fdr_cut_pred <- function(df, score, fp.cut=0.5) {
	
	# Split artifact mutation type (e.g C>T) and 
	# non artifact mutation types (e.g non-C>T) into two dataframes
	df.arti <- df[complete.cases(df[[score]]), ]
	df.nonarti <- df[!complete.cases(df[[score]]), ]

	if(nrow(df.nonarti) != 0) {
		# For non C>T, mutate columns using direct assignment
		df.nonarti$score <- NA
		df.nonarti$q <- NA
		df.nonarti$pred <- TRUE
	}

	# Predict artifacts based on q-values and adaptive_fdr_cut function
	# set the 0 to machine precision
	df.arti$score <- ifelse(df.arti[[score]] == 0, .Machine$double.eps, df.arti[[score]])
	df.arti$q <- p.adjust(df.arti$score, "BH")
	# Get Predictions - TRUE being real muatation and FALSE being artifacts
	df.arti$pred <- adaptive_fdr_cut(df.arti$q, fp.cut)

	# Combine the C>T and non C>T dataframes back into one single dataframe
	df <- rbind(df.arti, df.nonarti)
	# Sort
	df <- df[order(df$chrom, df$pos), ]
	return(df)
}

############################

#' Construct the Ground Truth SNVs
#' To do this we make a union set for all the FF samples matched to this FFPE sample
#' This dataset has matched FFPE and FF from the same patient.
#' All samples within the same tissue type are matched
#' Hence, we select the frozen variants from the same tissue type as the FFPE sample
#' @param annot_d [data.frame] containing sample annotation for frozen samples
#' @param tissue [string] describing the type of tissue
#' @param vcf.dir [string] directory containing VCF files
#' @return [data.frame] of ground truth variants
construct_ground_truth <- function(annot_d, tissue, vcf.dir){

	annot_d <- annot_d[annot_d$tissue_type == tissue, ]

	## Obtain the sample names for the frozen samples within the same tissue
	samples <- annot_d$sample_name
	paths <- file.path(vcf.dir, samples, sprintf("%s.vcf.gz", samples))
	truths <- snv_union(paths)
	truths <- add_id(truths)
	return(truths)
}

#' Preprocess mobsnvf results
#' @param d [data.frame] of mobsnvf variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param vcf [data.frame] (optional)
#' @return [data.frame] with score and truth annotation
preprocess_mobsnvf <- function(d, truths=NULL, vcf=NULL) {
	# mobsnvf sets FOBP to NA for variants that are not C>T
	d <- d[!is.na(d$FOBP), ];
	# lower FOBP signifies real mutation.
	# Use the negative artifact probability instead of (1 - FOBP) so tiny
	# probabilities are not lost to floating-point cancellation.
	d$score <- -d$FOBP;
	if (!is.null(vcf)){
		d <- restore_snvs(d, vcf)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess vafsnvf results
#' @param d [data.frame] of vafsnvf variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param vcf [data.frame] (optional)
#' @return [data.frame] with score and truth annotation
preprocess_vafsnvf <- function(d, truths=NULL, vcf=NULL) {
	d <- d[!is.na(d$VAFF), ]
	# vafsnvf sets VAFF to NA for variants that are not C>T
	d$score <- d$VAFF;
	if (!is.null(vcf)){
		d <- restore_snvs(d, vcf)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess ideafix results
#' @param d [data.frame] of ideafix variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param vcf [data.frame] (optional)
#' @return [data.frame] with score and truth annotation
preprocess_ideafix <- function(d, truths=NULL, vcf=NULL) {
	d <- d[!is.na(d$deam_score), ]
	d$score <- -d$deam_score
	if (!is.null(vcf)){
		d <- restore_snvs(d, vcf)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess ffpolish results
#' @param d [data.frame] of ffpolish variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param vcf [data.frame] (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_ffpolish <- function(d, truths=NULL, vcf=NULL, ct_only=TRUE) {
	if(ct_only){
		d <- ct_filter(d)
	}
	d <- d[!is.na(d$score), ]
	if (!is.null(vcf)){
		d <- restore_snvs(d, vcf)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess SOBDetector results
#' @param d [data.frame] of SOBDetector variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param vcf [data.frame] (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_sobdetector <- function(d, truths=NULL, vcf=NULL, ct_only=TRUE) {
	# SOBDetector output column explanations:
	# 		artiStatus: Binary classification made by SOBDetector. Values are "snv" or "artifact"
	# 		SOB: This is the strand oreintation bias score column which ranges from 0 and 1. Exception values: "." or NaN. 
	# variants ignored by SOBdetector have score of "."
	d <- d[!(d$pArtifact == "."), ]
	# now, it's safe to convert to numeric
	d$pArtifact <- as.numeric(d$pArtifact)
	# SOBdetector score = 0 indicates that it is not artifact
	# variants classified by SOBdetect as "snv" have score of NaN
	d$pArtifact <- ifelse(is.nan(d$pArtifact), 0, d$pArtifact)
	### Precaution to remove the any NA Scores if present
	d <- d[!is.na(d$pArtifact), ]
	# in this set the TRUE label indicates real mutation and FALSE indicates artifacts
	# Hence, scores needs to be adjusted so that higher score represents a real mutation.
	# Use -pArtifact rather than (1 - pArtifact) to preserve tiny probabilities.
	d$score <- -d$pArtifact
	# Keep only C>T variants
	if (ct_only){
		# Keep only C>T variants
		d <- ct_filter(d)
	}
	if (!is.null(vcf)){
		d <- restore_snvs(d, vcf)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess microsec results
#' @param d [data.frame] of microsec variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @param msec_filter_col [string] column name for microsec filter
#' @return [data.frame] with score and truth annotation
preprocess_microsec <- function(d, truths=NULL, ct_only=TRUE, msec_filter_col = "msec_filter_1234") {
	d <- d[, c("Sample", "Chr", "Pos", "Ref", "Alt", msec_filter_col)]
	# MicroSEC marks artifacts with a non-null string (e.g. "Artifact
	# suspicious"); blank means retained.  0 is artifact, 1 is true mutation.
	d$score <- ifelse(grepl("Artifact", d[[msec_filter_col]]), 0, 1)
	colnames(d) <- c("sample_name", "chrom", "pos", "ref", "alt", msec_filter_col, "score")
	if (ct_only){
		# Keep only C>T variants
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess GATK Orientation Bias Mixture Model results
#' @param d [data.frame] of GATK OBMM variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_gatk_obmm <- function(d, truths=NULL, ct_only=TRUE){
	d$score <- d$obmm_prob
	d <- d[!is.na(d$score), ]
	if (ct_only){
		# Keep only C>T variants
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess GATK FilterByOrientationBias results
#' @param d [data.frame] of FBOB variant annotations
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_gatk_fbob <- function(d, truths=NULL, ct_only=TRUE){
	names(d) <- tolower(names(d))
	# FBOB's per-variant OBP behaves as an artifact probability: higher OBP
	# means more orientation-bias evidence. Negate it (as MOBSNVF does with
	# FOBP) so that higher score = more likely a real call.
	if ("obp" %in% names(d)) {
		d$score <- -suppressWarnings(as.numeric(d$obp))
	} else if ("obf" %in% names(d)) {
		d$score <- 1 - suppressWarnings(as.numeric(d$obf))
	} else {
		d$score <- ifelse(grepl("orientation_bias", d$filter, ignore.case=TRUE), 0, 1)
	}
	d <- d[!is.na(d$score), ]
	if (ct_only){
		# Keep only C>T variants
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}


#' Preprocess FFPErase results
#' @param d [data.frame] of FFPErase variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_ffperase <- function(d, truths=NULL, ct_only=TRUE){
	names(d) <- tolower(names(d))
	names(d)[names(d) == "chr"] <- "chrom"
	names(d)[names(d) == "start"] <- "pos"
	# Score is converted from P_artifact to P_mutation
	# Use -artifact probability to preserve tiny values.
	d$score <- -d$artifact_raw_predicts
	d <- d[!is.na(d$score), ]
	if (ct_only){
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}

#' Preprocess FIREVAT results
#' @param d [data.frame] of FIREVAT variant annotation
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_firevat <- function(d, truths=NULL, ct_only=TRUE){
	names(d)[names(d) == "score_firevat"] <- "score"
	if (ct_only){
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}


#' Preprocess FIFA results
#' @param d [data.frame] of FIFA variant annotation (TSV/parquet table)
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param vcf [data.frame] (optional)
#' @param ct_only [logical] keep only C>T variants (default: FALSE)
#' @return [data.frame] with score and truth annotation
preprocess_fifa <- function(d, truths=NULL, vcf=NULL, ct_only=FALSE){
	names(d) <- tolower(names(d))
	# FIFA's `probability` is P(real), so higher already means more likely real.
	d <- d[!is.na(d$probability), ]
	d$score <- d$probability
	if (ct_only){
		d <- ct_filter(d)
	}
	if (!is.null(vcf)){
		d <- restore_snvs(d, vcf)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}


#' Preprocess DeepSomatic results
#' The python wrapper left-joins DeepSomatic scores onto the Mutect2 variant
#' set and fills missing ``p_somatic`` / ``p_somatic_nonref`` / ``qual`` with 0.
#' The model score used for evaluation is ``p_somatic`` (the softmax
#' probability of the somatic class).
#' @param d [data.frame] of DeepSomatic wrapper output
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T / G>A variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_deepsomatic <- function(d, truths=NULL, ct_only=TRUE){
	d$score <- suppressWarnings(as.numeric(d$p_somatic))
	d <- d[!is.na(d$score), ]
	if (ct_only){
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}


#' Preprocess cisCall (cisMuton) results
#'
#' The cisCall wrapper left-joins cisMuton onto the Mutect2 call set and writes
#' one row per Mutect2 variant.  The caller's final call is respected: variants
#' cisCall did not call, or called with a non-PASS FILTER, already carry zero in
#' qual, fpv_phred and fqv_phred columns.  The score used here is the FPV evidence column, i.e.
#' `-10*log10` of the two-sided Fisher p-value from the second filtering stage.
#'
#' @param d [data.frame] of cisCall wrapper output
#' @param truths [data.frame] of ground-truth variants (optional)
#' @param ct_only [logical] keep only C>T / G>A variants (default: TRUE)
#' @return [data.frame] with score and truth annotation
preprocess_ciscall <- function(d, truths=NULL, ct_only=TRUE){
	# fpv_phred is -10 log10(FPV), zero-filled for non-PASS / not called.
	# Convert to a p-like score (-p) so it is higher-is-better like the other
	# models and the zero fill maps to -1 (no evidence).
	d$score <- -anti_phred(suppressWarnings(as.numeric(d$fpv_phred)))
	d$score[is.na(d$score)] <- -1
	if ("cismuton_pass" %in% names(d)) {
		d$score[!as.logical(d$cismuton_pass)] <- -1
	}
	if (ct_only){
		d <- ct_filter(d)
	}
	if (!is.null(truths)){
		d <- add_id(d);
		d <- annotate_truth(d, truths)
	}
	return(d)
}


#' Preprocess SNV Filter Results
#' Routes SNV filter results to the appropriate preprocessing function based on the model name.
#' 
#' @param snvf_res [data.frame] containing SNV filter results.
#' @param model_name [character] specifying the model type. Supported models are:
#'   "mobsnvf", "vafsnvf", "sobdetector", "gatk-obmm", "ffpolish", "ideafix" or "ffperase".
#' @param ground_truth [data.frame] Optional. Ground truth data for validation. Default is NULL.
#' @return [data.frame] Preprocessed SNV filter results in a model-specific format
preprocess_filter <- function(snvf_res, model_name, ground_truth=NULL) {
	if(model_name == "mobsnvf"){
		return(preprocess_mobsnvf(snvf_res, truths=ground_truth))
	}
	if(model_name == "vafsnvf"){
		return(preprocess_vafsnvf(snvf_res, truths=ground_truth))
	}
	if(model_name == "sobdetector"){
		return(preprocess_sobdetector(snvf_res, truths=ground_truth))
	}
	if(model_name == "gatk-obmm"){
		return(preprocess_gatk_obmm(snvf_res, truths=ground_truth))
	}
	if(model_name == "gatk-fbob"){
		return(preprocess_gatk_fbob(snvf_res, truths=ground_truth))
	}
	if(model_name == "ffpolish"){
		return(preprocess_ffpolish(snvf_res, truths=ground_truth))
	}
	if(grepl("ideafix", model_name)){
		return(preprocess_ideafix(snvf_res, truths=ground_truth))
	}
	if(grepl("ffperase", model_name)){
		return(preprocess_ffperase(snvf_res, truths=ground_truth))
	}
	if(grepl("firevat", model_name)){
		return(preprocess_firevat(snvf_res, truths=ground_truth))
	}
	if(model_name == "fifa"){
		return(preprocess_fifa(snvf_res, truths=ground_truth))
	}
	if(model_name == "deepsomatic"){
		return(preprocess_deepsomatic(snvf_res, truths=ground_truth))
	}
	if(model_name == "ciscall"){
		return(preprocess_ciscall(snvf_res, truths=ground_truth))
	}
	if(model_name == "microsec"){
		return(preprocess_microsec(snvf_res, truths=ground_truth))
	}
	stop("Unknown model name provided for preprocessing.")
}


## Function to evaluate an FFPE filter's performance
#' @param d [data.frame] of variant annotation
#' @param model_name [string] containing name to model to be evaluated
#' @param sample_name [string] containing sample name being evaluated
#' @return [list] with components:
#' 	- eval [object] precrec eval object
#'	- auc [data.frame] containing AUROC and AUPRC of each model
#'	- roc [data.frame] containing ROC curve coordinated
#'	- prc [data.frame] containing PRC curve coordinated
evaluate_filter <- function(d, model_name, sample_name) {;
	eval_obj <- with(d, evalmod(scores = score, labels = truth, modnames = model_name));

	# Format AUC table
	eval_auc <- auc(eval_obj)
	eval_auc$dsids <- NULL
	eval_auc <- reshape(eval_auc, idvar = "modnames", timevar = "curvetypes", direction = "wide")
	colnames(eval_auc) <- c("model", "auroc", "auprc")
	eval_auc$sample_name <- sample_name
	eval_auc <- eval_auc[, c("sample_name", "model", "auroc", "auprc")]

	# Collect ROC PRC coordinates
	## Columns -> (x, y, modname, type):
	## x and y are coordinates for making ROC and PRC plots,
	## plot type values are ROC or PRC
	roc_prc <- as.data.frame(eval_obj)
	roc_prc$sample_name <- sample_name
	colnames(roc_prc)[colnames(roc_prc) == "modname"] <- "model"
	roc_prc <- roc_prc[, c("sample_name", "model", "type", "x", "y")]
	# Stratify ROC PRC
	roc <- roc_prc[roc_prc$type == "ROC", ]
	prc <- roc_prc[roc_prc$type == "PRC", ]

	list(
		eval = eval_obj,
		auc = eval_auc,
		roc = roc,
		prc = prc
	)
}

#' Function to write results for a processed sample
#' @param score_truth_d [data.frame] variant with model's score and ground truth annotation
#' @param eval_res_list [list] returned by function: evaluate_filter()
#' @param outdir_root [string] root output directory for evaluation
#' @param sample_name [string] sample name for the processed sample
#' @param model_name [string] name of ffpe snv filter being evaluated
write_sample_eval <- function(score_truth_d, eval_res_list, outdir_root, sample_name, model_name){
	
	# Saving the variant set with scores and ground truth labels for each sample
	out_dir <- file.path(outdir_root, "model-scores_truths", sample_name)
	dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
	write_scores_truth(
		score_truth_d,
		file.path(out_dir, scores_truth_filename(sample_name, model_name))
	)
	
	if (!is.null(eval_res_list)){
		# Create output directory for roc prc and auc evaluation
		out_dir <- file.path(outdir_root, "roc-prc-auc/precrec", sample_name)
		dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

		qwrite(eval_res_list$eval, file.path(out_dir, sprintf("%s_%s_precrec_eval.rds", sample_name, model_name)))
		qwrite(eval_res_list$auc, file.path(out_dir, sprintf("%s_%s_auc_table.tsv", sample_name, model_name)))
		write_coordinates(eval_res_list$roc, file.path(out_dir, sprintf("%s_%s_roc_coordinates.parquet", sample_name, model_name)))
		write_coordinates(eval_res_list$prc, file.path(out_dir, sprintf("%s_%s_prc_coordinates.parquet", sample_name, model_name)))
	}
}

#' Function to write results for overall evaluation
#' @param score_truth_d [data.frame] variant with model's score and ground truth annotation
#' @param result_obj [list] returned by function: evaluate_filter()
#' @param outdir_root [string] root output directory for evaluation
#' @param sample_name [string] sample name for the processed sample
#' @param model_name [string] name of ffpe snv filter being evaluated
write_overall_eval <- function(score_truth_d, result_obj, outdir_root, sample_name, model_name){

	score_truth_outdir <- file.path(outdir_root, "model-scores_truths")
	eval_outdir <- file.path(outdir_root, "roc-prc-auc", "precrec")	
	
	dir.create(score_truth_outdir, recursive = TRUE, showWarnings = FALSE)
	write_scores_truth(
		score_truth_d,
		file.path(score_truth_outdir, scores_truth_filename(sample_name, model_name))
	)
	
	dir.create(eval_outdir, recursive = TRUE, showWarnings = FALSE)
	qwrite(result_obj$eval, file.path(eval_outdir, sprintf("%s_%s_precrec_eval.rds", sample_name, model_name)))
	qwrite(result_obj$auc, file.path(eval_outdir, sprintf("%s_%s_auc_table.tsv", sample_name, model_name)))
	write_coordinates(result_obj$roc, file.path(eval_outdir, sprintf("%s_%s_roc_coordinates.parquet", sample_name, model_name)))
	write_coordinates(result_obj$prc, file.path(eval_outdir, sprintf("%s_%s_prc_coordinates.parquet", sample_name, model_name)))
}


#' Higher-order wrapper function to process a single FFPE sample with a given filter
#' All functions are passed in as arguments to make this a reusable higher-order function.
#'
#' @param read_f [function] function(sample_name, filter_name, snvf_dir) -> data.frame
#'                      Reads the filter-specific variant output for a sample
#'
#' @param truth_f [function] function(gt_annot_d, tissue, gt_vcf_dir) -> data.frame
#'                      Constructs the ground-truth variant set for the FFPE sample.
#'
#' @param preprocess_f [function] function(d, truths) -> data.frame
#'                      constructs the ground truth variants for the FFPE sample
#'
#' @param evaluate_f [function] function(d, filter_name) -> list
#'                      evaluates the preprocessed variants (e.g. computes ROC/PRC/AUC)
#'
#' @param sample_name [character] Unique identifier for the FFPE sample (used by read_f and for naming)
#' @param tissue [character] Tissue type string used by truth_f to select matching frozen samples
#' @param filter_name [character] Name of the filter (used to build file paths or as model name in evaluate_f)
#' @param gt_annot_d [data.frame] Annotation table used by truth_f to select matched samples (e.g. frozen_tumoral)
#' @param snvf_dir [character] Root directory containing filter outputs (passed to read_f)
#' @param gt_vcf_dir [character] Root directory containing ground-truth VCFs (passed to truth_f)
#'
#' @return [list] with components:
#'  - d [data.frame] The preprocessed variant table annotated with "score", "id", and "truth" columns.
#'  - res [list] Evaluation result object returned by evaluate_f (e.g. contains eval, auc, roc, prc).
#'  - gt [data.frame] Ground-truth variants constructed by truth_f for this sample.
process_sample <- function(read_f, truth_f, preprocess_f, evaluate_f, sample_name, tissue, filter_name, gt_annot_d, snvf_dir, gt_vcf_dir) {
	d <- read_f(sample_name, filter_name, snvf_dir);
	gt <- truth_f(gt_annot_d, tissue, gt_vcf_dir)
	d <- preprocess_f(d, gt);
	res <- evaluate_f(d, filter_name, sample_name);
	
	list(
		d = d,
		res = res
	)
}


#' Calculate True/False Positives/Negatives from prediction and ground truth
#' @param df [data.frame] with models prediction and ground truth columns
#' @param pred_col [string] prediction column name
#' @param truth_col [string] truth column name
#' @return [list] with numeric FP, TP, FN, and TN
calc_confusion_matrix <- function(df, pred_col = "pred", truth_col = "truth") {
	TP <- nrow(df[df[[pred_col]] & df[[truth_col]], ])
	FP <- nrow(df[df[[pred_col]] & !df[[truth_col]], ])
	FN <- nrow(df[!df[[pred_col]] & df[[truth_col]], ])
	TN <- nrow(df[!df[[pred_col]] & !df[[truth_col]], ])
	
	list(
		TP = TP,
		FP = FP,
		FN = FN,
		TN = TN
	)
}


#' Calculate evaluation metrics based on confusion matrix
#' @param df [data.frame] with models prediction and ground truth columns
#' @param pred_col [string] prediction column name
#' @param truth_col [string] truth column name
#' @return [list] with sensitivity, specificity, precision, and recall
calc_eval_metrics <- function(df, pred_col = "pred", truth_col = "truth") {

	confusion_matrix <- calc_confusion_matrix(df, pred_col, truth_col)

	precision <- confusion_matrix$TP / (confusion_matrix$TP + confusion_matrix$FP)
	recall <- confusion_matrix$TP / (confusion_matrix$TP + confusion_matrix$FN)
	sensitivity <- recall  # sensitivity is same as recall
	specificity <- confusion_matrix$TN / (confusion_matrix$TN + confusion_matrix$FP)
	
	list(
		precision = precision,
		recall = recall,
		sensitivity = sensitivity,
		specificity = specificity
	)
}


