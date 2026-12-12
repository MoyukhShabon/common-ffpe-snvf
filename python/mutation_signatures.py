"""mutation_signatures.py

This module provides functions for processing variant call files (VCF/SNV),
extracting mutation contexts, and generating mutation signature matrices (e.g., 96-channel).

It utilizes Polars for high-performance data wrangling and Pysam for 
efficient FASTA querying. Thread-local storage is used to handle Pysam's 
non-thread-safe C-backend during parallel Polars execution.

Dependencies:
	- polars
	- pysam
	- numpy
	- seaborn
	- matplotlib

Author: Moyukh Shabon Khan
"""

import os
os.environ["POLARS_MAX_THREADS"] = "1"

import math
from typing import Optional

import matplotlib.pyplot as plt
import numpy as np
import polars as pl
import pysam
import threading
import seaborn as sns
from matplotlib.axes import Axes
from matplotlib.ticker import MaxNLocator
from matplotlib.figure import Figure

# local dependency
from common import snv_filter


# One pysam handle per worker thread, reused across all batches/samples/datasets.
# Reuse is safe because each thread owns its own handle (no shared C pointer),
# this isolation is required for pysam's non-thread-safe backend.
_fasta_local = threading.local()

def _get_fasta(fasta_path: str) -> pysam.FastaFile:
	"""Return a thread-local FastaFile handle, opening it once per thread.

	If the path changes within a thread (unusual), the old handle is closed
	and replaced.
	"""
	handle = getattr(_fasta_local, "handle", None)
	cached_path = getattr(_fasta_local, "path", None)

	if handle is None or cached_path != fasta_path:
		if handle is not None:
			handle.close()
		handle = pysam.FastaFile(fasta_path)
		_fasta_local.handle = handle
		_fasta_local.path = fasta_path

	return handle


def close_thread_fasta() -> None:
	"""Close the calling thread's cached FASTA handle, if any."""
	handle = getattr(_fasta_local, "handle", None)
	if handle is not None:
		handle.close()
		_fasta_local.handle = None
		_fasta_local.path = None


def extract_trinucleotide_context(
	struct_series: pl.Series,
	fasta_path: str,
	allow_failures: bool = False,
) -> pl.Series:
	"""
	Extracts the trinucleotide context (5' base, ref, 3' base) for each variant.

	Optimized batch processing for trinucleotide context extraction. The FASTA
	handle is cached per thread (see ``_get_fasta``) so that Polars' parallel
	``map_batches`` execution does not repeatedly open/close htslib handles,
	which previously caused gradual slowdown and file descriptor churn across many calls.

	Args:
		struct_series (pl.Series): A struct Series with fields 'chrom', 'pos', 'ref'.
		fasta_path (str): Path to the reference genome FASTA file.
		allow_failures (bool): If True, variants that cannot be resolved (out of
			bounds, missing contig, or reference-base mismatch) fall back to the
			placeholder "N{ref}N". If False (default), any such case raises a
			ValueError instead of being silently masked.

	Returns:
		pl.Series: Trinucleotide contexts (e.g. "ACG"). On failure, returns
			"N{ref}N" only when ``allow_failures=True``.

	Raises:
		ValueError: If a variant's context cannot be resolved and
			``allow_failures=False``.
	"""
	chroms = struct_series.struct.field("chrom").to_list()
	poss = struct_series.struct.field("pos").to_list()
	refs = struct_series.struct.field("ref").to_list()

	genome = _get_fasta(fasta_path)
	results = []

	for chrom, pos, ref in zip(chroms, poss, refs):
		try:
			chrom_len = genome.get_reference_length(chrom)

			# VCF pos is 1-based; pysam.fetch is 0-based, half-open [start, end).
			# Need pos-1 and pos+1 to exist, so require 1 < pos < chrom_len.
			if pos <= 1 or pos >= chrom_len:
				raise ValueError(
					f"Variant at {chrom}:{pos} is too close to the contig edge "
					f"to extract a trinucleotide context (contig length {chrom_len})"
				)

			seq = genome.fetch(chrom, pos - 2, pos + 1)

			# Sanity check: middle base must match the reported reference allele.
			if seq[1].upper() != ref.upper():
				raise ValueError(
					f"Middle base '{seq[1].upper()}' at {chrom}:{pos} does not match "
					f"reported reference base '{ref.upper()}'"
				)

			results.append(seq.upper())

		except (ValueError, KeyError, IndexError) as exc:
			if not allow_failures:
				raise ValueError(
					f"Failed to extract trinucleotide context for variant "
					f"{chrom}:{pos} {ref}: {exc}"
				) from exc
			results.append(f"N{ref}N")

	return pl.Series(results)


## Legacy
def canonicalize_mutation(mutation: str) -> str:
	"""
	Maps a mutation to its pyrimidine-centric canonical form (e.g., G>T becomes C>A).

	Args:
		mutation (str): The raw mutation string (e.g., "G>T").

	Returns:
		str: The canonical mutation string.
	"""
	complement_to_canonical = {
		"G>T": "C>A",
		"G>C": "C>G",
		"G>A": "C>T",
		"A>T": "T>A",
		"A>G": "T>C",
		"A>C": "T>G"
	}
	return complement_to_canonical.get(mutation, mutation)

## Legacy
def reverse_complement_seq(seq: str) -> str:
	"""
	Generates the reverse complement of a DNA sequence.

	Args:
		seq (str): Input DNA sequence.

	Returns:
		str: Reverse complemented sequence.
	"""
	complement = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
	return "".join(complement.get(base, base) for base in reversed(seq))

## Legacy
def canonicalize_context(context: str) -> str:
	"""
	Converts a trinucleotide context to the canonical pyrimidine reference.

	If the central base is a purine (A or G), the entire trinucleotide
	is reverse complemented.

	Args:
		context (str): The trinucleotide context (e.g., "ATG").

	Returns:
		str: The canonical context.

	Raises:
		TypeError: If input is not a string.
		ValueError: If length is less than 3 or even.
	"""
	if not isinstance(context, str):
		raise TypeError("Input context must be a string")
	if len(context) < 3:
		raise ValueError("Input context string length must be at least 3")
	if len(context) % 2 == 0:
		raise ValueError("Input context string length must be odd to have a middle base")

	mid_idx = len(context) // 2
	ref_base = context[mid_idx]

	# If the reference base is Purine (G or A), we must Reverse Complement the WHOLE context
	# to match the Pyrimidine (C or T) mutation conversion.
	if ref_base in ["G", "A"]:
		return reverse_complement_seq(context)

	return context


# Pyrimidine-centric collapse for the six purine-ref mutation types.
_MUTATION_CANONICAL_MAP = {
	"G>T": "C>A",
	"G>C": "C>G",
	"G>A": "C>T",
	"A>T": "T>A",
	"A>G": "T>C",
	"A>C": "T>G",
}

# Single-base complement (N preserved).
_BASE_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}


def _reverse_complement_trinuc_expr(col: str) -> pl.Expr:
	"""Polars expression: reverse-complement a length-3 context column."""
	b0 = pl.col(col).str.slice(0, 1).replace(_BASE_COMPLEMENT)
	b1 = pl.col(col).str.slice(1, 1).replace(_BASE_COMPLEMENT)
	b2 = pl.col(col).str.slice(2, 1).replace(_BASE_COMPLEMENT)
	# Reverse order: complement(base3) + complement(base2) + complement(base1)
	return pl.concat_str([b2, b1, b0])


def annotate_variant_context(
	snv: pl.DataFrame,
	ref_fasta_path: str,
	sample_name: Optional[str] = None,
	c96: bool = True
) -> pl.DataFrame:
	"""
	Annotates a SNV DataFrame with mutation types and trinucleotide contexts.

	When ``c96=True``, mutations and contexts are collapsed to the pyrimidine-
	centric 96-channel canonical form using vectorized Polars expressions
	(no per-row Python UDFs). Assumes length-3 trinucleotide contexts.

	Args:
		snv (pl.DataFrame): Input DataFrame containing variants.
		ref_fasta_path (str): Path to the reference genome FASTA.
		sample_name (Optional[str]): If provided, adds a 'sample_name' column.
		c96 (bool): If True, converts mutations/contexts to 96-channel canonical format.

	Returns:
		pl.DataFrame: The annotated DataFrame.
	"""
	snv = snv.pipe(snv_filter)

	if sample_name:
		snv = snv.with_columns(pl.lit(sample_name).alias("sample_name"))

	# Mutation type, e.g. "C>T".
	snv = snv.with_columns(
		pl.concat_str([pl.col("ref"), pl.lit(">"), pl.col("alt")]).alias("mutation_type")
	)

	# Trinucleotide context via batched pysam lookup (thread-local handle).
	snv = snv.with_columns(
		pl.struct(["chrom", "pos", "ref"])
		.map_batches(
			lambda batch: extract_trinucleotide_context(batch, ref_fasta_path),
			return_dtype=pl.String,
		)
		.alias("trinucleotide")
	)

	if c96:
		# Middle base of the trinucleotide; purine -> reverse-complement the context.
		mid_base = pl.col("trinucleotide").str.slice(1, 1)
		is_purine = mid_base.is_in(["G", "A"])

		snv = snv.with_columns([
			# replace() leaves non-matching (already-pyrimidine) mutations unchanged.
			pl.col("mutation_type").replace(_MUTATION_CANONICAL_MAP).alias("mutation_type"),

			pl.when(is_purine)
			.then(_reverse_complement_trinuc_expr("trinucleotide"))
			.otherwise(pl.col("trinucleotide"))
			.alias("trinucleotide"),
		])

	return snv

def _build_channel_template() -> pl.DataFrame:
	"""The fixed 96-channel (mutation_type, trinucleotide) template."""
	mutation_types = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
	bases = ["A", "C", "G", "T"]
	channels = [
		(mut, f"{left}{mut[0]}{right}")
		for mut in mutation_types
		for left in bases
		for right in bases
	]
	return pl.DataFrame(channels, schema=["mutation_type", "trinucleotide"], orient="row")


# Constructed once at module load.
_CHANNELS_96 = _build_channel_template()


def build_mutation_count_matrix(
	snv_96c: pl.DataFrame,
	sample_name_col: str = "sample_name"
) -> pl.DataFrame:
	"""
	Aggregates annotated variants into a 96-channel count matrix.

	Uses the module-level ``_CHANNELS_96`` template to guarantee all 96 channels
	are present (missing channels filled with 0).

	Args:
		snv_96c (pl.DataFrame): DataFrame output from `annotate_variant_context`.
		sample_name_col (str): Name of the sample-name column, if present.

	Returns:
		pl.DataFrame: 96-row matrix keyed on (mutation_type, trinucleotide) with a
			'count' column, or one count column per sample if multiple samples exist.
	"""
	index_cols = ["mutation_type", "trinucleotide"]

	if sample_name_col in snv_96c.columns:
		mut_matrix_96c = (
			snv_96c
			.group_by([*index_cols, sample_name_col])
			.len()
			.pivot(values="len", index=index_cols, on=sample_name_col)
			.fill_null(0)
		)
		sample_cols = sorted(c for c in mut_matrix_96c.columns if c not in index_cols)
		mut_matrix_96c = mut_matrix_96c.select(index_cols + sample_cols)
	else:
		mut_matrix_96c = (
			snv_96c
			.group_by(index_cols)
			.len()
			.rename({"len": "count"})
		)

	# Left-join onto the full template so every channel exists and ordering is fixed.
	return (
		_CHANNELS_96
		.join(mut_matrix_96c, on=index_cols, how="left")
		.fill_null(0)
		.sort(index_cols)
	)


def plot_sbs96_signature(
	sig: np.ndarray, 
	label: str = "", 
	name: str = "", 
	file: Optional[str] = None, 
	norm: bool = False,
	width: int = 10, 
	height: int = 2, 
	bar_width: float = 1, 
	xticks_label: bool = False, 
	grid: float = 0.2, 
	base_fontsize: int = 10,
	ylim: Optional[float] = None, 
	ax: Optional[Axes] = None
) -> None:
	"""
	Plots a standard 96-channel Single Base Substitution (SBS) signature.
	"""
	
	# Font Configuration ---
	fonts = {
		"xtick": base_fontsize * 0.7,      # Trinucleotide labels (very small)
		"ytick": base_fontsize * 1.2,      # Y-axis numbers
		"title": base_fontsize * 1.2,      # Inner plot annotation
		"stats": base_fontsize * 1.5,      # "Total Count" text
		"strip": base_fontsize * 1.8,      # Top colored strip labels (C>A, etc)
		"axis_label": base_fontsize * 2.0, # Y-axis label ("Frequency")
		"side_label": base_fontsize * 2.2  # side-label ("Frequency")
	}

	channel = 96
	col_set = ['deepskyblue', 'black', 'red', 'lightgrey', 'yellowgreen', 'pink']
	col_list = []
	for i in range(len(col_set)):
		col_list += [col_set[i]] * 16

	# Determine if standalone or subplot
	if ax is None:
		is_standalone = True
		if file:
			fig = Figure(figsize=(width, height))
			ax = fig.subplots()
		else:
			# Interactive display: must go through pyplot so plt.show() works.
			fig = plt.figure(figsize=(width, height))
			ax = fig.gca()
	else:
		is_standalone = False
		fig = None

	# Set theme and specific rcParams for this plot
	sns.set_theme(style="whitegrid", color_codes=True,
				  rc={"grid.linewidth": grid, 'grid.color': '.7', 'ytick.major.size': 2,
					  'axes.edgecolor': '.3', 'axes.linewidth': 1.35})

	channel6 = ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G']
	bases = "ACGT"
	muts = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
	channel96 = []
	for m in muts:
		ref = m[0]
		for b1 in bases:
			for b2 in bases:
				channel96.append(f"{b1}{ref}{b2}")

	# --- Plotting Logic ---

	# Plot Normalized Version
	if norm:
		normed_sig = sig / np.sum(sig)
		ax.bar(range(channel), normed_sig, width=bar_width, color=col_list)
		ax.set_xticks(range(channel))
		
		if xticks_label:
			ax.set_xticklabels(channel96, rotation=90, ha="center", va="center", 
							   fontsize=fonts["xtick"])
		else:
			ax.set_xticks([])
			ax.set_xticklabels([])

		ax.set_ylim(0, np.max(normed_sig) * 1.15)
		ax.annotate(name, (90 - len(name), np.max(normed_sig) * 0.95), fontsize=fonts["title"])
		ax.set_ylabel("Frequency", fontsize=fonts["axis_label"])

	# Plot Count Version
	else:
		ax.yaxis.set_major_locator(MaxNLocator(integer=True))
		ax.bar(range(channel), sig, width=bar_width, color=col_list)

		if xticks_label:
			ax.set_xticks(range(channel))
			ax.set_xticklabels(channel96, rotation=90, ha="center", va="center", 
							   fontsize=fonts["xtick"])
		else:
			ax.set_xticks([])
			ax.set_xticklabels([])

		if ylim is not None:
			ax.set_ylim(0, math.ceil(ylim * 1.15))
		else:
			ax.set_ylim(0, math.ceil(np.max(sig) * 1.15))

		if np.round(np.sum(sig)) != 1:
			stats_text = f"Total Count : {np.sum(sig):,}\nC>T Count : {np.sum(sig[32:48]):,}"
			ax.annotate(
				stats_text,
				xy=(0.02, 0.95),
				xycoords='axes fraction',
				fontsize=fonts["stats"],
				verticalalignment='top'
			)
		
		ax.set_ylabel("Number of\nSBSs", fontsize=fonts["axis_label"])
		ax.annotate(name, (90 - len(name), np.max(sig) * 0.95), fontsize=fonts["title"])

	ax.tick_params(axis='y', labelsize=fonts["ytick"])

	# --- Annotations (Top Strips) ---
	text_col = ["w", "w", "w", "black", "black", "black"]
	for i in range(6):
		left, width_rect = 0 + 1 / 6 * i + 0.001, 1 / 6 - 0.002
		bottom, height_rect = 1.003, 0.15
		right = left + width_rect
		top = bottom + height_rect

		p = plt.Rectangle((left, bottom), width_rect, height_rect, fill=True, color=col_set[i])
		p.set_transform(ax.transAxes)
		p.set_clip_on(False)
		ax.add_patch(p)
		
		# Using fonts["strip"] here
		ax.text(0.5 * (left + right), 0.5 * (bottom + top), channel6[i],
				color=text_col[i], weight='bold', fontsize=fonts["strip"],
				horizontalalignment='center', verticalalignment='center',
				transform=ax.transAxes)

	# --- Side Label ---
	if label != "":
		left, width_rect = 1.003, 0.05
		bottom, height_rect = 0, 1
		right = left + width_rect
		top = bottom + height_rect

		p = plt.Rectangle((left, bottom), width_rect, height_rect, fill=True, color="silver", alpha=0.3)
		p.set_transform(ax.transAxes)
		p.set_clip_on(False)
		ax.add_patch(p)
		
		# Using fonts["axis_label"] here
		ax.text(0.505 * (left + right), 0.5 * (bottom + top), label, color="black", 
				fontsize=fonts["axis_label"],
				horizontalalignment='center', verticalalignment='center',
				transform=ax.transAxes, rotation=90)

	ax.margins(x=0.002, y=0.002)

	if is_standalone:
		if file:
			fig.tight_layout()
			fig.savefig(file, bbox_inches="tight", dpi=300)
		else:
			fig.tight_layout()
			plt.show()
