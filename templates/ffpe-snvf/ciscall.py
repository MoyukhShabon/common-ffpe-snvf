#!/usr/bin/env python3
"""Run cisCall (cisMuton) and turn its calls into an FFPE-filter score table.

This is the cisCall analogue of the shell templates in
``common-ffpe-snvf/templates/ffpe-snvf``.  It runs the patched cisCall build
(``ciscall_patched``), which accepts BAM input for ``MUTON``, and reduces the
cisMuton VCF to one row per Mutect2 variant.

Pipeline
--------
1. Read the Mutect2 variant set (the FFPE SNVF call set), splitting
   multi-allelic ALTs.
2. Prepare a cisCall reference cache: a symlink to the genome (so cisCall does
   not copy 3 GB), a contig-filtered copy of the target BED, and placeholder
   RefGene/fusion BED files (both are mandatory arguments but are not used by
   ``MUTON``).
3. Symlink the tumour and normal BAMs under unique basenames (cisCall derives
   sample names from the basename and rejects collisions) and run
   ``ciscall run --analysis-mode MUTON:WGENOME`` from BAM.
4. Parse ``muton_wgenome.vcf`` and left-join it onto Mutect2.  Two copies of
   the four scores are written:

   * ``qual, vor, vor_inf, fpv_phred, fqv_phred`` - the caller's final
     call: ``0`` when cisCall did not call the variant or called it
     non-PASS.
   * ``raw_qual, raw_vor, raw_vor_inf`` - what cisCall reported regardless
     of FILTER (empty when not called); ``raw_fpv`` / ``raw_fqv`` hold the
     unmodified p- and q-values.

Scores
------
* ``qual``  - cisCall ``QUAL`` = ``-log10(p)`` of the one-sided Fisher test
              (tumour alt fraction > normal), capped at 100.
* ``vor``   - variant odds ratio from the second, two-sided Fisher test.
              ``inf`` is written as an empty cell plus ``vor_inf = true``.
* ``fpv_phred`` - ``-10 log10`` of that two-sided Fisher p-value (0 when
              not called or non-PASS).
* ``fqv_phred`` - ``-10 log10`` of its Benjamini-Hochberg q-value.
* ``raw_fpv`` / ``raw_fqv`` - the raw p-value and q-value from the VCF
              INFO field (empty when not called).
* ``af``    - tumour allele fraction (INFO ``AF``).

Outputs (in ``--outdir``)
-------------------------
``<sample>.ciscall.tsv``
    ``chrom, pos, ref, alt, mutect_filter, variant_type, cismuton_called,
    cismuton_pass, filter, qual, vor, vor_inf, fpv_phred, fqv_phred,
    raw_qual, raw_vor, raw_vor_inf, raw_fpv, raw_fqv, af, dp``
``<sample>.ciscall.stats.json`` (default) or ``.stats.tsv``
    Raw cisMuton VCF counts and join/fill counts.
``<sample>.ciscall.vcf``
    The cisMuton VCF.
``<sample>.ciscall.runtime.tsv``
    Same runtime schema as the other filter templates.
``logs/``
    cisCall stage logs (kept).
``intermediate/``
    Symlinked BAMs, cisCall work directory and reference cache.  Deleted after
    the final table is written unless ``--keep-intermediate``.

Notes
-----
* cisCall supports **one** background sample; pass exactly one
  ``--normal-bam``.  There is no tumour-only mode.
* ``--ref-cache-dir`` should be a shared directory when running many samples:
  it holds the prepared reference and the filtered BED, and is reused.
* ``--drop-nonstandard-contigs`` (default) removes alt/decoy contigs from the
  target BED.  cisCall maps every non-standard contig to the same internal
  chromosome number, so alt contigs collide and crash the depth QC.
* ``--reuse-vcf`` rebuilds the table from an existing
  ``<outdir>/<sample>.ciscall.vcf`` without re-running cisCall.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import polars as pl

# Shared helpers from common-ffpe-snvf/python.
_COMMON = Path(__file__).resolve().parents[2] / "python"
if str(_COMMON) not in sys.path:
    sys.path.insert(0, str(_COMMON))

from common import natural_sort_variants, read_variants  # noqa: E402

KEYS = ["chrom", "pos", "ref", "alt"]

STANDARD_CONTIG = re.compile(r"^chr([0-9]+|X|Y|M)$")
MODE_SUFFIX = "wgenome"

# A minimal but format-valid RefGene row (16 columns).  MUTON never reads it;
# cisCall only validates the format.
PLACEHOLDER_REFGENE = (
    "0\tNM_000001\tchr1\t+\t100\t200\t100\t200\t1\t99,\t200,\t0"
    "\tGENE\tcmpl\tcmpl\t0,\n"
)
PLACEHOLDER_FUSION = "chr1\t100\t200\n"

SCORE_COLS = ("qual", "vor", "fpv", "fqv")


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def _format_duration(seconds: int) -> str:
    h, rem = divmod(seconds, 3600)
    m, s = divmod(rem, 60)
    return f"{h}h{m:02d}m{s:02d}s"


def _resolve(path: str | Path, what: str) -> Path:
    p = Path(path).expanduser().resolve()
    if not p.exists():
        raise FileNotFoundError(f"{what} not found: {path}")
    return p


def _check_bam(path: Path, what: str) -> Path:
    for candidate in (
        Path(str(path) + ".bai"),
        Path(str(path) + ".bam.bai"),
        path.with_suffix(".bai"),
    ):
        if candidate.exists():
            return candidate
    raise FileNotFoundError(
        f"{what} index not found: expected {path}.bai or {path}.bam.bai"
    )


def _write_runtime(outdir: Path, sample: str, start: int, end: int) -> None:
    duration = int(end - start)
    path = outdir / f"{sample}.ciscall.runtime.tsv"
    with open(path, "w") as f:
        f.write(
            "sample_name\tstart_time_utc\tend_time_utc\t"
            "duration_seconds\tduration_human\n"
        )
        f.write(
            f"{sample}"
            f"\t{datetime.fromtimestamp(start, timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}"
            f"\t{datetime.fromtimestamp(end, timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}"
            f"\t{duration}\t{_format_duration(duration)}\n"
        )
    print(f"Runtime: {_format_duration(duration)} ({duration}s)")
    print(f"Wrote: {path}")


def _symlink_bam(src: Path, dst: Path, bai: Path) -> None:
    """Point ``dst`` at ``src`` and make ``<dst>.bai`` resolve."""
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    dst.symlink_to(src)
    dst_bai = Path(str(dst) + ".bai")
    if dst_bai.exists() or dst_bai.is_symlink():
        dst_bai.unlink()
    dst_bai.symlink_to(bai)


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def _prepare_target_bed(src: Path, cache: Path, drop_nonstandard: bool) -> Path:
    """Copy the target BED into the cache, optionally dropping alt contigs.

    The file keeps its basename because cisCall uses it as the panel name.
    """
    dst = cache / src.name
    if dst.exists():
        return dst
    n_total = 0
    n_kept = 0
    with _open_text(src) as fi, open(dst, "w") as fo:
        for line in fi:
            if not line.strip():
                continue
            n_total += 1
            if drop_nonstandard and not STANDARD_CONTIG.match(line.split("\t", 1)[0]):
                continue
            n_kept += 1
            fo.write(line if line.endswith("\n") else line + "\n")
    print(
        f"Target BED: {n_kept:,}/{n_total:,} intervals kept"
        f" (dropped {n_total - n_kept:,} non-standard contigs)"
        if drop_nonstandard
        else f"Target BED: {n_kept:,} intervals"
    )
    return dst


def _prepare_snp_vcf(src: Path, cache: Path) -> Path:
    """cisCall splits ALT on '/', so normalise comma-separated ALT alleles."""
    dst = cache / f"{src.name}.normalised.vcf.gz"
    if dst.exists():
        return dst
    needs_fix = False
    with _open_text(src) as fi:
        for line in fi:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) > 4 and "," in parts[4]:
                needs_fix = True
                break
    if not needs_fix:
        return src
    print(f"Normalising multi-allelic ALT in SNP VCF -> {dst.name}")
    with _open_text(src) as fi, gzip.open(dst, "wt") as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 4:
                parts[4] = parts[4].replace(",", "/")
            fo.write("\t".join(parts) + "\n")
    return dst


def _prepare_placeholders(cache: Path, refgene: Path | None, fusion: Path | None):
    if refgene is None:
        refgene = cache / "refGene.placeholder.txt"
        if not refgene.exists():
            refgene.write_text(PLACEHOLDER_REFGENE)
    if fusion is None:
        fusion = cache / "fusion.placeholder.bed"
        if not fusion.exists():
            fusion.write_text(PLACEHOLDER_FUSION)
    return refgene, fusion


def _link_genome(reference: Path, cache: Path) -> Path:
    """Pre-create the reference file as a symlink so cisCall skips the copy."""
    dst = cache / reference.name
    if not dst.exists():
        dst.symlink_to(reference)
    return dst


# --------------------------------------------------------------------------- #
# cisCall execution
# --------------------------------------------------------------------------- #
def run_ciscall(
    executable: str,
    workdir: Path,
    cache: Path,
    fg_bam: Path,
    bg_bam: Path,
    target_bed: Path,
    fusion_bed: Path,
    reference: Path,
    refgene: Path,
    snp_vcf: Path,
    specimen: str,
    target_enrich: str,
    threads: int,
    max_memory_gb: int,
    random_seed: int,
) -> Path:
    cmd = [
        executable, "run",
        "--analysis-mode", f"MUTON:{MODE_SUFFIX.upper()}",
        "--work-dir", str(workdir),
        "--fg-sam", str(fg_bam),
        "--bg-sam", str(bg_bam),
        "--target-bed", str(target_bed),
        "--fusion-bed", str(fusion_bed),
        "--genome-fa", str(reference),
        "--custom-ref-dir", str(cache),
        "--refgene-txt", str(refgene),
        "--snp-vcf", str(snp_vcf),
        "--specimen", specimen,
        "--target-enrich", target_enrich,
        "--random-seed", str(random_seed),
        "--threads", str(threads),
        "--max-memory-gb", str(max_memory_gb),
    ]
    print("\ncisCall command:\n  " + "\n  ".join(cmd), flush=True)
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"ciscall failed with exit status {proc.returncode}")

    fg_name = fg_bam.name[: -len(".bam")] if fg_bam.name.endswith(".bam") else fg_bam.stem
    vcf = workdir / "output" / fg_name / "Muton" / f"muton_{MODE_SUFFIX}.vcf"
    if not vcf.exists():
        raise RuntimeError(f"cisCall did not produce {vcf}")
    return vcf


# --------------------------------------------------------------------------- #
# VCF parsing
# --------------------------------------------------------------------------- #
def _parse_info(expr: pl.Expr, key: str) -> pl.Expr:
    return expr.str.extract(rf"(?:^|;){key}=([^;]+)")


def parse_cismuton_vcf(path: Path) -> tuple[pl.DataFrame, dict]:
    """Parse a cisMuton VCF into one row per ALT with numeric scores."""
    df = pl.read_csv(
        path,
        separator="\t",
        comment_prefix="##",
        has_header=True,
        infer_schema_length=0,
        null_values=["."],
        schema_overrides={"POS": pl.Int64, "QUAL": pl.Float64},
    ).rename({"#CHROM": "chrom", "POS": "pos", "REF": "ref", "ALT": "alt",
              "FILTER": "filter"})
    info = pl.col("INFO")
    df = df.with_columns(
        pl.col("filter").cast(pl.Utf8).fill_null("."),
        pl.col("QUAL").cast(pl.Float64, strict=False).alias("qual_raw"),
        _parse_info(info, "VOR").alias("vor_raw"),
        _parse_info(info, "FPV").alias("fpv_raw"),
        _parse_info(info, "FQV").alias("fqv_raw"),
        _parse_info(info, "AF").cast(pl.Float64, strict=False).alias("af"),
        _parse_info(info, "DP").cast(pl.Int64, strict=False).alias("dp"),
    )

    n_records = len(df)
    multi = df.filter(pl.col("alt").str.contains(","))
    df = df.filter(~pl.col("alt").str.contains(","))

    df = df.with_columns(
        pl.col("qual_raw").clip(0.0, 100.0).alias("qual"),
        pl.col("vor_raw").cast(pl.Float64, strict=False).alias("_vor"),
        pl.col("vor_raw").str.to_lowercase().eq("inf").alias("vor_inf"),
        pl.when(pl.col("fpv_raw").cast(pl.Float64, strict=False) > 0)
        .then(-pl.col("fpv_raw").cast(pl.Float64, strict=False).log10())
        .otherwise(None)
        .alias("_fpv"),
        pl.when(pl.col("fqv_raw").cast(pl.Float64, strict=False) > 0)
        .then(-pl.col("fqv_raw").cast(pl.Float64, strict=False).log10())
        .otherwise(None)
        .alias("_fqv"),
    ).with_columns(
        # Phred-scaled second-stage p/q: -10 log10(p).  Values are kept as
        # raw p/q in raw_fpv / raw_fqv.
        (10.0 * pl.col("_fpv")).clip(0.0, 1000.0).alias("fpv_phred"),
        (10.0 * pl.col("_fqv")).clip(0.0, 1000.0).alias("fqv_phred"),
        pl.col("fpv_raw").cast(pl.Float64, strict=False).alias("raw_fpv"),
        pl.col("fqv_raw").cast(pl.Float64, strict=False).alias("raw_fqv"),
        # Keep `vor` numeric: an infinite odds ratio becomes a null cell and
        # is recorded in the `vor_inf` flag instead.
        pl.when(pl.col("vor_inf"))
        .then(None)
        .otherwise(pl.col("_vor"))
        .alias("vor"),
    ).drop(["_fpv", "_fqv", "_vor", "vor_raw", "fpv_raw", "qual_raw"])

    is_snv = (pl.col("ref").str.len_chars() == 1) & (
        pl.col("alt").str.len_chars() == 1
    )
    stats = {
        "n_ciscall_records": n_records,
        "n_ciscall_snv": df.filter(is_snv).height,
        "n_ciscall_indel": df.filter(~is_snv).height,
        "n_ciscall_multiallelic_skipped": len(multi),
        "n_ciscall_pass": df.filter(pl.col("filter") == "PASS").height,
        "n_ciscall_nonpass": df.filter(pl.col("filter") != "PASS").height,
    }
    labels = (
        df.filter(pl.col("filter") != "PASS")
        .with_columns(pl.col("filter").str.split(";").alias("_labels"))
        .explode("_labels")
        .group_by("_labels")
        .len()
        .sort("len", descending=True)
    )
    stats["ciscall_filter_labels"] = {
        row["_labels"]: row["len"] for row in labels.to_dicts()
    }
    return df, stats


def build_table(mutect2: pl.DataFrame, cismuton: pl.DataFrame) -> pl.DataFrame:
    """Left-join cisMuton onto Mutect2 with both zeroed and raw score columns.

    * ``qual``, ``vor``, ``vor_inf``, ``fpv``, ``fqv`` are the caller's final
      call: 0 when cisCall did not call the variant or called it non-PASS.
    * ``raw_qual``, ``raw_vor``, ``raw_vor_inf``, ``raw_fpv``, ``raw_fqv`` are
      the values cisCall reported regardless of FILTER (empty if not called).
    """
    cis = cismuton.select(
        KEYS
        + ["filter", "qual", "vor", "vor_inf", "fpv_phred", "fqv_phred",
           "raw_fpv", "raw_fqv", "af", "dp"]
    ).rename(
        {
            "qual": "raw_qual",
            "vor": "raw_vor",
            "vor_inf": "raw_vor_inf",
        }
    )
    joined = (
        mutect2.join(cis, on=KEYS, how="left")
        .with_columns(
            pl.col("filter").is_not_null().alias("cismuton_called"),
        )
        .with_columns(
            (pl.col("filter") == "PASS").fill_null(False).alias("cismuton_pass"),
        )
        .with_columns(
            [
                pl.when(pl.col("cismuton_pass"))
                .then(pl.col(src))
                .otherwise(0.0)
                .fill_null(0.0)
                .alias(dst)
                for dst, src in (
                    ("qual", "raw_qual"),
                    ("fpv_phred", "fpv_phred"),
                    ("fqv_phred", "fqv_phred"),
                )
            ]
            + [
                # keep vor empty (not 0) when the odds ratio is infinite
                pl.when(pl.col("cismuton_pass"))
                .then(pl.col("raw_vor"))
                .otherwise(0.0)
                .alias("vor")
            ]
        )
        .with_columns(
            (pl.col("raw_vor_inf").fill_null(False) & pl.col("cismuton_pass"))
            .alias("vor_inf"),
        )
    )
    return joined


TABLE_COLUMNS = [
    *KEYS,
    "mutect_filter",
    "variant_type",
    "cismuton_called",
    "cismuton_pass",
    "filter",
    "qual",
    "vor",
    "vor_inf",
    "fpv_phred",
    "fqv_phred",
    "raw_qual",
    "raw_vor",
    "raw_vor_inf",
    "raw_fpv",
    "raw_fqv",
    "af",
    "dp",
]


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--mutect2-vcf", required=True)
    ap.add_argument("--tumor-bam", required=True)
    ap.add_argument("--normal-bam", required=True,
                    help="matched normal BAM (cisCall supports exactly one)")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--regions", required=True, help="target BED")
    ap.add_argument("--snp-vcf", required=True,
                    help="SNP VCF for the misalignment model (MUTON requires it)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample-name", default=None,
                    help="default: Mutect2 VCF basename before the first dot")
    ap.add_argument("--refgene", default=None,
                    help="RefGene table; a placeholder is used if omitted "
                         "(not used by MUTON)")
    ap.add_argument("--fusion-bed", default=None,
                    help="fusion BED; a placeholder is used if omitted "
                         "(not used by MUTON)")
    ap.add_argument("--specimen", choices=["Frozen", "Methanol", "FFPE"],
                    default="FFPE")
    ap.add_argument("--target-enrich",
                    choices=["TargetSeq", "AmpliSeq", "SureSelect", "HaloPlex"],
                    default="SureSelect")
    ap.add_argument("--ref-cache-dir", default=None,
                    help="shared reference cache (default: <outdir>/intermediate/ref)")
    ap.add_argument("--ciscall", default=os.environ.get("CISCALL", "ciscall"),
                    help="cisCall executable (default: $CISCALL or `ciscall`)")
    ap.add_argument("--threads", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK",
                                               os.cpu_count() or 8)))
    ap.add_argument("--max-memory-gb", type=int,
                    default=int(os.environ.get("CISCALL_MAX_MEMORY_GB", "64")),
                    help="passed to cisCall; only sizes samtools sort buffers")
    ap.add_argument("--random-seed", type=int, default=0)
    ap.add_argument("--drop-nonstandard-contigs",
                    action=argparse.BooleanOptionalAction, default=True,
                    help="drop alt/decoy contigs from the target BED (default: on)")
    ap.add_argument("--stats-format", choices=["json", "tsv"], default="json")
    ap.add_argument("--keep-intermediate", action="store_true",
                    help="keep the cisCall work directory and reference cache")
    ap.add_argument("--reuse-vcf", action="store_true",
                    help="do not run cisCall; rebuild the table from the "
                         "existing <outdir>/<sample>.ciscall.vcf")
    args = ap.parse_args()

    start = int(datetime.now().timestamp())

    mutect2_vcf = _resolve(args.mutect2_vcf, "Mutect2 VCF")
    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    sample = args.sample_name or mutect2_vcf.name.split(".")[0]

    existing_vcf = outdir / f"{sample}.ciscall.vcf"
    reuse_vcf = args.reuse_vcf and existing_vcf.exists()

    # Paths needed for a fresh run (not resolved when reusing the VCF, so a
    # table can be rebuilt from a machine that only has the stored VCF).
    if not reuse_vcf:
        tumor_bam = _resolve(args.tumor_bam, "tumour BAM")
        normal_bam = _resolve(args.normal_bam, "normal BAM")
        tumor_bai = _check_bam(tumor_bam, "tumour BAM")
        normal_bai = _check_bam(normal_bam, "normal BAM")
        reference = _resolve(args.reference, "reference FASTA")
        regions = _resolve(args.regions, "target BED")
        snp_vcf = _resolve(args.snp_vcf, "SNP VCF")
        refgene = _resolve(args.refgene, "RefGene") if args.refgene else None
        fusion = _resolve(args.fusion_bed, "fusion BED") if args.fusion_bed else None

        intermediate = outdir / "intermediate"
        workdir = intermediate / "work"
        bam_dir = intermediate / "bam"
        cache = (
            Path(args.ref_cache_dir).expanduser().resolve()
            if args.ref_cache_dir else intermediate / "ref"
        )
        normal_label = normal_bam.name
        for suffix in (".bam", ".cram"):
            if normal_label.endswith(suffix):
                normal_label = normal_label[: -len(suffix)]
        if normal_label == sample:
            normal_label = f"{sample}.normal"
    else:
        intermediate = outdir / "intermediate"
        workdir = intermediate / "work"

    print("cisCall wrapper")
    print(f"  sample     : {sample}")
    print(f"  mutect2    : {mutect2_vcf}")
    print(f"  outdir     : {outdir}")

    if reuse_vcf:
        raw_vcf = existing_vcf
        print(f"  reusing VCF: {raw_vcf}")
    else:
        print(f"  tumor      : {tumor_bam}")
        print(f"  normal     : {normal_bam}")
        print(f"  reference  : {reference}")
        print(f"  regions    : {regions}")
        print(f"  snp vcf    : {snp_vcf}")
        print(f"  specimen   : {args.specimen} / {args.target_enrich}")
        print(f"  ciscall    : {args.ciscall}")
        print(f"  ref cache  : {cache}")
        print(f"  threads    : {args.threads}")

        for d in (intermediate, bam_dir, cache):
            d.mkdir(parents=True, exist_ok=True)

        # Reference cache: genome symlink, filtered BED, placeholders, SNP VCF.
        _link_genome(reference, cache)
        target_bed = _prepare_target_bed(regions, cache, args.drop_nonstandard_contigs)
        refgene, fusion = _prepare_placeholders(cache, refgene, fusion)
        snp_vcf = _prepare_snp_vcf(snp_vcf, cache)

        fg_bam = bam_dir / f"{sample}.tumor.bam"
        bg_bam = bam_dir / f"{normal_label}.normal.bam"
        _symlink_bam(tumor_bam, fg_bam, tumor_bai)
        _symlink_bam(normal_bam, bg_bam, normal_bai)

        # cisCall appends to its depth chunks; never reuse a dirty work
        # directory.  ``--work-dir`` must already exist (the CLI validates it).
        if workdir.exists():
            shutil.rmtree(workdir)
        workdir.mkdir(parents=True, exist_ok=True)

        raw_vcf = run_ciscall(
            executable=args.ciscall,
            workdir=workdir,
            cache=cache,
            fg_bam=fg_bam,
            bg_bam=bg_bam,
            target_bed=target_bed,
            fusion_bed=fusion,
            reference=cache / reference.name,
            refgene=refgene,
            snp_vcf=snp_vcf,
            specimen=args.specimen,
            target_enrich=args.target_enrich,
            threads=args.threads,
            max_memory_gb=args.max_memory_gb,
            random_seed=args.random_seed,
        )

    mutect2 = read_variants(
        str(mutect2_vcf),
        columns=["#CHROM", "POS", "REF", "ALT", "FILTER"],
    ).unique(subset=KEYS, keep="first")
    mutect2 = mutect2.with_columns(
        pl.col("pos").cast(pl.Int64),
        pl.col("filter").cast(pl.Utf8).fill_null(".").alias("mutect_filter"),
        pl.when(
            (pl.col("ref").str.len_chars() == 1)
            & (pl.col("alt").str.len_chars() == 1)
        )
        .then(pl.lit("SNV"))
        .otherwise(pl.lit("indel"))
        .alias("variant_type"),
    ).drop("filter")

    cismuton, cs_stats = parse_cismuton_vcf(raw_vcf)
    print(f"\ncisMuton records: {cs_stats['n_ciscall_records']:,} "
          f"(parsed rows: {len(cismuton):,})")

    joined = natural_sort_variants(build_table(mutect2, cismuton))

    n_filled_zero = joined.filter(~pl.col("cismuton_called")).height
    n_nonpass_zeroed = joined.filter(
        pl.col("cismuton_called") & ~pl.col("cismuton_pass")
    ).height

    table = joined.select(TABLE_COLUMNS)

    table_path = outdir / f"{sample}.ciscall.tsv"
    table.write_csv(table_path, separator="\t", null_value="")

    if raw_vcf.resolve() != existing_vcf.resolve():
        shutil.copyfile(raw_vcf, existing_vcf)

    log_src = workdir / "log"
    if log_src.exists():
        logs_dst = outdir / "logs"
        logs_dst.mkdir(parents=True, exist_ok=True)
        for src in log_src.glob("*"):
            shutil.copyfile(src, logs_dst / src.name)

    n_indel = mutect2.filter(pl.col("variant_type") == "indel").height
    stats = {
        "sample_name": sample,
        "n_mutect2": len(mutect2),
        "n_mutect2_snv": len(mutect2) - n_indel,
        "n_mutect2_indel": n_indel,
        **cs_stats,
        "n_matched": int(joined["cismuton_called"].sum()),
        "n_matched_pass": int(joined["cismuton_pass"].sum()),
        "n_not_called": n_filled_zero,
        "n_nonpass_zeroed": n_nonpass_zeroed,
    }
    stats_path = outdir / f"{sample}.ciscall.stats.{args.stats_format}"
    if args.stats_format == "json":
        stats_path.write_text(json.dumps(stats, indent=2) + "\n")
    else:
        flat = {k: (json.dumps(v) if isinstance(v, dict) else v)
                for k, v in stats.items()}
        with open(stats_path, "w") as f:
            f.write("\t".join(flat.keys()) + "\n")
            f.write("\t".join(str(v) for v in flat.values()) + "\n")

    print("\nStats:")
    for k, v in stats.items():
        print(f"  {k:32s} {v}")
    print(f"\nWrote: {table_path}")
    print(f"Wrote: {stats_path}")
    print(f"Wrote: {existing_vcf}")

    if not reuse_vcf:
        if not args.keep_intermediate:
            shutil.rmtree(intermediate, ignore_errors=True)
            print(f"Removed intermediate directory: {intermediate}")

    _write_runtime(outdir, sample, start, int(datetime.now().timestamp()))


if __name__ == "__main__":
    main()
