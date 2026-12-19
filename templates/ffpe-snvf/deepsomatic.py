#!/usr/bin/env python3
"""Run DeepSomatic and turn its calls into an FFPE-filter score table.

This is the DeepSomatic analogue of the shell templates in
``common-ffpe-snvf/templates/ffpe-snvf``.  It is deliberately a single,
self-contained Python wrapper because DeepSomatic needs a container and a
post-processing join, unlike the other filters which emit tool-native tables.

Pipeline
--------
1. Read the Mutect2 variant set (the FFPE SNVF call set), splitting
   multi-allelic ALTs.
2. Run ``run_deepsomatic`` inside the DeepSomatic Singularity image using the
   tumour BAM and any number of matched-normal BAMs.
3. Parse the DeepSomatic VCF (polars, ``sep='\\t'``, ``comment_prefix='##'``).
   DeepSomatic's model is a 3-class softmax over (reference, germline,
   somatic); the VCF PL triple is min-shifted phred, so the class probabilities
   are recovered with ``P_i = softmax(-PL_i / 10)``.  For multi-allelic sites,
   the PL vector follows the VCF genotype ordering; the per-ALT triple is
   ``(PL[0], PL[0/alt], PL[alt/alt])``, which recovers the per-ALT softmax.
4. Left-join the parsed DeepSomatic table onto the Mutect2 variants.  Missing
   DeepSomatic calls get ``qual = 0``, ``p_somatic = 0`` and
   ``p_somatic_nonref = 0``.

Outputs (in ``--outdir``)
-------------------------
``<sample>.deepsomatic.tsv`` (default) or ``.parquet``
    ``chrom, pos, ref, alt, mutect_filter`` plus the parsed DeepSomatic
    columns: ``qual, filter, gt, gq, dp, ad_ref, ad_alt, vaf,
    pl_ref, pl_het, pl_alt, p_ref, p_germline, p_somatic,
    p_somatic_nonref`` and ``deepsomatic_called``.
``<sample>.deepsomatic.stats.json`` (default) or ``.stats.tsv``
    Raw DeepSomatic VCF counts (SNV/indel/multiallelic/PASS/filter classes)
    plus the left-join fill counts.
``<sample>.runtime.tsv``
    Same runtime schema as the other filter templates.
``<sample>.deepsomatic.vcf.gz`` (+ ``.tbi``)
    The raw DeepSomatic VCF.
``logs/``
    DeepSomatic stage logs (kept).
``intermediate/``
    DeepSomatic tfrecords/work directory.  Deleted after the final table has
    been written.

Notes
-----
* ``--normal-bam`` may be repeated.  Multiple normals are passed to
  DeepSomatic as a comma-separated ``--reads_normal`` list (supported by
  ``make_examples_somatic``).
* With normals the default model is ``FFPE_WES``; without normals it is
  ``FFPE_WES_TUMOR_ONLY``.  Override with ``--model-type``.
* Default PON filtering is on for tumour-only and off for tumour-normal.
* The Singularity image is taken from ``--sif`` or ``$DEEPSOMATIC_SIF``.
"""

from __future__ import annotations

import argparse
import json
import os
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
DEFAULT_SIF = os.environ.get(
    "DEEPSOMATIC_SIF",
    "/lustre1/g/sbms_dshihlab/moyukh/containers/deepsomatic/deepsomatic_1.11.0.sif",
)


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


def _check_bam(path: Path, what: str) -> None:
    if not (Path(str(path) + ".bai").exists() or Path(str(path) + ".crai").exists()
            or Path(str(path) + ".bam.bai").exists()):
        raise FileNotFoundError(
            f"{what} index not found: expected {path}.bai, {path}.bam.bai or {path}.crai"
        )


def _write_runtime(outdir: Path, sample: str, start: int, end: int) -> None:
    duration = int(end - start)
    path = outdir / f"{sample}.runtime.tsv"
    with open(path, "w") as f:
        f.write("sample_name\tstart_time_utc\tend_time_utc\tduration_seconds\tduration_human\n")
        f.write(
            f"{sample}\t{datetime.fromtimestamp(start, timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}"
            f"\t{datetime.fromtimestamp(end, timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}"
            f"\t{duration}\t{_format_duration(duration)}\n"
        )
    print(f"Runtime: {_format_duration(duration)} ({duration}s)")
    print(f"Wrote: {path}")


def _singularity_cmd(
    sif: Path,
    binds: list[Path],
    args: list[str],
) -> list[str]:
    sing = shutil.which("singularity")
    if sing is None:
        raise RuntimeError(
            "singularity is not on PATH. Load it first, e.g. "
            "`module load singularity/3.8.0`, or run this wrapper from a batch "
            "script that loads the module."
        )
    cmd = [sing, "run", "--cleanenv"]
    for b in sorted({str(p) for p in binds}):
        cmd += ["-B", f"{b}:{b}"]
    cmd += [str(sif), "run_deepsomatic"]
    return cmd + args


def _prob_triple(pl_ref: int, pl_het: int, pl_alt: int) -> tuple[float, float, float, float]:
    """Anti-phred and normalise a (ref, germline, somatic) PL triple."""
    likes = [10.0 ** (-x / 10.0) for x in (pl_ref, pl_het, pl_alt)]
    total = sum(likes)
    if total <= 0:
        return 0.0, 0.0, 0.0, 0.0
    p_ref, p_germline, p_somatic = (x / total for x in likes)
    denom = p_somatic + p_germline
    p_somatic_nonref = p_somatic / denom if denom > 0 else 0.0
    return p_ref, p_germline, p_somatic, p_somatic_nonref


# --------------------------------------------------------------------------- #
# VCF parsing
# --------------------------------------------------------------------------- #
def _read_vcf(path: Path, sample: str | None) -> tuple[pl.DataFrame, str, list[str]]:
    df = pl.read_csv(
        path,
        separator="\t",
        comment_prefix="##",
        has_header=True,
        infer_schema_length=0,
        null_values=["."],
        schema_overrides={"POS": pl.Int64, "QUAL": pl.Float64},
    )
    df = df.rename({"#CHROM": "chrom", "POS": "pos", "REF": "ref",
                    "ALT": "alt", "FILTER": "filter"})
    df = df.with_columns(pl.col("filter").cast(pl.Utf8).fill_null("."))
    sample_col = sample or df.columns[-1]
    if sample_col not in df.columns:
        raise ValueError(f"sample column {sample_col!r} not found in {path}")

    formats = df["FORMAT"].unique().to_list()
    if len(formats) != 1:
        raise ValueError(f"mixed DeepSomatic FORMAT values: {formats}")
    fmt = formats[0]
    fmt_keys = fmt.split(":")
    required = {"GT", "GQ", "DP", "AD", "VAF", "PL"}
    if not required.issubset(fmt_keys):
        raise ValueError(f"unexpected DeepSomatic FORMAT: {fmt}")
    return df, sample_col, fmt_keys


def _parse_biallelic(df: pl.DataFrame, sample_col: str, ix: dict[str, int]) -> pl.DataFrame:
    parts = pl.col(sample_col).str.split(":")
    ad = parts.list.get(ix["AD"]).str.split(",")
    pls = parts.list.get(ix["PL"]).str.split(",")
    cols = [
        pl.col("QUAL").cast(pl.Float64).alias("qual"),
        parts.list.get(ix["GT"]).alias("gt"),
        parts.list.get(ix["GQ"]).cast(pl.Int64, strict=False).alias("gq"),
        parts.list.get(ix["DP"]).cast(pl.Int64, strict=False).alias("dp"),
        ad.list.get(0).cast(pl.Int64, strict=False).alias("ad_ref"),
        ad.list.get(1).cast(pl.Int64, strict=False).alias("ad_alt"),
        parts.list.get(ix["VAF"]).cast(pl.Float64, strict=False).alias("vaf"),
        pls.list.get(0).cast(pl.Int64, strict=False).alias("pl_ref"),
        pls.list.get(1).cast(pl.Int64, strict=False).alias("pl_het"),
        pls.list.get(2).cast(pl.Int64, strict=False).alias("pl_alt"),
    ]
    if "NDP" in ix:
        cols.append(parts.list.get(ix["NDP"]).cast(pl.Int64, strict=False).alias("ndp"))
    if "NAD" in ix:
        nad = parts.list.get(ix["NAD"]).str.split(",")
        cols += [
            nad.list.get(0).cast(pl.Int64, strict=False).alias("nad_ref"),
            nad.list.get(1).cast(pl.Int64, strict=False).alias("nad_alt"),
        ]
    if "NAF" in ix:
        cols.append(parts.list.get(ix["NAF"]).cast(pl.Float64, strict=False).alias("naf"))

    out = (
        df.with_columns(cols)
        .with_columns(
            (pl.lit(10.0) ** (-pl.col("pl_ref").cast(pl.Float64) / 10.0)).alias("_l_ref"),
            (pl.lit(10.0) ** (-pl.col("pl_het").cast(pl.Float64) / 10.0)).alias("_l_het"),
            (pl.lit(10.0) ** (-pl.col("pl_alt").cast(pl.Float64) / 10.0)).alias("_l_alt"),
        )
        .with_columns(
            (pl.col("_l_ref") + pl.col("_l_het") + pl.col("_l_alt")).alias("_l_sum")
        )
        .with_columns(
            (pl.col("_l_ref") / pl.col("_l_sum")).alias("p_ref"),
            (pl.col("_l_het") / pl.col("_l_sum")).alias("p_germline"),
            (pl.col("_l_alt") / pl.col("_l_sum")).alias("p_somatic"),
        )
        .with_columns(
            (pl.col("p_somatic") / (pl.col("p_somatic") + pl.col("p_germline")))
            .fill_null(0.0).alias("p_somatic_nonref")
        )
        .drop(["_l_ref", "_l_het", "_l_alt", "_l_sum"])
    )
    keep = KEYS + [c for c in _DS_COLUMNS if c in out.columns]
    return out.select(keep)


_DS_COLUMNS = [
    "qual", "filter", "gt", "gq", "dp", "ad_ref", "ad_alt", "vaf",
    "pl_ref", "pl_het", "pl_alt",
    "p_ref", "p_germline", "p_somatic", "p_somatic_nonref",
    "ndp", "nad_ref", "nad_alt", "naf",
]


def _parse_multiallelic(
    df: pl.DataFrame,
    sample_col: str,
    fmt_keys: list[str],
) -> tuple[pl.DataFrame, int]:
    """Split multi-allelic records into one row per ALT.

    The VCF genotype ordering is 00, 01, 11, 02, 12, 22, ...  For ALT j
    (1-based), the per-ALT (ref, germline, somatic) triple is at indices
    ``0``, ``j(j+1)/2`` and ``j(j+1)/2 + j``.
    """
    rows: list[dict] = []
    skipped = 0
    for row in df.iter_rows(named=True):
        vals = row[sample_col].split(":")
        if len(vals) != len(fmt_keys):
            skipped += 1
            continue
        d = dict(zip(fmt_keys, vals))
        alts = row["alt"].split(",")
        k = len(alts)
        try:
            pls = [int(x) for x in d["PL"].split(",")]
            ads = [int(x) for x in d["AD"].split(",")]
        except (KeyError, ValueError):
            skipped += 1
            continue
        if len(pls) != (k + 1) * (k + 2) // 2 or len(ads) != k + 1:
            skipped += 1
            continue
        vafs = []
        if d.get("VAF"):
            try:
                vafs = [float(x) for x in d["VAF"].split(",")]
            except ValueError:
                vafs = []
        nad = []
        naf = []
        if d.get("NAD"):
            try:
                nad = [int(x) for x in d["NAD"].split(",")]
            except ValueError:
                nad = []
        if d.get("NAF"):
            try:
                naf = [float(x) for x in d["NAF"].split(",")]
            except ValueError:
                naf = []

        for j, alt in enumerate(alts, start=1):
            tri = j * (j + 1) // 2
            pl_ref, pl_het, pl_alt = pls[0], pls[tri], pls[tri + j]
            p_ref, p_germ, p_som, p_nonref = _prob_triple(pl_ref, pl_het, pl_alt)
            rec = {
                "chrom": row["chrom"], "pos": row["pos"], "ref": row["ref"],
                "alt": alt, "qual": row["QUAL"], "filter": row["filter"],
                "gt": d.get("GT"), "gq": _to_int(d.get("GQ")),
                "dp": _to_int(d.get("DP")),
                "ad_ref": ads[0], "ad_alt": ads[j],
                "vaf": vafs[j - 1] if len(vafs) >= j else None,
                "pl_ref": pl_ref, "pl_het": pl_het, "pl_alt": pl_alt,
                "p_ref": p_ref, "p_germline": p_germ,
                "p_somatic": p_som, "p_somatic_nonref": p_nonref,
            }
            if nad:
                rec["nad_ref"] = nad[0]
                rec["nad_alt"] = nad[j] if len(nad) > j else None
            if "NDP" in d:
                rec["ndp"] = _to_int(d.get("NDP"))
            if naf:
                rec["naf"] = naf[j - 1] if len(naf) >= j else None
            rows.append(rec)
    if not rows:
        return pl.DataFrame(), skipped
    return pl.DataFrame(rows), skipped


def _to_int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def parse_deepsomatic_vcf(
    path: Path, sample: str | None = None
) -> tuple[pl.DataFrame, dict]:
    """Parse a DeepSomatic VCF and return (one-row-per-ALT table, stats)."""
    df, sample_col, fmt_keys = _read_vcf(path, sample)
    ix = {k: fmt_keys.index(k) for k in fmt_keys}

    is_multi = pl.col("alt").str.contains(",")
    multi = df.filter(is_multi)
    bi = df.filter(~is_multi)

    biallelic = _parse_biallelic(bi, sample_col, ix)
    multiallelic, skipped = _parse_multiallelic(multi, sample_col, fmt_keys)
    if len(multiallelic):
        parsed = pl.concat([biallelic, multiallelic], how="diagonal_relaxed")
    else:
        parsed = biallelic
    parsed = parsed.unique(subset=KEYS, keep="first")

    f = pl.col("filter")
    snv_mask = (pl.col("ref").str.len_chars() == 1) & (pl.col("alt").str.len_chars() == 1)
    pass_mask = f == "PASS"
    stats = {
        "n_deepsomatic_records": len(df),
        "n_deepsomatic_snv": bi.filter(snv_mask).height,
        "n_deepsomatic_indel": bi.filter(~snv_mask).height,
        "n_deepsomatic_multiallelic": len(multi),
        "n_deepsomatic_multiallelic_alt_rows": len(multiallelic),
        "n_deepsomatic_multiallelic_skipped": skipped,
        "n_deepsomatic_pass": df.filter(pass_mask).height,
        "n_deepsomatic_pass_snv": bi.filter(pass_mask & snv_mask).height,
        "n_deepsomatic_pass_indel": bi.filter(pass_mask & ~snv_mask).height,
        "n_deepsomatic_pass_multiallelic": multi.filter(pass_mask).height,
        "n_deepsomatic_refcall": df.filter(f == "RefCall").height,
        "n_deepsomatic_germline": df.filter(f.str.contains("GERMLINE")).height,
        "n_deepsomatic_pon": df.filter(f.str.contains("PON")).height,
        "n_deepsomatic_nocall": df.filter(f == "NoCall").height,
    }
    stats["n_deepsomatic_other"] = df.filter(
        ~(
            (f == "PASS")
            | (f == "RefCall")
            | f.str.contains("GERMLINE")
            | f.str.contains("PON")
            | (f == "NoCall")
        )
    ).height
    return parsed, stats


# --------------------------------------------------------------------------- #
# DeepSomatic execution
# --------------------------------------------------------------------------- #
def _make_examples_complete(intermediate: Path, num_shards: int) -> bool:
    """Return True when every make_examples shard and its sidecar are present."""
    for i in range(num_shards):
        suffix = f"{i:05d}-of-{num_shards:05d}.gz"
        examples = intermediate / f"make_examples_somatic.tfrecord-{suffix}"
        example_info = intermediate / f"make_examples_somatic.tfrecord-{suffix}.example_info.json"
        cvo = intermediate / (
            f"make_examples_somatic_call_variant_outputs.tfrecord-{suffix}"
        )
        for path in (examples, example_info, cvo):
            if not path.exists() or path.stat().st_size == 0:
                return False
    return True


def run_deepsomatic(
    sif: Path,
    tumor_bam: Path,
    normal_bams: list[Path],
    reference: Path,
    vcf: Path,
    outdir: Path,
    sample: str,
    model_type: str,
    threads: int,
    regions: Path | None,
    use_pon: bool,
    steps: list[str] | None = None,
) -> tuple[Path, Path, Path]:
    intermediate = outdir / "intermediate"
    logs = outdir / "logs"
    raw_vcf = outdir / f"{sample}.deepsomatic.vcf.gz"
    intermediate.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)

    cmd_args = [
        f"--model_type={model_type}",
        f"--ref={reference}",
        f"--reads_tumor={tumor_bam}",
        f"--output_vcf={raw_vcf}",
        f"--sample_name_tumor={sample}",
        f"--num_shards={threads}",
        f"--logging_dir={logs}",
        f"--intermediate_results_dir={intermediate}",
        f"--use_default_pon_filtering={'true' if use_pon else 'false'}",
        "--vcf_stats_report=false",
    ]
    if normal_bams:
        cmd_args.insert(2, "--reads_normal=" + ",".join(str(b) for b in normal_bams))
        cmd_args.append(f"--sample_name_normal={sample}.normal")
    if regions is not None:
        cmd_args.append(f"--regions={regions}")
    if steps:
        cmd_args.append("--steps=" + ",".join(steps))

    binds = [tumor_bam.parent, reference.parent, outdir, vcf.parent]
    binds += [b.parent for b in normal_bams]
    if regions is not None:
        binds.append(regions.parent)
    cmd = _singularity_cmd(sif, binds, cmd_args)

    print("\nDeepSomatic command:\n  " + "\n  ".join(cmd), flush=True)
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"run_deepsomatic failed with exit status {proc.returncode}")
    if not raw_vcf.exists():
        raise RuntimeError(f"DeepSomatic did not produce {raw_vcf}")
    return raw_vcf, intermediate, logs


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
    ap.add_argument("--normal-bam", action="append", default=[],
                    help="matched normal BAM; repeat for multiple normals")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample-name", default=None,
                    help="default: VCF basename before the first dot")
    ap.add_argument("--regions", default=None,
                    help="BED / region string passed to DeepSomatic")
    ap.add_argument("--model-type", default=None,
                    help="default: FFPE_WES with normals, FFPE_WES_TUMOR_ONLY without")
    ap.add_argument("--sif", default=DEFAULT_SIF)
    ap.add_argument("--threads", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 8)))
    ap.add_argument("--table-format", choices=["tsv", "parquet"], default="tsv",
                    help="final table format (default: tsv)")
    ap.add_argument("--stats-format", choices=["json", "tsv"], default="json",
                    help="stats file format (default: json)")
    ap.add_argument("--use-pon", action=argparse.BooleanOptionalAction, default=None,
                    help="default: true for tumour-only, false with normals")
    ap.add_argument("--sample", default=None,
                    help="DeepSomatic VCF sample column (default: last column)")
    ap.add_argument("--reuse-vcf", action="store_true",
                    help="reuse <outdir>/<sample>.deepsomatic.vcf.gz instead of rerunning")
    ap.add_argument("--deepsomatic-vcf", default=None,
                    help="use this DeepSomatic VCF directly and skip run_deepsomatic")
    ap.add_argument("--reuse-make-examples", action="store_true",
                    help="reuse a complete intermediate make_examples directory and "
                         "run only call_variants and postprocess_variants")
    args = ap.parse_args()

    start = int(datetime.now().timestamp())

    mutect2_vcf = _resolve(args.mutect2_vcf, "Mutect2 VCF")
    tumor_bam = _resolve(args.tumor_bam, "tumour BAM")
    normal_bams = [_resolve(b, "normal BAM") for b in args.normal_bam]
    _check_bam(tumor_bam, "tumour BAM")
    for b in normal_bams:
        _check_bam(b, "normal BAM")
    reference = _resolve(args.reference, "reference FASTA")
    regions = _resolve(args.regions, "regions BED") if args.regions else None
    sif = _resolve(args.sif, "DeepSomatic SIF")
    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    sample = args.sample_name or mutect2_vcf.name.split(".")[0]
    model_type = args.model_type or ("FFPE_WES" if normal_bams else "FFPE_WES_TUMOR_ONLY")
    use_pon = args.use_pon if args.use_pon is not None else (len(normal_bams) == 0)

    print("DeepSomatic wrapper")
    print(f"  sample     : {sample}")
    print(f"  mutect2    : {mutect2_vcf}")
    print(f"  tumor      : {tumor_bam}")
    print(f"  normals    : {[str(b) for b in normal_bams] or 'none (tumour-only)'}")
    print(f"  reference  : {reference}")
    print(f"  regions    : {regions or 'whole genome'}")
    print(f"  model      : {model_type}")
    print(f"  sif        : {sif}")
    print(f"  outdir     : {outdir}")
    print(f"  threads    : {args.threads}")

    intermediate = outdir / "intermediate"
    ran_deepsomatic = False
    if args.deepsomatic_vcf:
        raw_vcf = _resolve(args.deepsomatic_vcf, "DeepSomatic VCF")
        print(f"Using existing DeepSomatic VCF: {raw_vcf}")
    else:
        raw_vcf = outdir / f"{sample}.deepsomatic.vcf.gz"
        if not (args.reuse_vcf and raw_vcf.exists()):
            reuse_make_examples = (
                args.reuse_make_examples
                and _make_examples_complete(intermediate, args.threads)
            )
            if reuse_make_examples:
                print(
                    "Reusing complete make_examples intermediate; running "
                    "call_variants and postprocess_variants only"
                )
                # Remove any partial call_variants output from an interrupted run.
                for stale in intermediate.glob("call_variants_output*"):
                    stale.unlink()
                steps = ["call_variants", "postprocess_variants"]
            else:
                if args.reuse_make_examples:
                    print(
                        "Intermediate make_examples output is missing or "
                        "incomplete; rerunning all DeepSomatic steps"
                    )
                if intermediate.exists():
                    shutil.rmtree(intermediate)
                steps = None
            run_deepsomatic(
                sif=sif,
                tumor_bam=tumor_bam,
                normal_bams=normal_bams,
                reference=reference,
                vcf=mutect2_vcf,
                outdir=outdir,
                sample=sample,
                model_type=model_type,
                threads=args.threads,
                regions=regions,
                use_pon=use_pon,
                steps=steps,
            )
            ran_deepsomatic = True
        else:
            print(f"Reusing existing DeepSomatic VCF: {raw_vcf}")

    # Mutect2 variant set (multi-allelic ALT split by common.read_variants).
    mutect2 = read_variants(
        str(mutect2_vcf),
        columns=["#CHROM", "POS", "REF", "ALT", "FILTER"],
    ).unique(subset=KEYS, keep="first")
    mutect2 = mutect2.with_columns(
        pl.col("pos").cast(pl.Int64),
        pl.col("filter").cast(pl.Utf8).fill_null(".").alias("mutect_filter"),
        pl.when((pl.col("ref").str.len_chars() == 1) & (pl.col("alt").str.len_chars() == 1))
        .then(pl.lit("SNV")).otherwise(pl.lit("indel")).alias("variant_type"),
    ).drop("filter")

    ds, ds_stats = parse_deepsomatic_vcf(raw_vcf, sample=args.sample)
    print(f"\nDeepSomatic records: {ds_stats['n_deepsomatic_records']:,} "
          f"(parsed rows: {len(ds):,})")

    joined = mutect2.join(ds, on=KEYS, how="left").with_columns(
        pl.col("qual").is_not_null().alias("deepsomatic_called")
    ).with_columns(
        pl.col("qual").fill_null(0.0),
        pl.col("p_somatic").fill_null(0.0),
        pl.col("p_somatic_nonref").fill_null(0.0),
    )
    joined = natural_sort_variants(joined)
    n_filled_zero = joined.filter(~pl.col("deepsomatic_called")).height

    cols = (KEYS + ["mutect_filter", "variant_type", "deepsomatic_called",
                    "qual", "filter", "gt", "gq", "dp", "ad_ref", "ad_alt", "vaf",
                    "pl_ref", "pl_het", "pl_alt",
                    "p_ref", "p_germline", "p_somatic", "p_somatic_nonref"])
    for c in ("ndp", "nad_ref", "nad_alt", "naf"):
        if c in joined.columns:
            cols.append(c)
    table = joined.select(cols)

    table_path = outdir / f"{sample}.deepsomatic.{args.table_format}"
    if args.table_format == "parquet":
        table.write_parquet(table_path, compression="snappy")
    else:
        table.write_csv(table_path, separator="\t")

    n_indel = mutect2.filter(pl.col("variant_type") == "indel").height
    stats = {
        "sample_name": sample,
        "n_mutect2": len(mutect2),
        "n_mutect2_snv": len(mutect2) - n_indel,
        "n_mutect2_indel": n_indel,
        **ds_stats,
        "n_matched": int(joined["deepsomatic_called"].sum()),
        "n_filled_zero": n_filled_zero,
    }
    stats_path = outdir / f"{sample}.deepsomatic.stats.{args.stats_format}"
    if args.stats_format == "json":
        stats_path.write_text(json.dumps(stats, indent=2) + "\n")
    else:
        with open(stats_path, "w") as f:
            f.write("\t".join(stats.keys()) + "\n")
            f.write("\t".join(str(v) for v in stats.values()) + "\n")

    print("\nStats:")
    for k, v in stats.items():
        print(f"  {k:48s} {v}")
    print(f"\nWrote: {table_path}")
    print(f"Wrote: {stats_path}")
    print(f"Wrote: {raw_vcf}")

    if ran_deepsomatic:
        shutil.rmtree(intermediate, ignore_errors=True)
        print(f"Removed intermediate directory: {intermediate}")

    _write_runtime(outdir, sample, start, int(datetime.now().timestamp()))


if __name__ == "__main__":
    main()
