#!/usr/bin/env python3
"""Measure MANE Select coverage and produce a self-contained CDM report."""

import argparse
import gzip
import hashlib
import json
import math
import subprocess
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

SCHEMA_VERSION = 2
SCRIPT_VERSION = "2.0.0"
PROBE_FLANK = 1000
CHECK_METRICS = {"cds": "mean_depth", "probes": "min_depth"}
ASSESSED_STATUSES = {"pass", "fail", "incomplete", "missing_gene", "no_probes"}


def parse_thresholds(value):
    try:
        thresholds = sorted(set(float(t) for t in value.split(",")))
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Expected comma-separated depths") from exc
    if not thresholds or any(not math.isfinite(t) or t <= 0 for t in thresholds):
        raise argparse.ArgumentTypeError("Coverage thresholds must be positive, finite numbers")
    return thresholds


def parse_arguments(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-s", "--sample_id", required=True)
    parser.add_argument("-b", "--bam", required=True, help="Indexed BAM")
    parser.add_argument("-g", "--gtf", required=True, help="MANE Select GTF")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("-d", "--design_bed", help="Panel probe BED")
    source.add_argument("-f", "--gene_filter", help="WGS genes with optional partial CDS flag")
    parser.add_argument("--summary_genes", help="One QC gene symbol per line")
    parser.add_argument("--probe_check_genes", help="QC genes requiring every probe to pass")
    parser.add_argument("--caveat_genes", help="Panel genes exempt from full-CDS QC")
    parser.add_argument("--sex", type=str.upper, choices=["M", "F"], help="F skips Y genes in QC")
    parser.add_argument(
        "-t",
        "--threshold",
        type=parse_thresholds,
        default=[500.0],
        help="Shared CDS and probe depths, e.g. 200,500 (default 500)",
    )
    parser.add_argument(
        "--mode",
        choices=["selected", "full", "summary"],
        default="selected",
        help="Selected QC intervals (default), full investigation or gene totals",
    )
    parser.add_argument("--reference", help="Reference assembly identifier")
    parser.add_argument("--annotation-version", help="GTF release identifier")
    parser.add_argument("--design-id", help="Panel design version")
    parser.add_argument("-o", "--output", help="Defaults to SAMPLE.cov.json")
    parser.add_argument("--summary_output", help="Also write a summary-mode report")
    args = parser.parse_args(argv)
    if not args.design_bed and (args.caveat_genes or args.probe_check_genes or args.design_id):
        parser.error("Panel caveats, probes and design ID require --design_bed")
    if not args.summary_genes and (
        args.mode != "full" or args.probe_check_genes or args.summary_output
    ):
        parser.error("Specify --summary_genes for QC or --mode full for investigation without QC")
    args.output = args.output or f"{args.sample_id}.cov.json"
    if args.summary_output and Path(args.summary_output).resolve() == Path(args.output).resolve():
        parser.error("--summary_output and --output must be different files")
    return args


def parse_partial_cds_flag(value):
    normalized = value.lower()
    if normalized in {"1", "true", "t", "yes", "y", "partial", "partially_covered", "partial_cds"}:
        return True
    if normalized in {
        "0",
        "false",
        "f",
        "no",
        "n",
        "full",
        "complete",
        "fully_covered",
        "full_cds",
    }:
        return False
    raise ValueError(f"Unknown partial CDS flag: {value}")


def read_genes(path, *, allow_flags=False, partial_default=False):
    """Return unique symbols and their partial-CDS flags."""
    genes = {}
    if path:
        with open(path, encoding="utf-8") as file:
            for number, line in enumerate(file, 1):
                fields = line.partition("#")[0].split()
                if not fields:
                    continue
                if len(fields) > (2 if allow_flags else 1):
                    raise ValueError(f"{path}:{number} unexpected gene list columns")
                gene = fields[0]
                flag = parse_partial_cds_flag(fields[1]) if len(fields) == 2 else partial_default
                if genes.setdefault(gene, flag) != flag:
                    raise ValueError(f"{path}:{number} conflicting flags for {gene}")
    return genes


@dataclass
class Transcript:
    chrom: str
    identifier: str
    start: int
    end: int
    cds: dict = field(default_factory=dict)
    exons: dict = field(default_factory=dict)


def read_mane_gtf(path, selected, include_exons):
    genes = {}
    with open(path, encoding="utf-8") as file:
        for line in file:
            if line.startswith("#") or "MANE_Select" not in line:
                continue
            chrom, _, kind, first, last, _, _, _, info = line.rstrip().split("\t")
            if kind not in {"transcript", "CDS", "exon"} or (kind == "exon" and not include_exons):
                continue
            tags = []
            attrs = {}
            for item in info.split(";"):
                if not item.strip():
                    continue
                key, value = item.split(None, 1)
                attrs[key] = value.strip().strip('"')
                if key == "tag":
                    tags.append(attrs[key])
            gene = attrs.get("gene_name")
            if (
                not gene
                or "MANE_Select" not in tags
                or (selected is not None and gene not in selected)
            ):
                continue

            # Convert one-based inclusive GTF coordinates to half-open BED intervals.
            start, end = int(first) - 1, int(last)
            if start < 0 or end <= start:
                raise ValueError(f"Invalid GTF interval for {gene}: {chrom}:{first}-{last}")
            identifier = attrs["transcript_id"]
            if gene not in genes:
                genes[gene] = Transcript(chrom, identifier, start, end)
            tx = genes[gene]
            if (tx.chrom, tx.identifier) != (chrom, identifier):
                raise ValueError(f"Ambiguous MANE Select transcripts for {gene}")
            tx.start, tx.end = min(tx.start, start), max(tx.end, end)
            if kind != "transcript":
                regions = tx.cds if kind == "CDS" else tx.exons
                regions[start, end] = int(attrs["exon_number"])
    return genes


def read_design(path):
    by_chrom = defaultdict(set)
    if path:
        with open(path, encoding="utf-8") as file:
            for line in file:
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    continue
                chrom, left, right = line.split()[:3]
                start, end = int(left), int(right)
                if start < 0 or end <= start:
                    raise ValueError(f"Invalid design interval: {chrom}:{start}-{end}")
                by_chrom[chrom].add((start, end))
    return {
        chrom: (sorted(probes), max(end - start for start, end in probes))
        for chrom, probes in by_chrom.items()
    }


def matching_probes(design, tx):
    intervals, longest = design.get(tx.chrom, ([], 0))
    left = tx.start - PROBE_FLANK
    first = bisect_left(intervals, (left - longest + 1,))
    last = bisect_left(intervals, (tx.end + PROBE_FLANK,))
    return [(start, end) for start, end in intervals[first:last] if end > left]


def exon_regions(intervals):
    return [
        {"start": start, "end": end, "exon": exon, "depth": None}
        for (start, end), exon in sorted(intervals.items())
    ]


def prepare_genes(transcripts, requested, partial, probe_checks, design, args):
    """Decide QC eligibility before measuring. Extra full-mode data never expands QC."""
    full = args.mode == "full"
    rows = []
    for gene in sorted(requested | set(transcripts)):
        tx = transcripts.get(gene)
        checked = gene in requested
        probes = matching_probes(design, tx) if tx and (full or gene in probe_checks) else []
        if not checked and (not full or (args.design_bed and not probes)):
            continue
        skip_y = tx and args.sex == "F" and tx.chrom.lower() in {"y", "chry"}
        cds = {"status": "not_requested"}
        probe = {"status": "not_requested"}
        row = {"gene": gene, "cds": cds, "probes": probe}
        rows.append(row)
        if checked:
            if skip_y:
                cds["status"] = "skipped_sex"
            elif gene in partial:
                cds["status"] = "skipped_partial"
            else:
                cds["status"] = "pending" if tx else "missing_gene"
            if gene in probe_checks:
                if skip_y:
                    probe["status"] = "skipped_sex"
                elif not tx:
                    probe["status"] = "missing_gene"
                else:
                    probe["status"] = "pending" if probes else "no_probes"
        if not tx:
            continue
        row.update(chromosome=tx.chrom, transcript=tx.identifier)
        if full or cds["status"] == "pending":
            regions = exon_regions(tx.cds)
            if any(a["end"] > b["start"] for a, b in zip(regions, regions[1:])):
                raise ValueError(f"Overlapping CDS intervals for {gene} would double-count bases")
            cds["regions"] = regions
        if full or probe["status"] == "pending":
            probe["regions"] = [
                {"start": start, "end": end, "depth": None} for start, end in probes
            ]
        if full:
            row["exons"] = exon_regions(tx.exons)
    return rows


def index_targets(rows):
    targets = defaultdict(list)
    for row in rows:
        for regions in (
            row["cds"].get("regions", []),
            row["probes"].get("regions", []),
            row.get("exons", []),
        ):
            for region in regions:
                key = (row["chromosome"], region["start"], region["end"])
                targets[key].append(region)
    return targets


def read_measurements(prefix, targets, cutoffs):
    with gzip.open(f"{prefix}.regions.bed.gz", "rt") as file:
        for line in file:
            if line.startswith("#"):
                continue
            chrom, start, end, raw = line.rstrip().split("\t")
            try:
                depth = float(raw)
            except ValueError:
                continue
            if math.isfinite(depth) and depth >= 0:
                for region in targets[chrom, int(start), int(end)]:
                    region["depth"] = depth

    with gzip.open(f"{prefix}.thresholds.bed.gz", "rt") as file:
        columns = next(file).rstrip().split("\t")
        indices = [columns.index(f"{t}X") for t in cutoffs]
        for line in file:
            fields = line.rstrip().split("\t")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            counts = {t: int(fields[i]) for t, i in zip(cutoffs, indices)}
            if any(n < 0 or n > end - start for n in counts.values()):
                raise ValueError(f"Invalid covered base count at {chrom}:{start}-{end}")
            for region in targets[chrom, start, end]:
                if "exon" in region:
                    region["_counts"] = counts


def measure_coverage(bam, rows, thresholds):
    """One BAM pass for all distinct intervals, including real base-level breadth."""
    targets = index_targets(rows)
    if not targets:
        return
    # A base has integer depth. For a 20.5x requirement, count bases at >=21x.
    cutoffs = sorted({math.ceil(t) for t in thresholds})
    with TemporaryDirectory(prefix="panel-coverage-") as workdir:
        bed = Path(workdir) / "targets.bed"
        prefix = Path(workdir) / "depth"
        with bed.open("w") as file:
            for chrom, start, end in sorted(targets):
                file.write(f"{chrom}\t{start}\t{end}\n")
        subprocess.run(
            [
                "mosdepth",
                "--no-per-base",
                "--by",
                str(bed),
                "--thresholds",
                ",".join(map(str, cutoffs)),
                str(prefix),
                bam,
            ],
            check=True,
        )
        read_measurements(prefix, targets, cutoffs)


def cds_metrics(cds, thresholds):
    """Use total bases as the denominator, even when intervals differ in length."""
    regions = cds["regions"]
    length = sum(r["end"] - r["start"] for r in regions)
    cds["length_bp"] = length
    complete = length > 0 and all(r["depth"] is not None for r in regions)
    cds["mean_depth"] = (
        math.fsum((r["end"] - r["start"]) * r["depth"] for r in regions) / length
        if complete
        else None
    )
    counts = [r.pop("_counts", None) for r in regions]
    if not complete or any(c is None for c in counts):
        cds["breadth"] = None
        return

    cds["breadth"] = []
    for threshold in thresholds:
        cutoff = math.ceil(threshold)
        covered = sum(c[cutoff] for c in counts)
        affected = sorted(
            {r["exon"] for r, c in zip(regions, counts) if c[cutoff] < r["end"] - r["start"]}
        )
        cds["breadth"].append(
            {
                "threshold": threshold,
                "covered_bases": covered,
                "percent": 100 * covered / length,
                "exons_below": affected,
            }
        )


def assess_gene(row, thresholds):
    """Return structured failure reasons. Breadth is independent of pass/fail."""
    cds, probes = row["cds"], row["probes"]
    if "regions" in cds:
        cds_metrics(cds, thresholds)
    if "regions" in probes:
        depths = [r["depth"] for r in probes["regions"]]
        probes["count"] = len(depths)
        probes["min_depth"] = min((v for v in depths if v is not None), default=None)
        probes["missing_depths"] = depths.count(None)
    for exon in row.get("exons", []):
        exon.pop("_counts", None)

    failures = []
    for kind, metric in CHECK_METRICS.items():
        check = row[kind]
        status = check["status"]
        if status in {"missing_gene", "no_probes"}:
            failures.append({"gene": row["gene"], "check": kind, "reason": status})
        if status != "pending":
            continue
        value = check[metric]
        incomplete = value is None or check.get("missing_depths", 0) > 0
        below = [t for t in thresholds if value is not None and value < t]
        if incomplete:
            failures.append({"gene": row["gene"], "check": kind, "reason": "incomplete"})
        if below:
            failures.append(
                {
                    "gene": row["gene"],
                    "check": kind,
                    "reason": "below_threshold",
                    "observed": value,
                    "thresholds": below,
                }
            )
        check["status"] = "incomplete" if incomplete else ("fail" if below else "pass")
    return failures


def summarize(rows, requested, probe_checks, thresholds):
    failures = [
        {"gene": gene, "check": "probes", "reason": "not_in_selection"}
        for gene in sorted(probe_checks - requested)
    ]
    assessed = set()
    eligible = {kind: [] for kind in CHECK_METRICS}
    for row in rows:
        failures.extend(assess_gene(row, thresholds))
        for kind in CHECK_METRICS:
            if row[kind]["status"] in ASSESSED_STATUSES:
                assessed.add(row["gene"])
                eligible[kind].append(row[kind])

    counts = []
    for threshold in thresholds:
        check = {"threshold": threshold}
        for kind, metric in CHECK_METRICS.items():
            passed = sum(
                c["status"] in {"pass", "fail"} and c[metric] >= threshold for c in eligible[kind]
            )
            check[kind] = {"assessed": len(eligible[kind]), "passed": passed}
        counts.append(check)

    return {
        "passed": False if failures else (True if assessed else None),
        "genes_requested": len(requested),
        "genes_assessed": len(assessed),
        "genes_failed": len({f["gene"] for f in failures}),
        "checks": counts,
        "failures": failures,
    }


def input_metadata(path):
    digest = hashlib.sha256()
    with open(path, "rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"file": Path(path).name, "sha256": digest.hexdigest()}


def build_report(args):
    requested = set(read_genes(args.summary_genes))
    if args.summary_genes and not requested:
        raise ValueError("The QC gene list is empty")
    probe_checks = set(read_genes(args.probe_check_genes))
    flags = read_genes(
        args.gene_filter or args.caveat_genes,
        allow_flags=True,
        partial_default=bool(args.caveat_genes),
    )
    partial = {gene for gene, flag in flags.items() if flag}
    selected = set(flags) if args.gene_filter else None
    if args.mode != "full":
        selected = requested if selected is None else selected & requested
    transcripts = read_mane_gtf(args.gtf, selected, include_exons=args.mode == "full")
    design = read_design(args.design_bed) if probe_checks or args.mode == "full" else {}
    rows = prepare_genes(transcripts, requested, partial, probe_checks, design, args)
    version = subprocess.check_output(["mosdepth", "--version"], text=True).strip()
    measure_coverage(args.bam, rows, args.threshold)
    summary = summarize(rows, requested, probe_checks, args.threshold)

    inputs = (
        "gtf",
        "design_bed",
        "gene_filter",
        "summary_genes",
        "caveat_genes",
        "probe_check_genes",
    )
    return {
        "schema_version": SCHEMA_VERSION,
        "metadata": {
            "sample_id": args.sample_id,
            "mode": args.mode,
            "source": "panel" if args.design_bed else "wgs",
            "reference": args.reference,
            "annotation_version": args.annotation_version,
            "design_id": args.design_id,
            "coordinate_system": "0-based-half-open",
            "sex": args.sex,
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "script_version": SCRIPT_VERSION,
            "mosdepth_version": version,
            "inputs": {
                name: input_metadata(getattr(args, name)) for name in inputs if getattr(args, name)
            },
        },
        "criteria": {
            "thresholds": args.threshold,
            "probe_flank_bp": PROBE_FLANK,
            "cds": "length_weighted_mean",
            "probes": "every_probe",
        },
        "summary": summary,
        "genes": rows,
    }


def summary_report(report):
    """Keep the per-gene measurements for selected genes, without interval arrays."""
    rows = []
    for row in report["genes"]:
        if row["cds"]["status"] == "not_requested":
            continue
        entry = {k: v for k, v in row.items() if k != "exons"}
        for key in ("cds", "probes"):
            check = row[key]
            if check["status"].startswith("skipped") or check["status"] == "not_requested":
                entry[key] = {"status": check["status"]}
            else:
                entry[key] = {k: v for k, v in check.items() if k != "regions"}
        rows.append(entry)
    return {**report, "metadata": {**report["metadata"], "mode": "summary"}, "genes": rows}


def write_json(path, report):
    with open(path, "w", encoding="utf-8") as file:
        json.dump(report, file, separators=(",", ":"), allow_nan=False)
        file.write("\n")


def main():
    args = parse_arguments()
    report = build_report(args)
    write_json(args.output, summary_report(report) if args.mode == "summary" else report)
    if args.summary_output:
        write_json(args.summary_output, summary_report(report))


if __name__ == "__main__":
    main()
