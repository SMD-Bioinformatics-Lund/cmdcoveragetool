# MANE Select coverage tool

`panel_coverage.py` measures sequencing depth across MANE Select coding sequences
(CDS) and panel probes using `mosdepth`. It writes a JSON report with per-gene
measurements, quality control (QC) results, and reasons for failed checks.

## Requirements

- Python 3.7 or later. The script uses only the Python standard library.
- [mosdepth](https://github.com/brentp/mosdepth) on your `PATH` with support for `--thresholds`.
- An indexed BAM and an uncompressed MANE Select GTF. Use the same reference
  assembly and chromosome names across the BAM, GTF, and any panel BED.

Run `mosdepth --version` to check the dependency and
`python3 panel_coverage.py --help` to see all options.

## Run a panel check

Create a QC list called `qc.txt` with one gene symbol per line. For example,

```text
BRCA1
BRCA2
```

To check the CDS of both genes and every matching probe for BRCA1, put
`BRCA1` in `probes.txt` and run the following command with your input files.

```bash
python3 panel_coverage.py \
  -s sample01 -b sample01.bam -g mane.gtf \
  -d panel.bed --summary_genes qc.txt \
  --probe_check_genes probes.txt -t 200,500 \
  --summary_output sample01.summary.json
```

This writes `sample01.cov.json` with interval measurements and
`sample01.summary.json` with gene totals. Omit `--probe_check_genes` for CDS-only
QC. The panel BED does not trim the CDS to the captured regions.

## Run a whole-genome check

For whole-genome sequencing (WGS), replace `-d` with `-f` and supply a gene
filter. For example, save the following as `wgs.txt`.

```text
BRCA1
BRCA2 partial
```

```bash
python3 panel_coverage.py \
  -s sample02 -b sample02.bam -g mane.gtf \
  -f wgs.txt --summary_genes qc.txt \
  -t 20,30 --mode summary -o sample02.summary.json
```

With the same `qc.txt`, this checks BRCA1 and marks BRCA2 as `skipped_partial`.
A requested gene absent from the WGS filter is reported as `missing_gene`.
The thresholds in both examples are illustrative. The default is **500×**
for both workflows.

## Input formats

Choose exactly one source, `--design_bed` (`-d`) or `--gene_filter` (`-f`).
Gene lists are whitespace-delimited text files without headers. Match gene
symbols exactly to the GTF. Blank lines and comments starting with `#` are ignored.

| Input | Format and purpose |
| --- | --- |
| `--gtf` | GTF records tagged `MANE_Select` with `gene_name` and `transcript_id`. CDS and exon records need `exon_number`. Each gene must map to a single MANE Select transcript. |
| `--design_bed` | The first three columns are chromosome, start, and end in 0-based, half-open coordinates. Identical intervals count once. |
| `--gene_filter` | One WGS gene per line, optionally followed by `full` (default) or `partial`. |
| `--summary_genes` | One gene per line to assess for QC. Required unless running `--mode full` without QC. |
| `--probe_check_genes` | One panel gene per line. Each must also appear in `--summary_genes` or QC fails with `not_in_selection`. |
| `--caveat_genes` | Panel genes exempt from CDS QC. Accepts the same flags as `--gene_filter`, with `partial` as the default. Probe checks still apply. |

Use `--sex F` to skip QC for genes on Y or chrY. With `--sex M` or no
`--sex` argument, Y genes remain eligible.

## Report modes

| `--mode` | What the report includes |
| --- | --- |
| `selected` (default) | Requested QC genes and the intervals measured for their checks. |
| `summary` | Requested QC genes and their aggregate metrics, without interval arrays. |
| `full` | CDS, exon, and probe intervals for requested genes, plus other MANE Select genes matching the panel probes or WGS filter. Extra genes do not expand QC. |

For investigation without QC, use `--mode full` and omit `--summary_genes`,
`--probe_check_genes`, and `--summary_output`.

The default output is `<sample_id>.cov.json`. Use `-o` to change it or
`--summary_output` to write a second, compact report to a different path.
Reports use 0-based, half-open coordinates and record software versions and
input file hashes for the annotation, design, and gene lists. Use `--reference`,
`--annotation-version`, and, for panels, `--design-id` to label the inputs.

## Interpret QC results

**Read `summary.passed` to determine the QC outcome.** The script can exit
successfully even when QC fails. The value is `true` when all assessed checks
pass, `false` when any failure is recorded, and `null` when there are no
assessed checks or failures.

- **CDS** uses the length-weighted mean depth across all CDS intervals.
  `cds.breadth` separately reports the number and percentage of bases meeting
  each threshold and lists exons with any bases below it. A gene can pass
  mean-depth QC with less than 100% breadth.
- **Probes** must each meet the threshold based on their individual mean depth.
  The tool matches probes that overlap the transcript span extended by 1,000 bp
  on each side. A requested probe check with no matches fails with `no_probes`.
- **Thresholds** apply to both checks. With `-t 200,500`, a mean depth of 350×
  passes at 200× and fails at 500×, so overall QC fails. See `summary.checks`
  for counts at each threshold and `summary.failures` for the affected genes,
  checks, and reasons.
