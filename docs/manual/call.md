# Running call-wgs

This page is about SNVs and small indels. The commands for [structural variants](sv.md) and
[copy numbers](cnv.md) take the same options (without `--chunk`) and write the same set of files.

```
call-wgs call --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.vcf.gz [options]
call-wgs faidx REF.fa
call-wgs --version
```

| Option | Meaning |
|---|---|
| `--bam`, `-i` | reads aligned to the reference, sorted by position, duplicates marked, with index next to the file (.bai, .csi or .crai) |
| `--ref`, `-r` | the FASTA the reads were aligned to, with .fai (`call-wgs faidx REF.fa` writes it) |
| `--out`, `-o` | `PREFIX.vcf.gz` (BGZF with a Tabix index) or `PREFIX.vcf` (text) |
| `--region` | `chr20` or `chr20:1000000-2000000`, may be repeated; regions are put in reference order and joined where they overlap. Default: chromosomes 1 to 22, X, Y and M |
| `--threads`, `-t` | default: all cores. The variants do not depend on it |
| `--sample` | sample name; default: SM of the first @RG line, else SAMPLE |
| `--chunk` | bases per unit of work, default 250000 |

A CRAM gives the same variants as the BAM it was made from, but takes longer to read.

Written files: `PREFIX.vcf.gz` and `.tbi`, `PREFIX.lowdepth.bed.gz` and `.tbi` (places with too few
reads to rule out a variant), `PREFIX.json` ([output](output.md)),
`PREFIX.report.json` and `PREFIX.html` ([report](report.md)), `PREFIX.log.jsonl` and
`PREFIX.log.txt` ([log](log.md)). The VCF is written as `PREFIX.vcf.gz.tmp` and renamed at the end,
so a file under its final name is complete.

Exit code: 0 finished, 1 error, 2 wrong command line; every error has a [code](errors.md).
