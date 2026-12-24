# call-wgs cnv: copy numbers

```
call-wgs cnv --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.cnv.vcf.gz [--region chr20]... [--threads N] [--sample NAME]
```

Deletions and duplications of 2,000 bases or more from the read depth, also where the breakpoints
lie in repeats and [sv](sv.md) sees no read across them. Options, exit codes and written files are
those of [call](call.md). Regions are taken as whole chromosomes; chrM is left out. The autosomes
are the measure of two copies, so a run on a single X or Y says nothing.

## Method

1. **Counts:** reads that start in windows of 100 bases, apart for clear (mapping quality 20 or
   more) and unclear mapping; without duplicates and secondary pieces.
2. **Bins** of 500 bases. Bins with unknown bases, or with many unclear reads (more than 30 % of the reads of a typical bin), do not count for
   deletions. For duplications they do: the reads of an additional copy spread over all copies of a
   repeat.
3. **GC correction:** each bin is divided by the median of the autosomal bins with its GC content.
4. **Segments:** a hidden Markov model with the copy numbers 0 to 6. The copies expected on X and Y
   are those of the sample (median depth against the autosomes); in the pseudoautosomal regions of X, those of X and Y together.
   Pieces of a duplication with small gaps between them are joined.
5. **Ends** are moved to the window of 100 bases where the counts change best.

## The VCF

`<DEL>` and `<DUP>`, with FILTER `PASS`, `NoReads` (1,000,000 bases or more without reads: not in the data), `Short` (below 2,000 bases), `Repeats` (more than half of the
bins left out, or more than 5 % of the reads map to several places; duplications of quality
600 or more pass all the same) or `LowQual` (depth fits no whole number, or hardly better than the normal one).

| Field | Meaning |
|---|---|
| `SVTYPE`, `SVLEN`, `END`, `IMPRECISE` | kind, length, last base; the ends are accurate to 100 to 500 bases |
| `BINS`, `GAPS`, `UNCLEAR` | bins that count, fraction left out, fraction of reads with unclear mapping |
| `GT:CN:NC:CNF` | genotype (`./1` where the copies do not tell the alleles), copy number, copies expected, copies as measured |

The flag `UNSURE` marks passed calls that are not certain: every duplication (two of three in HG002 were not in the
truth), and deletions with QUAL below 150, most of them shorter than 5,000 bases.

## PREFIX.cnv.json

Schema `genome.cnv.v1`. `tool` to `vcf` as in [output](output.md), and:

| Field | Meaning |
|---|---|
| `records`, `pass`, `filtered` | segments written, passed, rejected |
| `deletion`, `duplication` | `n`, `unsure` (with the flag `UNSURE`), `bases`, `sizes` (number per length class) |
| `size_from` | lower ends of the length classes |
| `reads`, `bin`, `reads_per_bin`, `noise` | reads counted, bases per bin, reads per bin at two copies, spread of a bin relative to that |
| `copies_x`, `copies_y`, `ploidy_x`, `ploidy_y` | copies of X and Y as measured and rounded (null without the chromosome) |
| `without_reads`, `contigs_without_reads` | fraction of the bins with known bases that no read starts in (without Y), chromosomes without any read; above 0.05 the quality in the report is not met |
| `longest` | 20 that passed: the longest sure ones, then the longest unsure ones, 10 each unless one group has fewer: `copies`, `normal`, `measured`, `unsure` |
| `contigs` | per chromosome: `deletion`, `duplication`, `profile` (median copies of every million bases) |

## Limits

In segmental duplications the reads spread over the copies: a change there is often missed, or
shown at another copy than the true one. Of the duplications shown, two of three are not in the truth. Mosaic changes are not looked for.
Measured against the truth: [numbers](../../validation/results/cnv_hg002.tsv),
[commands](../../validation/README.md).
