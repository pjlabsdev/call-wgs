# call-wgs sv: structural variants

```
call-wgs sv --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.sv.vcf.gz [--region chr20[:start-end]]... [--threads N] [--sample NAME]
```

Deletions, insertions and duplications of 50 bases or more and inversions, from short reads with
paired ends. Options, exit codes and written files are those of [call](call.md); the prefix here is
`PREFIX.sv`. Default: chromosomes 1 to 22, X and Y. chrM is left out unless it is given as region.

## Method

1. **Breakpoints:** places where reads are cut off (soft clips) or carry long gaps.
2. **Extension:** from every breakpoint the sequence is continued with the reads there and their
   mates, also mates that are mapped elsewhere, until it joins the reference again: near by, or at
   the places the pairs point to, on both strands. That gives the variant with its exact sequence.
3. **Genotype:** every fragment is set against both haplotypes. Only reads that cross a breakpoint
   count, so reads of another copy of a repeat do not.
4. **Learned models:** decision trees trained on HG002 (chr17 to chr20) tell real from false calls
   (FILTER LowQual) and check the genotype.
5. **One call per event:** descriptions of the same event are joined to the best one.

Inversions, duplications given as `<DUP>` and deletions above 50,000 bases hardly occur in the truth
sets, so nothing is learned for them. They pass by fixed rules: both breakpoints of an inversion
found (else `OneSide`), read depth that fits the kind (else `Depth`), at least 5 fragments and
clear mapping (else `LowQual`).

More than 12 calls within 50,000 bases on either side get the FILTER `Crowded`: in the satellites of
the centromeres every few hundred bases differ from the reference.

## The VCF

Deletions, insertions and short duplications are written with their sequence; others as `<DUP>` or
`<INV>`.

| Field | Meaning |
|---|---|
| `SVTYPE`, `SVLEN`, `END` | kind, length (negative for deletions), last base |
| `QUAL` | phred value of the probability that the call is false |
| `GT:GQ:AD` | genotype, its quality, fragments without and with the variant |

## PREFIX.sv.json

Schema `genome.sv.v1`. `tool` to `vcf` as in [output](output.md), and:

| Field | Meaning |
|---|---|
| `records`, `pass`, `filtered` | records written, passed, rejected |
| `deletion`, `insertion`, `duplication`, `inversion` | `n`, `het`, `hom`, `sizes` (number per length class) |
| `size_from` | lower ends of the length classes |
| `longest` | the 50 longest that passed |
| `contigs` | numbers per chromosome |
| `depth`, `library` | mean depth; median and spread of the fragment length |
| `breakpoints`, `candidates`, `threshold` | places looked at, assembled variants, smallest probability for PASS |

## What it finds

HG002 at 35x, chr15, 16, 21 and 22, against the T2T-Q100 truth v0.9 with truvari
([numbers](../../validation/results/sv_hg002.tsv), [commands](../../validation/README.md)): 25 % of
the truth, against 18 % with Manta, at a higher precision. Most of the truth is length changes in
tandem repeats longer than a read, and insertions longer than a fragment; short reads show few of
them. A variant that is missing here is not excluded.
