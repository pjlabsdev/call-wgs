# call-wgs sv: structural variants

```
call-wgs sv --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.sv.vcf.gz [--region chr20[:start-end]]... [--threads N] [--sample NAME]
```

Deletions, insertions and duplications of 50 bases or more and inversions, from short reads with
paired ends. Options, exit codes and written files are those of [call](call.md); the prefix here is
`PREFIX.sv`. Default: chromosomes 1 to 22, X and Y. chrM is left out unless it is given as region.

## Method

1. **Breakpoints:** places where reads are cut off (soft clips) or carry long gaps.
   Reads whose two ends fit the reference at a distance that differs from their length show a
   variant inside a single read, as in short tandem repeats.
2. **Extension:** from every breakpoint the sequence is continued with the reads there and their
   mates, also mates that are mapped elsewhere, until it joins the reference again: near by, or at
   the places the pairs point to, on both strands. That gives the variant with its exact sequence.
   Where it does not, as in most insertions longer than a fragment, the contigs from the left and the
   right side are laid together: by their overlap or, in the copies of mobile elements, by the run of A
   or T at the end (its length is then not exact). Without either the insertion is written with both
   ends and an unknown middle, unless an inversion or another event found from both ends explains the place.
3. **Genotype:** every fragment is set against both haplotypes. Only reads that cross a breakpoint
   count, so reads of another copy of a repeat do not.
4. **Learned models:** decision trees trained on HG002 (chr17 to chr20) tell real from false calls
   (FILTER LowQual) and check the genotype.
   A stretch replaced by a sequence that does not resemble it, both of 50 bases or more, is written
   as a deletion and an insertion at one place, as in the truth sets.
5. **One call per event:** descriptions of the same event are joined to the best one.

Inversions, duplications given as `<DUP>` and deletions above 50,000 bases hardly occur in the truth
sets, so nothing is learned for them. They pass by fixed rules: both breakpoints of an inversion
found (else `OneSide`), read depth that fits the kind, both at eight places and over the whole stretch
against the rest of the chromosome (else `Depth`), at least 5 fragments, clear
mapping and fragments that on the whole speak for the event (else `LowQual`).

More than 12 calls within 50,000 bases on either side get the FILTER `Crowded`: in the satellites of
the centromeres every few hundred bases differ from the reference.

## The VCF

Deletions, insertions and short duplications are written with their sequence; others as `<DUP>` or
`<INV>`. `<INS>` is an insertion of which only the first and the last bases are known: it has no `SVLEN`.

| Field | Meaning |
|---|---|
| `SVTYPE`, `SVLEN`, `END` | kind, length (negative for deletions), last base |
| `LEFTSEQ`, `RIGHTSEQ` | only with `<INS>`: first and last bases as assembled |
| `QUAL` | phred value of the probability that the call is false |
| `GT:GQ:AD` | genotype, its quality, fragments without and with the variant |

`PG` is the probability that the genotype is right. The flag `UNSURE` marks passed calls whose variant (QUAL) or
genotype is less than 96.5 % probable, heterozygous calls that far fewer than half of the fragments carry
(`CALLWGS_SV_SHARE_P`), and all inversions, duplications of 5,000 bases or more and deletions above
50,000 bases: they pass by rules that no truth set has confirmed.

## PREFIX.sv.json

Schema `genome.sv.v1`. `tool` to `vcf` as in [output](output.md), and:

| Field | Meaning |
|---|---|
| `records`, `pass`, `filtered` | records written, passed, rejected |
| `deletion`, `insertion`, `duplication`, `inversion` | `n`, `unsure` (with the flag `UNSURE`), `open` (insertions with an unknown middle), `het`, `hom`, `sizes` (number per length class; `open` ones by their assembled bases) |
| `size_from` | lower ends of the length classes |
| `longest` | 50 that passed: the longest sure ones, then the longest unsure ones (`unsure`), 25 each unless one group has fewer. `open`: an insertion with an unknown middle, `length` is null. `p`: probability by the learned model, null for kinds judged by rules |
| `contigs` | numbers per chromosome |
| `depth`, `library` | mean depth; median and spread of the fragment length |
| `breakpoints`, `candidates`, `threshold` | places looked at, assembled variants, smallest probability for PASS |

## What it finds

HG002 at 35x, chr12, 13 and 14, none of them used for training, measured for the second time, against the T2T-Q100 truth v0.9 with truvari
([numbers](../../validation/results/sv_hg002.tsv), [commands](../../validation/README.md)): 35 % of
the truth, against 22 % with Manta, at a precision of 86 and 84 %. On top come insertions with an unknown
middle, which truvari does not count: 100 real and 4 false ones, 78 and 4 with Manta. Most of the truth is length changes in
tandem repeats longer than a read; short reads show few of them. A variant that is missing here is not excluded.
