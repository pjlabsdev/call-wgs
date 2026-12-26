# Switches

Every step of the method is an environment variable. The defaults are the measured state; the numbers
behind each are in the [changelog](../../CHANGELOG.md). The run log lists all of them.

| Variable | Default | Effect |
|---|---|---|
| `CALLWGS_TRIM` | 40 | reads are scored only over the cluster plus this many bases (more in tandem repeats) |
| `CALLWGS_MATE_CAP` | 22 | highest base quality of each of two overlapping mates that agree |
| `CALLWGS_GT_CAP` | 1.5 | at an SNV, one read argues at most this much (log10) against an allele when the genotype is chosen |
| `CALLWGS_SUPP` | 0 | `1`: also use the supplementary pieces of split reads |
| `CALLWGS_FAST` | 1 | `0`: reads with substitutions only and outside repeats also go through the pair-HMM |
| `CALLWGS_MQ_CAP` | 1 | `0`: do not cap the evidence of a read by its mapping quality |
| `CALLWGS_ASM_SKIP` | 1 | `0`: also assemble clusters of SNVs without gaps or clips |
| `CALLWGS_CLUSTER_SPAN` | 300 | longest cluster in bases, from its first candidate |
| `CALLWGS_PER_START` | 50 | most reads that begin at the same base |
| `CALLWGS_SPLIT_12` | 1 | `0`: two alleles whose events sit at different positions stay one record instead of one record per event (as GATK writes them) |
| `CALLWGS_SPLIT_PARTS` | 1 | `0`: events apart from each other stay in one long record when two alleles share one of them |
| `CALLWGS_SAME_SEQ` | 1 | of haplotypes with the same sequence only the one with the simplest events is compared with the reads; `0`: all of them, so that two spellings of one variant can cancel each other |
| `CALLWGS_HP_STUTTER` | 1 | `0`: in homopolymers from 14 bases one read may argue without the limit of the measured slippage rate |
| `CALLWGS_TRACT_JOIN` | 1 | `0`: an indel does not pull the candidates of its repeat into its cluster |
| `CALLWGS_TRIM_DUP` | 1 | `0`: the window of an indel ends before a repeated copy of its sequence |
| `CALLWGS_ASM_KMORE` | 1 | `0`: assembly with k up to 55 only |
| `CALLWGS_CAND_AF` | 0.1 | smallest fraction of fragments for an SNV candidate |
| `CALLWGS_STRAND_ML` | 2 | variants that only reads of one strand show, against many reads of the other: `0`: rejected, `1`: judged by the learned models, `2`: only SNVs judged, indels rejected |
| `CALLWGS_STRAND_KEEP` | 1 | what `CALLWGS_STRAND_ML` rejects is written with FILTER `Strand`; `0`: no record |
| `CALLWGS_STRAND2_OFF` | 1 | `0`: strand filter also for the alleles of a 1/2 site |
| `CALLWGS_HMM8` | 1 | `0`: one haplotype at a time (same result, slower) |
| `CALLWGS_BAND` | 16 | half width of the pair-HMM band |
| `CALLWGS_MAX_DEPTH` | 100 | most reads used per cluster |
| `CALLWGS_DOWNSAMPLE` | 200 | a chunk with more than twice this mean depth (chrM) is called from a random part of its pairs, about this depth |
| `CALLWGS_MIN_MAPQ` | 5 | smallest mapping quality of a read; before the models 3 it was 20 |
| `CALLWGS_MODEL` | 3 | learned model that rejects false calls; `2`: the one before, `0`: none |
| `CALLWGS_GT_MODEL` | 3 | learned model that checks the genotype; `2`: the one before, `0`: none |
| `CALLWGS_DEPTH_MODEL` | 1 | samples below a mean depth of 37 are judged by models that also learned from halved reads, below 27 by them alone; `0`: the same models for every depth |
| `CALLWGS_SV_SURE` | 0.965 | `sv`: passed calls whose variant or genotype is less probable, and kinds no model learned, get the flag `UNSURE`; `0`: no flag |
| `CALLWGS_SV_SHARE_P` | 0.005 | `sv`: a heterozygous call is `UNSURE` as well when so few fragments carry it would be less probable than this if each allele gave half; `0`: off |
| `CALLWGS_CNV_SURE` | 150 | `cnv`: every duplication and deletions below this quality get the flag `UNSURE`; `0`: no flag |
| `CALLWGS_SHARE_P` | 0.005 | a heterozygous SNV gets `UNSURE;DOUBT=SHARE` when so few reads with it have less than this probability; `0`: off |
| `CALLWGS_SHARE_REF_P` | 0.001 | a heterozygous call gets `UNSURE;DOUBT=SHARE` when so few reads with the reference allele have less than this probability; `0`: off |
| `CALLWGS_SURE_GQ` | 20 | a call with a lower `GQ` gets `UNSURE;DOUBT=GQ`, also when the models hold it for certain; `0`: off |
| `CALLWGS_HIGH_DEPTH` | 4 | a call on more reads than the mean depth and this many standard deviations gets `UNSURE;DOUBT=DEPTH`; `0`: off |
| `CALLWGS_FEW_P` | 0.0005 | a homozygous call gets `UNSURE;DOUBT=FEW` while a second allele could stay unseen with more than this probability (needs 11 reads); `0`: off |
| `CALLWGS_COPIES` | 1 | the copies of X and Y are read from the depth; where there is one (also chrM), a call with two alleles gets `UNSURE;DOUBT=COPIES`; `0`: two copies everywhere |
| `CALLWGS_OTHER_LEN` | 0.2 | an indel gets `UNSURE;DOUBT=LENGTH` when this share of the reads (3 or more) shows one other length than the genotype; `0`: off |
| `CALLWGS_NEAR` | 10 | a call within so many bases of an unsure indel gets `UNSURE;DOUBT=NEAR`; `0`: off |
| `CALLWGS_MISFIT` | 0.25 | an SNV gets `UNSURE;DOUBT=MISFIT` when this share of its reads shows differences within 50 bases that no call explains; `0`: off |
| `CALLWGS_SURE` | 0.995 | passed calls below this probability get the flag `UNSURE`; `0`: no flag and no probabilities |
| `CALLWGS_LOW_DEPTH` | 10 | places with fewer usable reads are listed in PREFIX.lowdepth.bed.gz; `0`: no list. The variants do not depend on it |
| `CALLWGS_KEEP12` | 1 | `0`: the capped choice of the genotype may fold two different alleles into one, also where the full evidence favours two |
| `CALLWGS_SW_BAND` | 32 | band of the haplotype alignment; falls back to the full matrix at its edge (same result) |
| `CALLWGS_GCIO_BAM` | 1 | `0`: read BAM with noodles instead of gc-io (same result, slower) |
| `CALLWGS_READ_RETRY` | 5 | after a read error of the disk, open the file again and go on at the same record, up to this many times (waits of 1, 2, 5, 10 and 30 s, also when the file is missing or shorter than at the start; damaged content twice more, after 5 and 10 s). Every try is in the run log. `0`: stop at the first error |
| `CALLWGS_CONFLICT_SNV` | 1 | an SNV with as many fragments as `CALLWGS_CONFLICT_SEQ` asks for stays a candidate under an assembled deletion; where it is called, the calls of its cluster get `UNSURE;DOUBT=OVERLAP`; `0`: it is dropped |
| `CALLWGS_CONFLICT_SEQ` | 3 | fragments an allele needs to stay a candidate when the assembly at the same place holds only another sequence |
| `CALLWGS_CL_REST` | 20 | SNVs beyond the five best supported candidates of a cluster are judged as a cluster of their own, unless an indel is called within 60 bases or there are more than this many of them (satellites of the centromeres; those are dropped without a record); `0`: all dropped |
| `CALLWGS_CLIP_TRIGGER` | 3 | reads soft-clipped within 10 bases of each other that open a cluster for the assembly, for long insertions |
| `CALLWGS_DEDUP` | 1 | `0`: a variant found by two clusters is written twice |
| `CALLWGS_PRIOR12_SUP` | 3 | reads each of two different alleles needs, so that the site gets the prior of a homozygous one |
| `CALLWGS_FLIP_MARGIN` | 10 | the genotype model does not overturn an indel genotype that the reads favour by more than this (log10) |
| `CALLWGS_CLIP_NEAR` | 5 | such clips count only without another candidate within this many bases |
| `CALLWGS_SV_MIN` | 0.6 | `sv`: smallest probability of the learned model for PASS |
| `CALLWGS_SV_WIDE` | 1 | `sv`: `0`: the other end is only looked for within 20,000 bases, not at the places the pairs point to |
| `CALLWGS_SV_CROWD` | 12 | `sv`: more calls than this within 50,000 bases on either side get the filter Crowded; `0`: no such filter |
| `CALLWGS_SV_WHOLE` | 1 | `sv`: large duplications and deletions above 50,000 bases need the read depth of their kind over the whole stretch (median of all windows of 1,000 bases against the rest of the chromosome); `0`: only at eight places |
| `CALLWGS_SV_BOTH` | 1 | `sv`: the contigs from both sides of an insertion are laid together, and one with an unknown middle is written as `<INS>`, judged by the models v3; `0`: only insertions that one contig crosses, models v2 (with `CALLWGS_SV_SURE=0.95` as before) |
| `CALLWGS_SV_SPAN` | 1 | `sv`: `0`: no search for variants that lie inside single reads |
| `CALLWGS_SV_SPLIT` | 1 | `sv`: `0`: a replaced stretch counts only with its change of length |
| `CALLWGS_SV_MODEL`, `CALLWGS_SV_GT_MODEL` | 1 | `sv`: learned models for real or false and for the genotype; `0`: none, or a file |
| `CALLWGS_CNV_SWITCH` | 20 | `cnv`: cost of leaving the normal copy number (natural logarithm); lower finds more and more false ones |
| `CALLWGS_CNV_MIN_LEN` | 2000 | `cnv`: shorter segments get the filter Short |
| `CALLWGS_CNV_UNCLEAR` | 0.05 | `cnv`: segments with a larger fraction of reads below mapping quality 20 get the filter Repeats |
| `CALLWGS_CNV_REPEAT_QUAL` | 600 | `cnv`: a duplication with many unclear reads passes from this quality on |
| `CALLWGS_CNV_JOIN` | 1 | `cnv`: pieces of a duplication are joined when the gap is at most this part of the shorter one |
| `CALLWGS_CNV_EMPTY` | 1000000 | `cnv`: from this length on a stretch without reads gets the filter NoReads instead of being a deletion |
| `CALLWGS_CNV_COUNTS` | off | `cnv`: read the counts from a text file (contig, window of 100 bases, clear, unclear) instead of the alignments |
| `CALLWGS_DEFAULTS` | on | `0`: start from the bare method of brca12-wgs 2.0; only variables that are set count |
| `CALLWGS_SORT_OUT` | on | `0` (with `CALLWGS_DEDUP=0`): records in the order of the work units, as before |
| `CALLWGS_FEATURES` | off | `1`: write every candidate with the features of the learned models (for [validate](validate.md)) |
| `CALLWGS_PROFILE` | off | set: time per step on standard error |
| `CALLWGS_QUIET` | off | set: no progress on standard error |
| `CALL_WGS_LANG` | from `LANG` | first language of the page PREFIX.html (`de` or `en`) |
