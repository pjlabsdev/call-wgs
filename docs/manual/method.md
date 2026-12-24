# Method

After the model of GATK HaplotypeCaller, rewritten in Rust and extended:

1. **Reads:** duplicates, secondary and failed records and reads of mapping quality below 5 are left out;
   overlapping mates count once;
   the base quality is capped by the mapping quality.
2. **Candidates:** differences to the reference in the alignments. Candidates close to each other,
   or in the same tandem repeat, form a cluster.
3. **Assembly:** a local de Bruijn graph of each cluster where the alignments disagree gives the
   haplotypes, with longer k-mers where short ones run in circles.
4. **Pair-HMM:** likelihood of every read given every haplotype, banded, eight haplotypes at a time;
   gap costs follow the length of the repeat.
5. **Genotypes:** diploid genotypes per site from the haplotype likelihoods. An indel that only reads of one
   strand show, against many reads of the other, is rejected (FILTER Strand); an SNV like that is left to the learned models.
6. **Learned models:** two sets of decision trees, trained on HG002 (chr15 to chr22) and on chr20
   of HG001 and HG005, reject false calls (FILTER ML) and check the genotype.
7. **Output:** calls are put in genome order across the borders of the work units, and a variant
   found twice is written once.

Every step has a [switch](switches.md). The measurements behind each are in the
[changelog](../../CHANGELOG.md).
