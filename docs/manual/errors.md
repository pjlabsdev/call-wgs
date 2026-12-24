# Error codes

A run that fails ends with one of these codes, on standard error and as the last event of the run log
([log](log.md)). The exit code is 1, or 2 for a wrong command line (CW-E001).

## CW-E001

**What:** wrong command line.

**Cause:** an option is missing, unknown or has no valid value.

**What to do:** run call-wgs without arguments to see the usage lines.

## CW-E010

**What:** input file not found.

**Cause:** the BAM, CRAM or reference path does not exist.

**What to do:** check the path; paths with spaces must be quoted.

## CW-E011

**What:** input file empty.

**Cause:** a file of size 0, often an interrupted download or copy.

**What to do:** copy or download the file again.

## CW-E012

**What:** input is a folder.

**Cause:** a folder was given where a file is expected.

**What to do:** give the file inside the folder.

## CW-E013

**What:** index of the BAM or CRAM missing.

**Cause:** regions are read through the index (.bai, .csi or .crai), which must lie next to the file.

**What to do:** create it with: samtools index FILE.

## CW-E014

**What:** input damaged.

**Cause:** the BAM or CRAM file is not valid or ends early (truncated download, failing disk), or it is not sorted by position.

**What to do:** check the file with samtools quickcheck and copy it again.

## CW-E015

**What:** index of the reference missing.

**Cause:** the reference FASTA has no .fai next to it.

**What to do:** create it with: call-wgs faidx REF.fa.

## CW-E016

**What:** reference does not fit the reads.

**Cause:** no contig of the reference has the name and length of a contig in the BAM or CRAM header, or a contig with the same name has another length.

**What to do:** give the FASTA the reads were aligned to.

## CW-E017

**What:** region not valid.

**Cause:** --region names a contig that is not in the reference, or the range is not start-end.

**What to do:** write it as chr20 or chr20:1000000-2000000, with the names of the reference.

## CW-E018

**What:** no reads in the regions.

**Cause:** the file holds no usable reads there: wrong file, wrong region, or a file cut to other regions.

**What to do:** check the file with samtools idxstats and the regions given.

## CW-E020

**What:** results cannot be written.

**Cause:** the output folder does not exist or is read-only, or the disk is full.

**What to do:** choose a writable folder with free space for --out.

## CW-E021

**What:** result file unreadable.

**Cause:** the JSON or log given to call-wgs html, report or diag is missing or not from call-wgs.

**What to do:** give the PREFIX.json written by a run.

## CW-E099

**What:** internal error.

**Cause:** a state the program does not expect (a bug).

**What to do:** send the diagnostic package (call-wgs diag PREFIX) with a description to the issue tracker.
