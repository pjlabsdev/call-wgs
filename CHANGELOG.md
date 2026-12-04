# Changelog

## Unreleased

- Grundgerüst: Rust-Crate, CI für macOS, Linux und Windows, Lizenz, Zitierangaben.
- `call-wgs call`: SNVs und kleine Indels aus BAM/CRAM in einem Lauf, Kern aus dem Caller von brca12-wgs 2.0 (Kandidaten aus den Alignments, lokale De-Bruijn-Assemblierung, Pair-HMM, diploide Genotypen, GATK-Hartfilter QD/FS). Genomweit in Fenstern, über alle Kerne.
- Pair-HMM auf Antidiagonalen, einfach genau mit doppelt genauer Wiederholung wie GATK, AVX2 zur Laufzeit. Ausgabe byte-gleich zum zeilenweisen HMM.
- Schalter (Vorgabe aus, Messungen HG002 chr20:10–15 Mb gegen GIAB v4.2.1):
  - `CALLWGS_TRIM=40`: Reads nur im Fenster um den Cluster bewerten. Laufzeit 342 → 92 s, 1 Indel weniger richtig.
  - `CALLWGS_MATE_CAP=22`: überlappende, übereinstimmende Mates je Base höchstens Q22 (wie GATK). SNV-FP 22 → 16.
  - `CALLWGS_GT_CAP=1.5`: an SNV-Stellen spricht ein Read bei der Wahl 0/1 oder 1/1 höchstens 1,5 log10 gegen ein Allel. SNV-FP 16 → 11, FN 57 → 51.
  - `CALLWGS_SUPP=0`: supplementäre Teilstücke weglassen. Indel TP +1, FP −1.
  - `CALLWGS_FAST=1`: lückenloser Schnellweg für reine SNV-Cluster. Ergebnis gleich, Pair-HMM 213 → 141 s.
  - `CALLWGS_MQ_CAP=1`: ein Read spricht höchstens MAPQ/10 log10 gegen ein Allel. Indel-FP 16 → 13.
  - `CALLWGS_ASM_SKIP=1`: SNV-Cluster ohne Lücken oder Clips nicht assemblieren. Ergebnis gleich, Assemblierung 60 → 40 s.
  - `CALLWGS_READ_HAPS=1` (Versuch): Haplotypen nur aus in Reads gesehenen Kombinationen. Pair-HMM 142 → 84 s, aber SNV TP −4; bleibt aus.
