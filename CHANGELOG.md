# Changelog

## Unreleased
- `CALLWGS_KEEP12=1`: Favorisieren die ungekappten Likelihoods zwei verschiedene Allele (1/2), faltet die Stotter-Kappung sie nicht mehr auf ein Allel zusammen. chr20 mit beiden Modellen, Indel FN+FP: HG003 207→180, HG004 266→231, HG002 191→179; Q100 HG002 Indel F1 0,9291→0,9305; SNV gleich.
- Gelerntes Ruf-Modell (`CALLWGS_MODEL=1`, Schwelle `CALLWGS_MODEL_THR`, 0,4) und Genotyp-Modell (`CALLWGS_GT_MODEL=1`, `CALLWGS_GT_THR`, 0,5): Gradient Boosting (`src/gbdt.rs`) über 27 Merkmale je Stelle, trainiert mit `call-wgs-validate train` auf HG002 chr20 (GIAB v4.2.1). Geprüft auf HG003/HG004 chr20 (FN+FP, beide Modelle): SNV 916→472 / 861→509, Indel 251→207 / 323→266. Modelle in `models/`.
- `call-wgs-validate label` braucht `--fp-squash`: Stellen außerhalb der Benchmark-Bereiche bekommen keine Beschriftung.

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
  - `CALLWGS_CLUSTER_SPAN=300`: ein Cluster reicht höchstens 300 bp ab seinem ersten Kandidaten. Nötig in den Satelliten um das Zentromer (Fenster dort > 10 min).
  - `CALLWGS_PER_START=50`: höchstens 50 Reads je Startposition.
  - `CALLWGS_SPLIT_12=1`: trennbare 1/2-Stellen als einzelne Ereignisse schreiben, ein SNV in der Deletion des anderen Allels mit ALT `X,*` (wie GATK und Q100).
  - Ganz chr20 HG002 mit allen Schaltern oben: SNV F1 0,9939 (GATK 0,9922), Indel 0,9854 (GATK 0,9907) gegen v4.2.1; 25:54 min statt 46 min.
  - `CALLWGS_BAND=B`: Pair-HMM nur in einem Band um die Diagonale des Reads (Breite B + Indel-Längen des Clusters + Lücken des Reads), Startwahrscheinlichkeit 1/m wie im vollen HMM. 5 Mb: B=16 und B=32 alle Rufe und Genotypen gleich (nur 34 QUAL-Werte anders). Satellitenfenster chr20:29,50–29,52 Mb: 87 → 23 s (B=16), dort 69 Rufe anders (ohne Wahrheit). Ganz-chr20-Messung offen.
  - `CALLWGS_HP_STUTTER=1`: an zweiallelischen Indel-Stellen in Homopolymeren ab 14 bp spricht ein Read bei der Wahl 0/1 oder 1/1 höchstens −log10 s(L) gegen ein Allel, s(L) = min(0,25; 0,002·e^(0,17·L)), geschätzt aus HG002 chr20 (Referenz-Reads an wahren 1/1-Stellen: Median 3 % bei 16–19 bp, 6 % bei 20–23, 17 % ab 24). 5 Mb: v4.2.1 gleich, Q100 Indel F1 0,9357 → 0,9425 (TP +10, FP −11; GATK 0,9400). Auf mehrallelige Stellen angewandt war es schlechter (0,9346).
- `--out OUT.vcf.gz`: BGZF mit Tabix-Index über gc-io (fester Commit 8047c05 auf main). Inhalt gleich der Textausgabe, Tabix-Abfragen gleich wie mit bgzip/tabix 1.25. Ausgabe erst unter `OUT.tmp`, dann umbenannt. Für gc-io gelten dessen feste Versionen von flate2, memchr und crc32fast; die Ausgabe von call-wgs bleibt byte-gleich.
  - `CALLWGS_TRACT_JOIN=1`: ein Indel zieht Kandidaten bis zum Ende seines Repeat-Trakts (Einheit 1–6) in denselben Cluster, nicht nur 40 bp. 5 Mb (10–15 Mb): HG002 v4.2.1 Indel F1 0,9882 → 0,9896, Q100 Indel 0,9425 → 0,9438 (SNV-FP +1); Prüfsatz HG003 Indel 0,9905 → 0,9910, SNV 0,9932 → 0,9934; HG004 gleich.
  - `CALLWGS_TRIM_DUP=1`: das Bewertungsfenster reicht auch über die Strecke, in der sich die Sequenz eines Indels wiederholt (Duplikationen mit langen Einheiten, die `tract_len` mit Einheit ≤ 4 nicht sieht). 5 Mb: HG002 v4.2.1 gleich, Q100 Indel 0,9438 → 0,9445; HG003 Indel 0,9910 → 0,9919; HG004 0,9837 → 0,9846.
  - `CALLWGS_ASM_KMORE=1`: die Assemblierung versucht nach k = 25–55 auch 65, 75 und 85, wenn kleinere k Zyklen geben (VNTRs mit langen Einheiten; lange Insertionen und Deletionen wurden dort als SNV-Reihen gerufen). 5 Mb: HG002 v4.2.1 Indel 0,9896 → 0,9901, Q100 SNV 0,9889 → 0,9893, Indel 0,9445 → 0,9465; HG003 und HG004 gleich.
  - `CALLWGS_ASM_CLIPS=1` (Versuch): lange Soft-Clips in die Assemblierung nehmen; an den geprüften Stellen ohne Wirkung, nicht gemessen.
  - `CALLWGS_STRAND2_OFF=1`: Zwei-Allel-Strangfilter aus (HG002 chr20:5929792, wahres 1/2 −1/−3 in T13, das −3-Allel nur auf Vorwärts-Reads). 5 Mb ohne Wirkung; ganz chr20 HG002 Q100 Indel TP +2, FP −7 (SNV-FP +1), v4.2.1 gleich; HG003 Indel TP +1, FP −1.
  - `CALLWGS_CAND_AF=0.1`: SNV-Kandidaten unter 10 % der überdeckenden Fragmente öffnen keinen Cluster und bilden keine Haplotypen, außer innerhalb 60 bp eines Indel-Kandidaten (ohne diese Ausnahme kippten homozygote Homopolymer-Deletionen zu 0/1, Q100 Indel 0,9465 → 0,9438). 5 Mb HG002: Laufzeit 32 → 23 s, Pair-HMM 27,5 → 17,4 s, v4.2.1 gleich, Q100 SNV gleich, Indel 0,9465 → 0,9458 (TP −1, FP +1); HG003 gleich; HG004 SNV-FP −2. Profil neu mit Zeit in Clustern mit und ohne Ruf.
- `CALLWGS_HMM8=1`: gebänderter Pair-HMM für 8 Haplotypen gleichzeitig (eine Spur je Haplotyp, vom Compiler mit AVX2 vektorisiert). Ausgabe byte-gleich; 5 Mb HG002, 2 Fäden: Pair-HMM 18,2 → 6,1 s, gesamt 24,2 → 17,0 s (je Median aus 2).
- Assemblierung: eigener schneller Hasher statt SipHash und Kanten nach Knotennummer sortiert. Vorher hing die Reihenfolge gleich bewerteter Pfade vom zufälligen Hasher-Seed ab; jetzt in jedem Lauf gleich. 5 Mb HG002: Ausgabe byte-gleich, Assemblierung 8,6 → 5,7 s.
- Haplotyp-Ereignisse (globale Ausrichtung gegen das Referenzfenster): zwei Zeilen je Zustand statt voller Matrizen, Rückzeiger in einem Byte. Byte-gleich auf HG002/HG003/HG004 5 Mb, SW-Zeit etwa −30 %. Der Versuch, gemeinsame Anfänge und Enden abzuschneiden (Rand 50 bp), änderte Darstellungen in langen STRs und wurde verworfen.
  - `CALLWGS_MAX_DEPTH=100`: ein Cluster unter mehr als 100 Reads wird aus 100 gleichmäßig verteilten Reads genotypisiert (kollabierte Repeats, Satelliten um das Zentromer). Satellitenbereich chr20:28–32,5 Mb: 453 → 69 s Wanduhr. Ganz chr20, 4 Fäden, ungestört: HG002 9:32 → 3:00 min (CPU 1.225 → 669 s), HG003 9:20 → 3:11, HG004 7:17 → 2:51; GATK HC 22 min / 3.100 s CPU. Qualität: HG002 gleich (v4.2.1 und Q100), HG003 SNV-FP −13, HG004 SNV-FP +2, Indel-FP −1/−1.
