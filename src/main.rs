//! call-wgs: Varianten aus WGS: SNVs, kleine Indels, Strukturvarianten und Kopienzahl in einem Lauf.
//!
//! Stufe 1 (dieser Stand): SNVs und kleine Indels mit einem Haplotyp-Caller nach dem Vorbild von
//! GATK HaplotypeCaller (Kandidaten aus den Alignments, lokale De-Bruijn-Assemblierung, Pair-HMM,
//! diploide Genotypen), hervorgegangen aus dem Caller von brca12-wgs 2.0. Research use only.
#![allow(clippy::needless_range_loop, clippy::large_enum_variant, clippy::type_complexity, clippy::collapsible_if)]
mod assemble;
mod caller;
mod fasta;
#[allow(dead_code)]
mod gbdt;
mod reads;

use rayon::prelude::*;
use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

enum Out {
    Plain(io::BufWriter<std::fs::File>),
    Gz(gc_io::bgzf::MtWriter<io::BufWriter<std::fs::File>>),
}

impl Write for Out {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        match self {
            Out::Plain(w) => w.write(b),
            Out::Gz(w) => w.write(b),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Out::Plain(w) => w.flush(),
            Out::Gz(w) => w.flush(),
        }
    }
}

const USAGE: &str = "call-wgs call --bam IN.bam|IN.cram --ref REF.fa --out OUT.vcf|OUT.vcf.gz [--region chr20[:start-end]]... [--threads N] [--sample NAME] [--chunk BASES]
call-wgs faidx REF.fa
call-wgs --version";

fn die(msg: &str) -> ! {
    eprintln!("call-wgs: {msg}");
    std::process::exit(2)
}

struct Opts {
    bam: String,
    reference: String,
    out: String,
    regions: Vec<String>,
    threads: usize,
    sample: Option<String>,
    chunk: u64,
}

fn parse(args: &[String]) -> Opts {
    let mut o = Opts { bam: String::new(), reference: String::new(), out: String::new(), regions: vec![], threads: 0, sample: None, chunk: 500_000 };
    let mut i = 0;
    while i < args.len() {
        let v = || args.get(i + 1).cloned().unwrap_or_else(|| die(&format!("{} needs a value", args[i])));
        match args[i].as_str() {
            "--bam" | "-i" => o.bam = v(),
            "--ref" | "-r" => o.reference = v(),
            "--out" | "-o" => o.out = v(),
            "--region" => o.regions.push(v()),
            "--threads" | "-t" => o.threads = v().parse().unwrap_or_else(|_| die("--threads: number expected")),
            "--sample" => o.sample = Some(v()),
            "--chunk" => o.chunk = v().parse().unwrap_or_else(|_| die("--chunk: number expected")),
            x => die(&format!("unknown option {x}\n{USAGE}")),
        }
        i += 2;
    }
    if o.bam.is_empty() || o.reference.is_empty() || o.out.is_empty() {
        die(USAGE);
    }
    o
}

/// primary assembly contigs (chr1-22, X, Y, M and the same without "chr")
fn primary(name: &str) -> bool {
    let n = name.strip_prefix("chr").unwrap_or(name);
    matches!(n, "X" | "Y" | "M" | "MT") || n.parse::<u32>().is_ok_and(|k| (1..=22).contains(&k))
}

fn parse_region(r: &str, fa: &fasta::Fasta) -> (String, u64, u64) {
    let (name, range) = match r.rsplit_once(':') {
        Some((n, x)) if fa.index.contains_key(n) => (n.to_string(), Some(x)),
        _ => (r.to_string(), None),
    };
    let len = fa.index.get(&name).unwrap_or_else(|| die(&format!("region {r}: contig not in the reference"))).len;
    match range {
        None => (name, 0, len),
        Some(x) => {
            let x = x.replace(',', "");
            let (a, b) = x.split_once('-').unwrap_or_else(|| die(&format!("region {r}: start-end expected")));
            let a: u64 = a.parse().unwrap_or_else(|_| die(&format!("region {r}: bad start")));
            let b: u64 = b.parse().unwrap_or_else(|_| die(&format!("region {r}: bad end")));
            (name, a.saturating_sub(1), b.min(len))
        }
    }
}

fn run_call(o: Opts) -> io::Result<()> {
    let t0 = Instant::now();
    if o.threads > 0 {
        rayon::ThreadPoolBuilder::new().num_threads(o.threads).build_global().map_err(io::Error::other)?;
    }
    let fa = fasta::Fasta::open(&o.reference)?;
    let bam_contigs = reads::contigs(&o.bam, Some(&o.reference))?;
    let sample = o.sample.clone().unwrap_or_else(|| {
        reads::header_text(&o.bam, Some(&o.reference))
            .ok()
            .and_then(|h| h.lines().find(|l| l.starts_with("@RG")).and_then(|l| l.split('\t').find_map(|f| f.strip_prefix("SM:")).map(str::to_string)))
            .unwrap_or_else(|| "SAMPLE".into())
    });
    let regions: Vec<(String, u64, u64)> = if o.regions.is_empty() {
        fa.order.iter().filter(|c| primary(c) && bam_contigs.iter().any(|(b, _)| b == *c)).map(|c| (c.clone(), 0, fa.index[c].len)).collect()
    } else {
        o.regions.iter().map(|r| parse_region(r, &fa)).collect()
    };
    let p = &caller::DEFAULT;
    // written under a provisional name and renamed once complete; OUT.vcf.gz is BGZF with a
    // Tabix index (gc-io), anything else plain VCF text
    let gz = o.out.ends_with(".gz");
    let tmp = format!("{}.tmp", o.out);
    let file = io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp)?);
    let mut out = if gz {
        Out::Gz(gc_io::bgzf::MtWriter::new(file, rayon::current_num_threads().max(1), gc_io::bgzf::DEFAULT_LEVEL))
    } else {
        Out::Plain(file)
    };
    let contigs: Vec<(String, u64)> = fa.order.iter().map(|c| (c.clone(), fa.index[c].len)).collect();
    let command: Vec<String> = std::env::args().collect();
    caller::write_vcf_header(&mut out, &sample, &contigs, &command.join(" "))?;
    let total: u64 = regions.iter().map(|r| r.2 - r.1).sum();
    let done = AtomicU64::new(0);
    let mut n_calls = 0usize;
    let mut sorter = SortOut::new();
    if std::env::var("CALLWGS_QUEUE").is_ok_and(|v| v == "1") {
        n_calls = run_queue(&o, &fa, &regions, p, &mut out, t0, total)?;
    } else {
        for (chrom, rs, re) in &regions {
            let seq = fa.contig(chrom)?;
            let mut chunks = vec![];
            let mut s = *rs;
            while s < *re {
                let e = (s + o.chunk).min(*re);
                chunks.push((s, e));
                s = e;
            }
            let pad = 1000u64;
            let results: Vec<io::Result<Vec<caller::Call>>> = chunks
                .par_iter()
                .map_init(
                    || reads::Reader::open(&o.bam, Some(&o.reference)),
                    |rd, &(s, e)| {
                        let rd = rd.as_mut().map_err(|e| io::Error::new(e.kind(), e.to_string()))?;
                        let fs = s.saturating_sub(p.window_margin + 200);
                        let fe = (e + p.window_margin + 200).min(seq.len() as u64);
                        let mut raw = vec![];
                        let t_f = Instant::now();
                        rd.fetch(chrom, fs, fe, &mut |r| raw.push(r))?;
                        caller::prof::add(4, t_f.elapsed(), raw.len() as u64);
                        let rds = caller::prepare_reads(raw, p);
                        let lo = rds.iter().map(|r| r.start).min().unwrap_or(fs).min(fs).saturating_sub(pad);
                        let hi = (rds.iter().map(|r| r.end).max().unwrap_or(fe).max(fe) + pad).min(seq.len() as u64);
                        let t_w = Instant::now();
                        let calls = caller::call_window(&rds, &seq[lo as usize..hi as usize], lo, chrom, s, e, p);
                        caller::prof::add(6, t_w.elapsed(), 1);
                        let d = done.fetch_add(e - s, Ordering::Relaxed) + (e - s);
                        if std::env::var_os("CALLWGS_QUIET").is_none() {
                            eprintln!("call-wgs: {chrom}:{}-{} fertig, {:.1} % ({:.0} s)", s + 1, e, 100.0 * d as f64 / total as f64, t0.elapsed().as_secs_f64());
                        }
                        Ok(calls)
                    },
                )
                .collect();
            for (r, &(_, e)) in results.into_iter().zip(&chunks) {
                let calls = r?;
                n_calls += calls.len();
                sorter.push(&mut out, calls, e)?;
            }
            sorter.flush(&mut out)?;
        }
    }
    match out {
        Out::Plain(mut f) => f.flush()?,
        Out::Gz(w) => w.finish()?.flush()?,
    }
    std::fs::rename(&tmp, &o.out)?;
    if gz {
        gc_io::index::tabix::index_file(std::path::Path::new(&o.out), &gc_io::index::tabix::Conf::VCF, 0, rayon::current_num_threads().max(1))?;
    }
    caller::prof::report();
    eprintln!("call-wgs: {n_calls} Varianten, {:.1} s", t0.elapsed().as_secs_f64());
    Ok(())
}

/// Writes chunk results in genome order. A call left-aligned across a chunk border (indel in a
/// repeat that starts in the previous chunk) used to be written after the end of that chunk:
/// HG002 30x whole genome had 3 such records (chr1:143250000, chr11:101500033, chr21:7250068),
/// and the tabix index refused the file. Calls are held back until no later chunk can place one
/// before them (SORT_HOLD bases before the chunk end), then written stably sorted by position.
/// CALLWGS_SORT_OUT=0: old order.
/// CALLWGS_DEDUP=1: of records with the same CHROM, POS, REF and ALT only the first is
/// written. Two clusters cut by CLUSTER_SPAN, or two chunks, can both assemble a variant in
/// their overlap: chr20 HG003 had 304 such pairs (31 both PASS), HG004 336; vcfeval SNV FP
/// HG003 106->104, HG004 110->105, nothing else changed (keeping the higher QUAL or the PASS
/// record gave the same numbers).
struct SortOut {
    on: bool,
    dedup: bool,
    pending: Vec<caller::Call>,
}

const SORT_HOLD: u64 = 10_000;

impl SortOut {
    fn new() -> Self {
        let dedup = std::env::var("CALLWGS_DEDUP").is_ok_and(|v| v == "1");
        SortOut { on: dedup || std::env::var("CALLWGS_SORT_OUT").map_or(true, |v| v != "0"), dedup, pending: vec![] }
    }
    /// calls of one chunk ending at `end`, chunks given in genome order
    fn push(&mut self, out: &mut dyn Write, calls: Vec<caller::Call>, end: u64) -> io::Result<()> {
        if !self.on {
            return caller::write_vcf_records(out, &calls);
        }
        if let (Some(a), Some(b)) = (self.pending.first(), calls.first()) {
            if a.chrom != b.chrom {
                self.flush(out)?;
            }
        }
        self.pending.extend(calls);
        self.pending.sort_by_key(|c| c.allele.pos);
        if self.dedup {
            let mut seen: Vec<(u64, Vec<u8>, Vec<u8>, Option<Vec<u8>>)> = vec![];
            self.pending.retain(|c| {
                let k = (c.allele.pos, c.allele.r#ref.clone(), c.allele.alt.clone(), c.alt2.clone());
                if seen.first().is_some_and(|x| x.0 != k.0) {
                    seen.clear();
                }
                if seen.contains(&k) {
                    false
                } else {
                    seen.push(k);
                    true
                }
            });
        }
        let cut = self.pending.partition_point(|c| c.allele.pos + SORT_HOLD < end);
        let rest = self.pending.split_off(cut);
        caller::write_vcf_records(out, &self.pending)?;
        self.pending = rest;
        Ok(())
    }
    fn flush(&mut self, out: &mut dyn Write) -> io::Result<()> {
        caller::write_vcf_records(out, &self.pending)?;
        self.pending.clear();
        Ok(())
    }
}

/// CALLWGS_QUEUE=1: one queue of chunks over all regions in genome order, taken by the worker
/// threads one at a time, and an in-order writer; no wait at the end of each contig and no
/// rayon range split that leaves a slow middle chunk for last. Output byte-identical.
fn run_queue(o: &Opts, fa: &fasta::Fasta, regions: &[(String, u64, u64)], p: &caller::Params, out: &mut Out, t0: Instant, total: u64) -> io::Result<usize> {
    use std::collections::{BTreeMap, HashMap};
    use std::sync::{Arc, Mutex};
    let mut chunks: Vec<(usize, u64, u64)> = vec![];
    for (ci, (_, rs, re)) in regions.iter().enumerate() {
        let mut s = *rs;
        while s < *re {
            let e = (s + o.chunk).min(*re);
            chunks.push((ci, s, e));
            s = e;
        }
    }
    let mut left: HashMap<usize, usize> = HashMap::new();
    for c in &chunks {
        *left.entry(c.0).or_default() += 1;
    }
    // reference sequences of the contigs in work, dropped after their last chunk
    let seqs: Mutex<(HashMap<usize, Arc<Vec<u8>>>, HashMap<usize, usize>)> = Mutex::new((HashMap::new(), left));
    let next = AtomicU64::new(0);
    let done = AtomicU64::new(0);
    let nt = rayon::current_num_threads().max(1);
    let (tx, rx) = std::sync::mpsc::channel::<(usize, io::Result<Vec<caller::Call>>)>();
    let pad = 1000u64;
    std::thread::scope(|sc| -> io::Result<usize> {
        for _ in 0..nt {
            let tx = tx.clone();
            let (chunks, seqs, next, done) = (&chunks, &seqs, &next, &done);
            sc.spawn(move || {
                let mut rd = reads::Reader::open(&o.bam, Some(&o.reference));
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed) as usize;
                    if i >= chunks.len() {
                        break;
                    }
                    let (ci, s, e) = chunks[i];
                    let chrom = &regions[ci].0;
                    let res = (|| -> io::Result<Vec<caller::Call>> {
                        let seq = {
                            let mut g = seqs.lock().unwrap();
                            match g.0.get(&ci) {
                                Some(x) => x.clone(),
                                None => {
                                    let x = Arc::new(fa.contig(chrom)?);
                                    g.0.insert(ci, x.clone());
                                    x
                                }
                            }
                        };
                        let rd = rd.as_mut().map_err(|e| io::Error::new(e.kind(), e.to_string()))?;
                        let fs = s.saturating_sub(p.window_margin + 200);
                        let fe = (e + p.window_margin + 200).min(seq.len() as u64);
                        let mut raw = vec![];
                        let t_f = Instant::now();
                        rd.fetch(chrom, fs, fe, &mut |r| raw.push(r))?;
                        caller::prof::add(4, t_f.elapsed(), raw.len() as u64);
                        let rds = caller::prepare_reads(raw, p);
                        let lo = rds.iter().map(|r| r.start).min().unwrap_or(fs).min(fs).saturating_sub(pad);
                        let hi = (rds.iter().map(|r| r.end).max().unwrap_or(fe).max(fe) + pad).min(seq.len() as u64);
                        let t_w = Instant::now();
                        let calls = caller::call_window(&rds, &seq[lo as usize..hi as usize], lo, chrom, s, e, p);
                        caller::prof::add(6, t_w.elapsed(), 1);
                        drop(seq);
                        let mut g = seqs.lock().unwrap();
                        let l = g.1.get_mut(&ci).unwrap();
                        *l -= 1;
                        if *l == 0 {
                            g.0.remove(&ci);
                        }
                        Ok(calls)
                    })();
                    let d = done.fetch_add(e - s, Ordering::Relaxed) + (e - s);
                    if std::env::var_os("CALLWGS_QUIET").is_none() {
                        eprintln!("call-wgs: {chrom}:{}-{} fertig, {:.1} % ({:.0} s)", s + 1, e, 100.0 * d as f64 / total as f64, t0.elapsed().as_secs_f64());
                    }
                    if tx.send((i, res)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(tx);
        // in-order writer: results wait in a buffer until all earlier chunks are written
        let mut buf: BTreeMap<usize, Vec<caller::Call>> = BTreeMap::new();
        let mut want = 0usize;
        let mut n_calls = 0usize;
        let mut sorter = SortOut::new();
        for (i, r) in rx {
            buf.insert(i, r?);
            while let Some(calls) = buf.remove(&want) {
                n_calls += calls.len();
                sorter.push(&mut *out, calls, chunks[want].2)?;
                want += 1;
            }
        }
        sorter.flush(&mut *out)?;
        Ok(n_calls)
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let res = match args.get(1).map(String::as_str) {
        Some("--version") | Some("-V") => {
            println!("call-wgs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        Some("call") => run_call(parse(&args[2..])),
        Some("bench-hmm") => {
            caller::bench_hmm();
            Ok(())
        }
        Some("faidx") => fasta::faidx(args.get(2).unwrap_or_else(|| die(USAGE))),
        _ => die(USAGE),
    };
    if let Err(e) = res {
        die(&e.to_string());
    }
}

#[cfg(test)]
mod sort_out_tests {
    use super::*;

    fn call(pos: u64, r: &str, a: &str) -> caller::Call {
        caller::Call {
            chrom: "chr1".into(),
            allele: caller::Allele { pos, r#ref: r.as_bytes().to_vec(), alt: a.as_bytes().to_vec() },
            alt2: None,
            filter: "PASS".into(),
            fs: 0.0,
            sor: 0.0,
            qual: 50.0,
            gt: (0, 1),
            gq: 99,
            ad: (10, 10),
            dp: 20,
            feat: vec![],
        }
    }

    fn positions(v: &[u8]) -> Vec<u64> {
        String::from_utf8_lossy(v).lines().map(|l| l.split('\t').nth(1).unwrap().parse().unwrap()).collect()
    }

    /// a call of the next chunk left-aligned before the chunk border (HG002 chr1:143250000)
    /// is written in order, and an identical record from two clusters only once
    #[test]
    fn border_order_and_dedup() {
        let mut so = SortOut { on: true, dedup: true, pending: vec![] };
        let mut out = vec![];
        so.push(&mut out, vec![call(100, "A", "G"), call(250_058, "C", "T"), call(250_098, "G", "C")], 250_000).unwrap();
        so.push(&mut out, vec![call(249_999, "A", "AT"), call(250_098, "G", "C"), call(300_000, "T", "C")], 500_000).unwrap();
        so.flush(&mut out).unwrap();
        assert_eq!(positions(&out), vec![101, 250_000, 250_059, 250_099, 300_001]);
    }
}
