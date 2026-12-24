//! call-wgs: Varianten aus WGS: SNVs, kleine Indels, Strukturvarianten und Kopienzahl in einem Lauf.
//!
//! Stufe 1 (dieser Stand): SNVs und kleine Indels mit einem Haplotyp-Caller nach dem Vorbild von
//! GATK HaplotypeCaller (Kandidaten aus den Alignments, lokale De-Bruijn-Assemblierung, Pair-HMM,
//! diploide Genotypen), hervorgegangen aus dem Caller von brca12-wgs 2.0. Research use only.
#![allow(clippy::needless_range_loop, clippy::large_enum_variant, clippy::type_complexity, clippy::collapsible_if)]
mod assemble;
mod caller;
mod cfg;
mod cnv;
mod cnvreport;
mod errors;
mod fasta;
#[allow(dead_code)]
mod gbdt;
mod html;
mod mcp;
mod reads;
mod report;
mod runlog;
mod stats;
mod sv;
mod svreport;

use errors::fail;
use serde_json::json;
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

const USAGE: &str = "call-wgs call --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.vcf.gz [--region chr20[:start-end]]... [--threads N] [--sample NAME] [--chunk BASES]
call-wgs sv   --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.sv.vcf.gz [--region ...]... [--threads N] [--sample NAME]
call-wgs cnv  --bam IN.bam|IN.cram --ref REF.fa --out PREFIX.cnv.vcf.gz [--region chr20]... [--threads N] [--sample NAME]
call-wgs html PREFIX.json                     result page PREFIX.html again
call-wgs report PREFIX.json [--text de|en]    report part genome.report.v1
call-wgs diag PREFIX                          diagnostic package of a run (log and version, no variants)
call-wgs mcp                                  MCP server over stdio
call-wgs faidx REF.fa                         index of the reference
call-wgs --version";

fn usage(msg: &str) -> ! {
    fail("CW-E001", &format!("{msg}\n{USAGE}"))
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
    // chunk: all measurements ran with 250 kb; 500 kb gives the same records on chr20
    let mut o = Opts { bam: String::new(), reference: String::new(), out: String::new(), regions: vec![], threads: 0, sample: None, chunk: 250_000 };
    let mut i = 0;
    while i < args.len() {
        let v = || args.get(i + 1).cloned().unwrap_or_else(|| usage(&format!("{} needs a value", args[i])));
        match args[i].as_str() {
            "--bam" | "-i" => o.bam = v(),
            "--ref" | "-r" => o.reference = v(),
            "--out" | "-o" => o.out = v(),
            "--region" => o.regions.push(v()),
            "--threads" | "-t" => o.threads = v().parse().unwrap_or_else(|_| usage("--threads: number expected")),
            "--sample" => o.sample = Some(v()),
            "--chunk" => o.chunk = v().parse().ok().filter(|c| *c > 0).unwrap_or_else(|| usage("--chunk: number above 0 expected")),
            x => usage(&format!("unknown option {x}")),
        }
        i += 2;
    }
    if o.bam.is_empty() || o.reference.is_empty() || o.out.is_empty() {
        usage("--bam, --ref and --out are needed");
    }
    o
}

/// PREFIX of the files next to the VCF
fn prefix_of(out: &str) -> &str {
    out.strip_suffix(".vcf.gz").or_else(|| out.strip_suffix(".vcf")).unwrap_or(out)
}

fn need_file(p: &str, what: &str) {
    match std::fs::metadata(p) {
        Err(e) => fail("CW-E010", &format!("{what} not found: {p} ({e})")),
        Ok(m) if m.is_dir() => fail("CW-E012", &format!("{what} is a folder, not a file: {p}")),
        Ok(m) if m.len() == 0 => fail("CW-E011", &format!("{what} is empty: {p}")),
        Ok(_) => {}
    }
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
    let len = fa.index.get(&name).unwrap_or_else(|| fail("CW-E017", &format!("region {r}: contig not in the reference"))).len;
    match range {
        None => (name, 0, len),
        Some(x) => {
            let x = x.replace(',', "");
            let (a, b) = x.split_once('-').unwrap_or_else(|| fail("CW-E017", &format!("region {r}: start-end expected")));
            let a: u64 = a.parse().unwrap_or_else(|_| fail("CW-E017", &format!("region {r}: bad start")));
            let b: u64 = b.parse().unwrap_or_else(|_| fail("CW-E017", &format!("region {r}: bad end")));
            if a.saturating_sub(1) >= b.min(len) {
                fail("CW-E017", &format!("region {r}: empty"));
            }
            (name, a.saturating_sub(1), b.min(len))
        }
    }
}

/// what both commands need before they read: checked inputs, regions and names
struct Run {
    prefix: String,
    nt: usize,
    fa: fasta::Fasta,
    sample: String,
    regions: Vec<(String, u64, u64)>,
    build: &'static str,
    total: u64,
}

fn prepare(o: &Opts) -> Run {
    let args: Vec<String> = std::env::args().collect();
    let prefix = prefix_of(&o.out).to_string();
    runlog::start(&prefix).unwrap_or_else(|e| fail("CW-E020", &format!("{prefix}.log.jsonl: {e}")));
    // results of an earlier run under the same name do not stay next to a failed one
    for e in ["json", "report.json", "html"] {
        let _ = std::fs::remove_file(format!("{prefix}.{e}"));
    }
    if o.threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(o.threads).build_global();
    }
    let nt = rayon::current_num_threads().max(1);
    need_file(&o.bam, "input");
    need_file(&o.reference, "reference");
    runlog::header(
        if o.bam.to_ascii_lowercase().ends_with(".cram") { "cram" } else { "bam" },
        &args,
        json!({"threads": nt, "chunk": o.chunk, "regions": o.regions, "sample": o.sample}),
        vec![runlog::file_info(&o.bam)],
        json!({"name": base(&o.reference), "bytes": std::fs::metadata(&o.reference).map(|m| m.len()).ok()}),
    );
    if !std::path::Path::new(&format!("{}.fai", o.reference)).is_file() {
        fail("CW-E015", &format!("{}.fai not found", o.reference));
    }
    if !reads::has_index(&o.bam) {
        fail("CW-E013", &format!("no index next to {}", o.bam));
    }
    let fa = fasta::Fasta::open(&o.reference).unwrap_or_else(|e| fail("CW-E015", &e.to_string()));
    let bam_contigs = reads::contigs(&o.bam).unwrap_or_else(|e| fail("CW-E014", &format!("{}: {e}", o.bam)));
    let head = reads::header_text(&o.bam).unwrap_or_default();
    let sample = o.sample.clone().unwrap_or_else(|| sample_name(&head));
    let regions: Vec<(String, u64, u64)> = if o.regions.is_empty() {
        fa.order.iter().filter(|c| primary(c) && bam_contigs.iter().any(|(b, _)| b == *c)).map(|c| (c.clone(), 0, fa.index[c].len)).collect()
    } else {
        merge_regions(o.regions.iter().map(|r| parse_region(r, &fa)).collect(), &fa)
    };
    if regions.is_empty() {
        fail("CW-E016", &format!("no contig in common; the reads name {}", bam_contigs.iter().take(3).map(|c| c.0.as_str()).collect::<Vec<_>>().join(", ")));
    }
    for (c, _, _) in &regions {
        match bam_contigs.iter().find(|b| b.0 == *c) {
            Some(b) if b.1 != fa.index[c].len => fail("CW-E016", &format!("{c} has {} bases in the reads and {} in the reference", b.1, fa.index[c].len)),
            Some(_) => {}
            None => fail("CW-E016", &format!("{c} is not a contig of the reads")),
        }
    }
    let build = stats::build(["chr1", "1"].iter().find_map(|c| fa.index.get(*c)).map(|e| e.len));
    runlog::decision("input", "reference", build, "length of chromosome 1", json!({"build": build}));
    runlog::decision("input", "sample", &sample, if o.sample.is_some() { "given with --sample" } else { "SM of the first @RG line, or SAMPLE" }, json!({}));
    let total: u64 = regions.iter().map(|r| r.2 - r.1).sum();
    Run { prefix, nt, fa, sample, regions, build, total }
}

fn run_call(o: Opts) {
    let Run { prefix, nt, fa, sample, regions, build, total } = prepare(&o);
    for e in ["", ".tbi"] {
        let _ = std::fs::remove_file(format!("{}{e}", low_bed(&o)));
    }
    // written under a provisional name and renamed once complete; OUT.vcf.gz is BGZF with a
    // Tabix index (gc-io), anything else plain VCF text
    let contigs = reads::contigs(&o.bam).unwrap_or_default();
    let depth = reads::sample_depth(&o.bam, &o.reference, &contigs).unwrap_or_else(|e| fail("CW-E014", &e.to_string()));
    let low = caller::set_depth(depth.auto);
    copies(depth, build);
    if let Some(limit) = caller::set_high_depth(depth) {
        runlog::decision("call", "high depth", &format!("{limit:.0}"), "calls on more reads than this are unsure: there the reads of two copies of a sequence can lie on one place", json!({"depth": depth.auto, "spread": depth.spread, "limit": limit}));
    }
    runlog::decision("call", "models", if low == 0.0 { "full depth" } else if low == 1.0 { "low depth" } else { "both" }, "depth of the sample at 200 places decides which learned models judge the calls", json!({"depth": depth.auto, "share_low": low}));
    let step = runlog::begin("call");
    let st = write_vcf(&o, &fa, &regions, build, &sample, total).unwrap_or_else(|e| {
        let _ = std::fs::remove_file(format!("{}.tmp", o.out));
        let _ = std::fs::remove_file(format!("{}.tmp", low_bed(&o)));
        fail(if e.kind() == io::ErrorKind::StorageFull || e.to_string().starts_with(OUT_ERR) { "CW-E020" } else { "CW-E014" }, &e.to_string())
    });
    if st.contigs.values().all(|c| c.reads == 0) {
        let _ = std::fs::remove_file(format!("{}.tmp", o.out));
        let _ = std::fs::remove_file(format!("{}.tmp", low_bed(&o)));
        fail("CW-E018", &format!("no usable read in {} bases", total));
    }
    let n = st.json();
    step.end(json!({"bases": total, "reads": st.contigs.values().map(|c| c.reads).sum::<u64>(), "records": n["records"], "pass": n["pass"], "filtered": n["filtered"]}));
    for (f, k) in n["filters"].as_object().into_iter().flatten() {
        runlog::decision("call", &format!("filter {f}"), "rejected", "records that did not pass; they stay in the VCF with this FILTER", json!({"records": k}));
    }
    runlog::decision("call", "sex", n["sex"]["call"].as_str().unwrap_or(""), "depth of X and Y against the autosomes", n["sex"].clone());
    let step = runlog::begin("write");
    let out_err = |e: io::Error| -> ! { fail("CW-E020", &e.to_string()) };
    std::fs::rename(format!("{}.tmp", o.out), &o.out).unwrap_or_else(|e| out_err(e));
    let mut files = vec![o.out.clone()];
    if o.out.ends_with(".gz") {
        gc_io::index::tabix::index_file(std::path::Path::new(&o.out), &gc_io::index::tabix::Conf::VCF, 0, nt).unwrap_or_else(|e| out_err(e));
        files.push(format!("{}.tbi", o.out));
    }
    let bed = low_bed(&o);
    if low_depth() > 0 {
        std::fs::rename(format!("{bed}.tmp"), &bed).unwrap_or_else(|e| out_err(e));
        gc_io::index::tabix::index_file(std::path::Path::new(&bed), &gc_io::index::tabix::Conf::BED, 0, nt).unwrap_or_else(|e| out_err(e));
        files.extend([bed.clone(), format!("{bed}.tbi")]);
    }
    let mut res = json!({
        "schema": stats::SCHEMA, "tool": "call-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("CALL_WGS_COMMIT").unwrap_or("unknown"),
        "sample": sample, "input": base(&o.bam), "reference": {"name": base(&o.reference), "build": build},
        "regions": if o.regions.is_empty() { json!("all chromosomes") } else { json!(regions.iter().map(|r| format!("{}:{}-{}", r.0, r.1 + 1, r.2)).collect::<Vec<_>>()) },
        "vcf": base(&o.out),
    });
    res.as_object_mut().unwrap().extend(n.as_object().unwrap().clone());
    res["low_depth"] = st.low_depth(low_depth(), &base(&bed));
    std::fs::write(format!("{prefix}.json"), serde_json::to_string_pretty(&res).unwrap() + "\n").unwrap_or_else(|e| out_err(e));
    files.push(format!("{prefix}.json"));
    step.end(json!({"files": files.len() + 2}));
    files.extend(["report.json", "html"].map(|e| format!("{prefix}.{e}")));
    runlog::finish(true, files.iter().map(|f| base(f)).collect());
    // the page shows the finished log
    html::write(&prefix).unwrap_or_else(|e| fail("CW-E020", &e));
    caller::prof::report();
    eprintln!("call-wgs: {} variants ({} SNV, {} indel), {:.1} s", st.pass, n["snv"]["n"], n["indel"]["n"], runlog::secs());
}

/// `call-wgs sv`: structural variants from 50 bases up
/// the copies of X and Y, for `call` and `sv`
fn copies(depth: reads::Depth, build: &'static str) {
    let (x, y) = caller::set_copies(depth, build);
    let text = |c: Option<u8>| c.map_or("not determined".to_string(), |c| c.to_string());
    runlog::decision("input", "copies of X and Y", &format!("{} and {}", text(x), text(y)), "depth of X and Y against the autosomes; where there is one copy, a call with two alleles is unsure", json!({"depth": depth.auto, "x": depth.x, "y": depth.y}));
}

fn run_sv(o: Opts) {
    let Run { prefix, nt, fa, sample, mut regions, build, total } = prepare(&o);
    if o.regions.is_empty() {
        regions.retain(|r| !matches!(r.0.trim_start_matches("chr"), "M" | "MT"));
        runlog::decision("input", "chrM", "left out", "circular and thousands of copies per cell: not made for this method", json!({}));
    }
    copies(reads::sample_depth(&o.bam, &o.reference, &reads::contigs(&o.bam).unwrap_or_default()).unwrap_or_else(|e| fail("CW-E014", &e.to_string())), build);
    let step = runlog::begin("sv");
    let (v, st) = sv::run(&sv::Opts { bam: &o.bam, reference: &o.reference, regions: &regions }, &fa).unwrap_or_else(|e| fail("CW-E014", &e.to_string()));
    if st.reads == 0 {
        fail("CW-E018", &format!("no usable read in {total} bases"));
    }
    let n = sv::counts(&v, &regions);
    step.end(json!({"bases": total, "reads": st.reads, "breakpoints": st.breakpoints, "candidates": st.candidates, "records": n["records"], "pass": n["pass"], "filtered": n["filtered"]}));
    runlog::decision("sv", "library", &format!("fragments of {:.0} bases", st.library.median), "median and spread of the proper pairs", json!({"median": st.library.median, "sd": (st.library.sd * 10.0).round() / 10.0}));
    for (f, why) in sv::FILTERS {
        let k = v.iter().filter(|x| x.filter == f).count();
        if k > 0 {
            runlog::decision("sv", &format!("filter {f}"), "rejected", why, json!({"records": k, "threshold": st.min}));
        }
    }
    let contigs: Vec<(String, u64)> = fa.order.iter().map(|c| (c.clone(), fa.index[c].len)).collect();
    let mut text = vec![];
    sv::write_vcf(&mut text, &sample, &contigs, &o.reference, &v, &fa).unwrap_or_else(|e| fail("CW-E020", &e.to_string()));
    let mut res = json!({
        "schema": sv::SCHEMA, "depth": st.depth(), "library": {"median": st.library.median, "sd": (st.library.sd * 10.0).round() / 10.0},
        "breakpoints": st.breakpoints, "candidates": st.candidates, "threshold": st.min,
    });
    res.as_object_mut().unwrap().extend(n.as_object().unwrap().clone());
    write_result(&o, &prefix, nt, &text, res, &sample, build, &regions);
    eprintln!("call-wgs sv: {} variants ({} deletions, {} insertions, {} duplications, {} inversions), {:.1} s", n["pass"], n["deletion"]["n"], n["insertion"]["n"], n["duplication"]["n"], n["inversion"]["n"], runlog::secs());
}

/// the files of a finished `sv` or `cnv` run: the VCF (with index when compressed), PREFIX.json with
/// the fields all results share, the report part and the page
#[allow(clippy::too_many_arguments)]
fn write_result(o: &Opts, prefix: &str, nt: usize, text: &[u8], mut res: serde_json::Value, sample: &str, build: &str, regions: &[(String, u64, u64)]) {
    let step = runlog::begin("write");
    let out_err = |e: io::Error| -> ! { fail("CW-E020", &e.to_string()) };
    let tmp = format!("{}.tmp", o.out);
    let mut files = vec![o.out.clone()];
    if o.out.ends_with(".gz") {
        let write = || -> io::Result<()> {
            let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(&tmp)?);
            w.write_all(text)?;
            w.finish()?;
            std::fs::rename(&tmp, &o.out)
        };
        write().unwrap_or_else(|e| out_err(e));
        gc_io::index::tabix::index_file(std::path::Path::new(&o.out), &gc_io::index::tabix::Conf::VCF, 0, nt).unwrap_or_else(|e| out_err(e));
        files.push(format!("{}.tbi", o.out));
    } else {
        std::fs::write(&tmp, text).and_then(|_| std::fs::rename(&tmp, &o.out)).unwrap_or_else(|e| out_err(e));
    }
    let common = json!({
        "tool": "call-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("CALL_WGS_COMMIT").unwrap_or("unknown"),
        "sample": sample, "input": base(&o.bam), "reference": {"name": base(&o.reference), "build": build},
        "regions": if o.regions.is_empty() { json!("all chromosomes") } else if o.regions.iter().any(|r| r.contains(':')) { json!(regions.iter().map(|r| format!("{}:{}-{}", r.0, r.1 + 1, r.2)).collect::<Vec<_>>()) } else { json!(regions.iter().map(|r| &r.0).collect::<Vec<_>>()) },
        "vcf": base(&o.out),
    });
    res.as_object_mut().unwrap().extend(common.as_object().unwrap().clone());
    std::fs::write(format!("{prefix}.json"), serde_json::to_string_pretty(&res).unwrap() + "\n").unwrap_or_else(|e| out_err(e));
    files.push(format!("{prefix}.json"));
    step.end(json!({"files": files.len() + 2}));
    files.extend(["report.json", "html"].map(|e| format!("{prefix}.{e}")));
    runlog::finish(true, files.iter().map(|f| base(f)).collect());
    html::write(prefix).unwrap_or_else(|e| fail("CW-E020", &e));
}

/// copy numbers from the read depth of whole chromosomes
fn run_cnv(o: Opts) {
    let Run { prefix, nt, fa, sample, mut regions, build, total: _ } = prepare(&o);
    regions.retain(|r| !matches!(r.0.trim_start_matches("chr"), "M" | "MT"));
    if regions.iter().any(|r| r.1 > 0 || r.2 < fa.index[&r.0].len) {
        runlog::decision("input", "regions", "whole chromosomes", "the depth is compared along the chromosome; ends of the regions are not used", json!({}));
    }
    let mut contigs: Vec<(String, u64)> = regions.iter().map(|r| (r.0.clone(), fa.index[&r.0].len)).collect();
    contigs.dedup();
    let total: u64 = contigs.iter().map(|c| c.1).sum();
    regions = contigs.iter().map(|c| (c.0.clone(), 0, c.1)).collect();
    let io_err = |e: io::Error| -> ! { fail("CW-E014", &e.to_string()) };
    let step = runlog::begin("depth");
    let counts = match std::env::var("CALLWGS_CNV_COUNTS") {
        Ok(p) => cnv::read_counts(&p, &contigs),
        Err(_) => cnv::count(&o.bam, &o.reference, &contigs),
    }
    .unwrap_or_else(|e| io_err(e));
    let reads: u64 = counts.iter().flat_map(|c| c.clear.iter().chain(&c.unclear)).map(|x| *x as u64).sum();
    step.end(json!({"bases": total, "reads": reads}));
    if reads == 0 {
        fail("CW-E018", &format!("no usable read in {total} bases"));
    }
    let step = runlog::begin("segments");
    let (v, seen) = cnv::segments(&contigs, &counts, &fa, &cnv::Opts::from_env()).unwrap_or_else(|e| io_err(e));
    let n = cnv::summary(&v, &seen, &contigs);
    step.end(json!({"segments": v.len(), "pass": n["pass"], "filtered": n["filtered"]}));
    let r2 = |x: f64| (x * 100.0).round() / 100.0;
    runlog::decision("cnv", "copies of X and Y", &(if seen.x.is_some() { format!("{} and {}", seen.ploidy.0, seen.ploidy.1) } else { "not determined".into() }), "median depth against the autosomes, rounded", json!({"x": seen.x.map(r2), "y": seen.y.map(r2)}));
    runlog::decision("cnv", "noise", &format!("{:.3}", seen.noise), "spread of neighbouring bins of 500 bases, relative to two copies", json!({"reads_per_bin": seen.per_bin}));
    for (f, why) in cnv::FILTERS {
        let k = v.iter().filter(|s| s.filter == f).count();
        if k > 0 {
            runlog::decision("cnv", &format!("filter {f}"), "rejected", why, json!({"records": k}));
        }
    }
    let all: Vec<(String, u64)> = fa.order.iter().map(|c| (c.clone(), fa.index[c].len)).collect();
    let mut text = vec![];
    cnv::write_vcf(&mut text, &sample, &all, &o.reference, &v, &fa).unwrap_or_else(|e| fail("CW-E020", &e.to_string()));
    let mut res = json!({"schema": cnv::SCHEMA});
    res.as_object_mut().unwrap().extend(n.as_object().unwrap().clone());
    write_result(&o, &prefix, nt, &text, res, &sample, build, &regions);
    eprintln!("call-wgs cnv: {} deletions and {} duplications, {:.1} s", n["deletion"]["n"], n["duplication"]["n"], runlog::secs());
}

fn base(p: &str) -> String {
    std::path::Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

fn sample_name(header: &str) -> String {
    header.lines().find(|l| l.starts_with("@RG")).and_then(|l| l.split('\t').find_map(|f| f.strip_prefix("SM:"))).unwrap_or("SAMPLE").to_string()
}

/// regions in reference order, overlapping ones joined, so that the VCF is sorted and no variant
/// is written twice
fn merge_regions(mut v: Vec<(String, u64, u64)>, fa: &fasta::Fasta) -> Vec<(String, u64, u64)> {
    let at = |c: &str| fa.order.iter().position(|x| x == c);
    v.sort_by_key(|r| (at(&r.0), r.1, r.2));
    let mut o: Vec<(String, u64, u64)> = vec![];
    for r in v {
        match o.last_mut() {
            Some(l) if l.0 == r.0 && r.1 <= l.2 => l.2 = l.2.max(r.2),
            _ => o.push(r),
        }
    }
    o
}

const OUT_ERR: &str = "output: ";

/// CALLWGS_LOW_DEPTH=N: places with fewer than N usable reads (half of it where the sample has one
/// copy) are listed in PREFIX.lowdepth.bed.gz: there a missing record does not mean "no variant".
/// Missed SNVs by reads at the place, HG006 chr14 at 30x and HG003 chr20 at half depth: below 10
/// reads 21 and 20 %, from 10 on 0.5 %. The variants do not depend on it
fn low_depth() -> u32 {
    static N: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| cfg::var("CALLWGS_LOW_DEPTH").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
    *N
}

fn low_bed(o: &Opts) -> String {
    format!("{}.lowdepth.bed.gz", prefix_of(&o.out))
}

/// writer of the BED; stretches that touch at the border of two chunks become one
struct LowOut {
    out: Out,
    open: Option<(String, u64, u64, u32)>,
}

impl LowOut {
    fn put(&mut self, chrom: &str, v: &[(u64, u64, u32)]) -> io::Result<()> {
        for &(s, e, n) in v {
            match self.open.as_mut() {
                Some(l) if l.0 == chrom && l.2 == s => (l.2, l.3) = (e, l.3.min(n)),
                _ => {
                    self.close()?;
                    self.open = Some((chrom.to_string(), s, e, n));
                }
            }
        }
        Ok(())
    }
    fn close(&mut self) -> io::Result<()> {
        match self.open.take() {
            Some((c, s, e, n)) => writeln!(self.out, "{c}\t{s}\t{e}\t{n}"),
            None => Ok(()),
        }
    }
}

fn write_vcf(o: &Opts, fa: &fasta::Fasta, regions: &[(String, u64, u64)], build: &str, sample: &str, total: u64) -> io::Result<stats::Stats> {
    let out_err = |e: io::Error| io::Error::new(e.kind(), format!("{OUT_ERR}{e}"));
    let file = io::BufWriter::with_capacity(1 << 20, std::fs::File::create(format!("{}.tmp", o.out)).map_err(out_err)?);
    let mut out = if o.out.ends_with(".gz") {
        Out::Gz(gc_io::bgzf::MtWriter::new(file, rayon::current_num_threads().max(1), gc_io::bgzf::DEFAULT_LEVEL))
    } else {
        Out::Plain(file)
    };
    let contigs: Vec<(String, u64)> = fa.order.iter().map(|c| (c.clone(), fa.index[c].len)).collect();
    let command: Vec<String> = std::env::args().collect();
    caller::write_vcf_header(&mut out, sample, &contigs, &command.join(" ")).map_err(out_err)?;
    let mut low = if low_depth() > 0 {
        let f = io::BufWriter::with_capacity(1 << 20, std::fs::File::create(format!("{}.tmp", low_bed(o))).map_err(out_err)?);
        Some(LowOut { out: Out::Gz(gc_io::bgzf::MtWriter::new(f, 1, gc_io::bgzf::DEFAULT_LEVEL)), open: None })
    } else {
        None
    };
    let st = run_queue(o, fa, regions, build, &caller::DEFAULT, &mut out, &mut low, total)?;
    if let Some(mut l) = low {
        l.close().map_err(out_err)?;
        if let Out::Gz(w) = l.out {
            w.finish().and_then(|mut f| f.flush()).map_err(out_err)?;
        }
    }
    match out {
        Out::Plain(mut f) => f.flush().map_err(out_err)?,
        Out::Gz(w) => w.finish().and_then(|mut f| f.flush()).map_err(out_err)?,
    }
    Ok(st)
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
    stats: stats::Stats,
}

const SORT_HOLD: u64 = 10_000;

impl SortOut {
    fn new(stats: stats::Stats) -> Self {
        let dedup = crate::cfg::var("CALLWGS_DEDUP").is_ok_and(|v| v == "1");
        SortOut { on: dedup || crate::cfg::var("CALLWGS_SORT_OUT").map_or(true, |v| v != "0"), dedup, pending: vec![], stats }
    }
    fn write(&mut self, out: &mut dyn Write, calls: &[caller::Call]) -> io::Result<()> {
        for c in calls {
            self.stats.record(c);
        }
        caller::write_vcf_records(out, calls).map_err(|e| io::Error::new(e.kind(), format!("{OUT_ERR}{e}")))
    }
    /// calls of one chunk ending at `end`, chunks given in genome order
    fn push(&mut self, out: &mut dyn Write, calls: Vec<caller::Call>, end: u64) -> io::Result<()> {
        if !self.on {
            return self.write(out, &calls);
        }
        if let (Some(a), Some(b)) = (self.pending.first(), calls.first()) {
            if a.chrom != b.chrom {
                self.flush(out)?;
            }
        }
        self.pending.extend(calls);
        // a record rejected for its strand comes last, so that a call of the same variant wins
        self.pending.sort_by_key(|c| (c.allele.pos, c.filter == "Strand"));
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
        let ready = std::mem::replace(&mut self.pending, rest);
        self.write(out, &ready)
    }
    fn flush(&mut self, out: &mut dyn Write) -> io::Result<()> {
        let ready = std::mem::take(&mut self.pending);
        self.write(out, &ready)
    }
}

/// start, end and fewest reads of a stretch with low depth
type Stretch = (u64, u64, u32);
/// result of one chunk
type Done = (Vec<caller::Call>, stats::Contig, Vec<Stretch>);

/// One queue of chunks over all regions in genome order, taken by the worker
/// threads one at a time, and an in-order writer; no wait at the end of each contig and no
/// rayon range split that leaves a slow middle chunk for last. Output byte-identical.
#[allow(clippy::too_many_arguments)]
fn run_queue(o: &Opts, fa: &fasta::Fasta, regions: &[(String, u64, u64)], build: &str, p: &caller::Params, out: &mut Out, low: &mut Option<LowOut>, total: u64) -> io::Result<stats::Stats> {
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
    let nt = rayon::current_num_threads().max(1);
    let (tx, rx) = std::sync::mpsc::channel::<(usize, io::Result<Done>)>();
    let pad = 1000u64;
    std::thread::scope(|sc| -> io::Result<stats::Stats> {
        for _ in 0..nt {
            let tx = tx.clone();
            let (chunks, seqs, next) = (&chunks, &seqs, &next);
            sc.spawn(move || {
                let mut rd = reads::Reader::open(&o.bam, Some(&o.reference));
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed) as usize;
                    if i >= chunks.len() {
                        break;
                    }
                    let (ci, s, e) = chunks[i];
                    let chrom = &regions[ci].0;
                    let res = (|| -> io::Result<Done> {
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
                        let mut thin = reads::Thin::new(fe - fs);
                        let mut cov = stats::chunk(&seq, s, e, stats::par(build, chrom));
                        let mut few = (low_depth() > 0).then(|| stats::Low::new(s, e, caller::min_mapq(p)));
                        rd.fetch(chrom, fs, fe, &mut |r| {
                            stats::read(&mut cov, &r, s, e);
                            if let Some(f) = few.as_mut() {
                                f.read(&r);
                            }
                            thin.push(&mut raw, r)
                        })?;
                        caller::prof::add(4, t_f.elapsed(), raw.len() as u64);
                        let rds = caller::prepare_reads(raw, p);
                        let lo = rds.iter().map(|r| r.start).min().unwrap_or(fs).min(fs).saturating_sub(pad);
                        let hi = (rds.iter().map(|r| r.end).max().unwrap_or(fe).max(fe) + pad).min(seq.len() as u64);
                        let t_w = Instant::now();
                        let calls = caller::call_window(&rds, &seq[lo as usize..hi as usize], lo, chrom, s, e, p);
                        caller::prof::add(6, t_w.elapsed(), 1);
                        let few = few.map_or(vec![], |f| {
                            let n = low_depth();
                            // asked per base only where the number of copies can differ from two
                            if matches!(chrom.strip_prefix("chr").unwrap_or(chrom), "X" | "Y" | "M" | "MT") {
                                f.stretches(&seq, &|pos| (n * caller::copies_at(chrom, pos) as u32).div_ceil(2))
                            } else {
                                f.stretches(&seq, &|_| n)
                            }
                        });
                        cov.low = few.iter().map(|x| x.1 - x.0).sum();
                        drop(seq);
                        let mut g = seqs.lock().unwrap();
                        let l = g.1.get_mut(&ci).unwrap();
                        *l -= 1;
                        if *l == 0 {
                            g.0.remove(&ci);
                            reads::forget_references();
                        }
                        Ok((calls, cov, few))
                    })();
                    if tx.send((i, res)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(tx);
        // in-order writer: results wait in a buffer until all earlier chunks are written
        let mut buf: BTreeMap<usize, (Vec<caller::Call>, Vec<Stretch>)> = BTreeMap::new();
        let mut want = 0usize;
        let mut sorter = SortOut::new(stats::Stats::new(regions));
        let quiet = std::env::var_os("CALLWGS_QUIET").is_some();
        let (since, mut said, mut done) = (runlog::secs(), 0.0, 0u64);
        for (i, r) in rx {
            let (calls, cov, few) = r?;
            let (ci, s, e) = chunks[i];
            sorter.stats.coverage(&regions[ci].0, &cov);
            buf.insert(i, (calls, few));
            done += e - s;
            // a sign of life at most every 2 seconds
            if runlog::secs() - said >= 2.0 || done == total {
                said = runlog::secs();
                runlog::progress("call", done, total, since);
                if !quiet {
                    eprintln!("call-wgs: {:.1} % ({said:.0} s)", 100.0 * done as f64 / total as f64);
                }
            }
            while let Some((calls, few)) = buf.remove(&want) {
                if let Some(l) = low.as_mut() {
                    l.put(&regions[chunks[want].0].0, &few).map_err(|e| io::Error::new(e.kind(), format!("{OUT_ERR}{e}")))?;
                }
                sorter.push(&mut *out, calls, chunks[want].2)?;
                want += 1;
            }
        }
        sorter.flush(&mut *out)?;
        Ok(sorter.stats)
    })
}

fn main() {
    errors::install_panic_hook();
    let args: Vec<String> = std::env::args().collect();
    let rest = args.get(2..).unwrap_or(&[]);
    match args.get(1).map(String::as_str) {
        Some("--version") | Some("-V") => println!("call-wgs {} ({})", env!("CARGO_PKG_VERSION"), option_env!("CALL_WGS_COMMIT").unwrap_or("unknown")),
        Some("call") => run_call(parse(rest)),
        Some("sv") => run_sv(parse(rest)),
        Some("cnv") => run_cnv(parse(rest)),
        Some("html") => html::run(rest),
        Some("report") => report::run(rest),
        Some("diag") => runlog::diag(rest),
        Some("mcp") => mcp::run(),
        Some("bench-hmm") => caller::bench_hmm(),
        Some("faidx") => {
            let p = rest.first().unwrap_or_else(|| usage("faidx needs a FASTA file"));
            need_file(p, "reference");
            fasta::faidx(p).unwrap_or_else(|e| fail("CW-E020", &format!("{p}.fai: {e}")));
        }
        _ => usage("no command"),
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
            conf: None,
            doubt: "",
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
        let mut so = SortOut { on: true, dedup: true, pending: vec![], stats: stats::Stats::default() };
        let mut out = vec![];
        so.push(&mut out, vec![call(100, "A", "G"), call(250_058, "C", "T"), call(250_098, "G", "C")], 250_000).unwrap();
        so.push(&mut out, vec![call(249_999, "A", "AT"), call(250_098, "G", "C"), call(300_000, "T", "C")], 500_000).unwrap();
        so.flush(&mut out).unwrap();
        assert_eq!(positions(&out), vec![101, 250_000, 250_059, 250_099, 300_001]);
    }
}
