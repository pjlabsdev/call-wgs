//! `call-wgs cnv`: copy number from the read depth, for deletions and duplications of some thousand
//! bases up, also where the breakpoints lie in repeats and no read crosses them.
//!
//! Reads that start in windows of 100 bases are counted, apart for clear and unclear mapping.
//! Windows are joined to bins, corrected for their GC content and set against the autosomes. A
//! hidden Markov model over the copy numbers 0 to 6 splits every chromosome into segments; their
//! ends are then moved to the best window. X and Y are compared with the copies the sample has.
use crate::fasta::Fasta;
use crate::reads::Reader;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::io;

/// smallest window counted, and windows per bin of the model
pub const WIN: u64 = 100;
const PER_BIN: usize = 5;
const STATES: usize = 7;

/// reads that start in each window: mapping quality 20 or more, and less
#[derive(Clone, Default)]
pub struct Counts {
    pub clear: Vec<u32>,
    pub unclear: Vec<u32>,
}

#[derive(Clone, Debug)]
pub struct Segment {
    pub chrom: String,
    /// 0-based start, exclusive end
    pub start: u64,
    pub end: u64,
    pub cn: u8,
    /// copies expected here (2, or 1 on X and Y of XY)
    pub normal: u8,
    /// copies as measured (median of the bins)
    pub copies: f64,
    pub bins: usize,
    /// share of reads with unclear mapping, share of bins left out
    pub unclear: f64,
    pub gaps: f64,
    /// how much better the copy number explains the bins than the normal one (phred)
    pub qual: f64,
    pub filter: &'static str,
}

#[derive(Clone, Debug)]
pub struct Seen {
    pub reads: u64,
    /// reads per bin at two copies, spread of a bin relative to it
    pub per_bin: f64,
    pub noise: f64,
    pub x: Option<f64>,
    pub y: Option<f64>,
    pub ploidy: (u8, u8),
    /// part of the bins with known bases that no read starts in, contigs without reads
    pub empty: f64,
    pub absent: Vec<String>,
    /// median copies of every million bases, per contig (NaN without a usable bin)
    pub profile: Vec<Vec<f64>>,
}

fn short(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

pub fn autosome(c: &str) -> bool {
    short(c).parse::<u32>().is_ok_and(|n| (1..=22).contains(&n))
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, f64::total_cmp).1
}

/// counts of the whole of every contig given
pub fn count(bam: &str, reference: &str, contigs: &[(String, u64)]) -> io::Result<Vec<Counts>> {
    use rayon::prelude::*;
    const CHUNK: u64 = 2_000_000;
    let chunks: Vec<(usize, u64, u64)> = contigs.iter().enumerate().flat_map(|(i, c)| (0..c.1.div_ceil(CHUNK)).map(move |k| (i, k * CHUNK, ((k + 1) * CHUNK).min(c.1)))).collect();
    let total: u64 = contigs.iter().map(|c| c.1).sum();
    let done = std::sync::atomic::AtomicU64::new(0);
    let last = std::sync::Mutex::new(std::time::Instant::now());
    let since = crate::runlog::secs();
    let part: Vec<io::Result<Counts>> = chunks
        .par_iter()
        .with_max_len(1)
        .map_init(
            || Reader::open(bam, Some(reference)),
            |rd, &(i, s, e)| {
                let rd = rd.as_mut().map_err(|e| io::Error::new(e.kind(), e.to_string()))?;
                let n = (e - s).div_ceil(WIN) as usize;
                let mut c = Counts { clear: vec![0; n], unclear: vec![0; n] };
                rd.fetch(&contigs[i].0, s, e, &mut |r| {
                    if r.flags & 0xF04 == 0 && r.start >= s && r.start < e {
                        let w = ((r.start - s) / WIN) as usize;
                        if r.mapq >= 20 { c.clear[w] += 1 } else { c.unclear[w] += 1 }
                    }
                })?;
                let d = done.fetch_add(e - s, std::sync::atomic::Ordering::Relaxed) + e - s;
                if let Ok(mut l) = last.try_lock() {
                    if l.elapsed().as_secs_f64() >= 2.0 {
                        *l = std::time::Instant::now();
                        crate::runlog::progress("depth", d, total, since);
                    }
                }
                Ok(c)
            },
        )
        .collect();
    let mut out = vec![Counts::default(); contigs.len()];
    for (c, p) in chunks.iter().zip(part) {
        let p = p?;
        out[c.0].clear.extend(p.clear);
        out[c.0].unclear.extend(p.unclear);
    }
    Ok(out)
}

/// one bin of the model
#[derive(Clone, Copy)]
struct Bin {
    /// first window
    w: usize,
    gc: u8,
    n: f64,
    /// depth relative to two copies, NaN where the bin says nothing
    r: f64,
    /// few reads with unclear mapping
    clear: bool,
}

/// bins of a contig; those with unknown bases are left out, many unclear reads are marked. Few reads that are
/// all unclear are what a homozygous deletion leaves, so the share is taken of a typical bin at least
fn bins(c: &Counts, seq: &[u8], typical: f64) -> Vec<Bin> {
    let n = c.clear.len() / PER_BIN;
    (0..n)
        .map(|b| {
            let w = b * PER_BIN;
            let (a, z) = (w as u64 * WIN, (w + PER_BIN) as u64 * WIN);
            // the fragments that start here reach some hundred bases further
            let s = &seq[a.saturating_sub(100) as usize..((z + 200) as usize).min(seq.len())];
            let (mut gc, mut acgt) = (0u32, 0u32);
            for b in s {
                match b {
                    b'G' | b'C' => {
                        gc += 1;
                        acgt += 1;
                    }
                    b'A' | b'T' => acgt += 1,
                    _ => {}
                }
            }
            let clear: u32 = c.clear[w..w + PER_BIN].iter().sum();
            let un: u32 = c.unclear[w..w + PER_BIN].iter().sum();
            let known = acgt as usize == s.len();
            let share = un as f64 / ((clear + un) as f64).max(typical);
            Bin { w, gc: if known { (gc * 100 / acgt.max(1)) as u8 } else { 255 }, n: (clear + un) as f64, r: if known { 0.0 } else { f64::NAN }, clear: share <= 0.3 }
        })
        .collect()
}

struct Model {
    /// reads per bin at two copies for every GC percentage
    gc: Vec<f64>,
    per_bin: f64,
    noise: f64,
}

/// depth by GC content and noise, from the autosomes (all contigs if there are none)
fn learn(all: &mut [(String, Vec<Bin>)]) -> Model {
    let any = all.iter().any(|c| autosome(&c.0));
    let mut by: Vec<Vec<f64>> = vec![vec![]; 101];
    for (_, v) in all.iter().filter(|c| !any || autosome(&c.0)) {
        for b in v.iter().filter(|b| !b.r.is_nan() && b.clear && b.n > 0.0) {
            by[b.gc as usize].push(b.n);
        }
    }
    let mut every: Vec<f64> = by.iter().flatten().copied().collect();
    let per_bin = median(&mut every).max(1.0);
    // median of each percentage with its neighbours; rare ones are not used
    let mut gc = vec![0.0; 101];
    for (g, x) in gc.iter_mut().enumerate() {
        let mut v: Vec<f64> = by[g.saturating_sub(1)..(g + 2).min(101)].iter().flatten().copied().collect();
        if v.len() >= 200 {
            *x = median(&mut v);
        }
    }
    let mut diff = vec![];
    for (c, v) in all.iter_mut() {
        for b in v.iter_mut().filter(|b| !b.r.is_nan()) {
            let m = gc[b.gc as usize];
            b.r = if m >= per_bin * 0.3 { b.n / m } else { f64::NAN };
        }
        if !any || autosome(c) {
            diff.extend(v.windows(2).filter(|w| !w[0].r.is_nan() && !w[1].r.is_nan() && w[0].clear && w[1].clear && w[0].r > 0.2).map(|w| (w[1].r - w[0].r).abs()));
        }
    }
    let noise = median(&mut diff) * 1.4826 / std::f64::consts::SQRT_2;
    Model { gc, per_bin, noise: noise.max(0.02) }
}

/// log likelihood of a bin under a copy number
fn fit(r: f64, cn: usize, noise: f64) -> f64 {
    let mu = if cn == 0 { 0.01 } else { cn as f64 / 2.0 };
    let sd = noise * mu.sqrt().max(0.35);
    let z = (r - mu) / sd;
    // one bin in a hundred follows no copy number
    (0.99 * (-0.5 * z * z).exp() / (sd * 2.506_628) + 0.01 / 4.0).ln()
}

/// most probable copy numbers of the bins that count
fn viterbi(r: &[f64], normal: usize, noise: f64, switch: f64) -> Vec<u8> {
    let mut back: Vec<[u8; STATES]> = Vec::with_capacity(r.len());
    let start = |c: usize| if c == normal { 0.0 } else { -switch };
    let mut p: Vec<f64> = (0..STATES).map(start).collect();
    for x in r {
        let mut q = vec![0.0; STATES];
        let mut b = [0u8; STATES];
        for c in 0..STATES {
            let (mut best, mut from) = (f64::MIN, 0);
            for (a, pa) in p.iter().enumerate() {
                // coming back to the normal number costs nothing much, leaving it does
                let t = if a == c { 0.0 } else if c == normal { -1.0 } else { -switch };
                if pa + t > best {
                    (best, from) = (pa + t, a);
                }
            }
            q[c] = best + fit(*x, c, noise);
            b[c] = from as u8;
        }
        back.push(b);
        p = q;
    }
    let mut c = (0..STATES).max_by(|a, b| p[*a].total_cmp(&p[*b])).unwrap_or(normal) as u8;
    let mut out = vec![0; r.len()];
    for i in (0..r.len()).rev() {
        out[i] = c;
        c = back[i][c as usize];
    }
    out
}

pub struct Opts {
    /// cost of leaving the normal copy number (natural log)
    pub switch: f64,
    pub min_len: u64,
    /// largest fraction of reads with unclear mapping in a segment that passes
    pub unclear: f64,
    /// quality from which a duplication passes in spite of unclear reads
    pub repeat_qual: f64,
    /// pieces of a duplication are joined over a gap of this part of the shorter one
    pub join: f64,
    /// from this length on a stretch without reads is missing data, not a deletion
    pub empty: u64,
}

impl Opts {
    pub fn from_env() -> Opts {
        let num = |v: Result<String, std::env::VarError>, d: f64| v.ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        Opts { switch: num(crate::cfg::var("CALLWGS_CNV_SWITCH"), 20.0), min_len: num(crate::cfg::var("CALLWGS_CNV_MIN_LEN"), 2000.0) as u64, unclear: num(crate::cfg::var("CALLWGS_CNV_UNCLEAR"), 0.05), repeat_qual: num(crate::cfg::var("CALLWGS_CNV_REPEAT_QUAL"), 600.0), join: num(crate::cfg::var("CALLWGS_CNV_JOIN"), 1.0), empty: num(crate::cfg::var("CALLWGS_CNV_EMPTY"), 1_000_000.0) as u64 }
    }
}

pub const SCHEMA: &str = "genome.cnv.v1";

/// filter, reason
pub const FILTERS: [(&str, &str); 4] = [
    ("NoReads", "long stretch without reads: not in the data"),
    ("Short", "shorter than the smallest length the read depth can show"),
    ("Repeats", "more than half of the segment has unknown bases or unclear reads, or too many of its reads map to several places"),
    ("LowQual", "the depth fits no whole copy number well, or hardly better than the normal one"),
];

/// lower ends of the length classes
pub const SIZES: [u64; 7] = [2_000, 5_000, 10_000, 20_000, 50_000, 100_000, 1_000_000];

/// CALLWGS_CNV_SURE=150: every duplication that passes is marked UNSURE (HG002: two of three are not in
/// the truth, and no measured value tells them apart), and a deletion below this quality. Deletions of
/// 2,000 bases or more in HG002, real/false: 283/31 altogether, 217/10 from 150 up. 0: no marks
static SURE: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CNV_SURE").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

pub fn unsure(s: &Segment) -> bool {
    *SURE > 0.0 && s.filter == "PASS" && (s.cn > s.normal || s.qual < *SURE)
}

fn kind(s: &Segment) -> &'static str {
    if s.cn < s.normal { "deletion" } else { "duplication" }
}

/// the numbers of PREFIX.json
pub fn summary(v: &[Segment], seen: &Seen, contigs: &[(String, u64)]) -> Value {
    let r2 = |x: f64| (x * 100.0).round() / 100.0;
    let pass: Vec<&Segment> = v.iter().filter(|s| s.filter == "PASS").collect();
    let of = |k: &str| {
        let v: Vec<&&Segment> = pass.iter().filter(|s| kind(s) == k).collect();
        let sizes: Vec<usize> = (0..SIZES.len()).map(|i| v.iter().filter(|s| { let l = s.end - s.start; l >= SIZES[i] && SIZES.get(i + 1).is_none_or(|e| l < *e) }).count()).collect();
        json!({"n": v.len(), "unsure": v.iter().filter(|s| unsure(s)).count(), "bases": v.iter().map(|s| s.end - s.start).sum::<u64>(), "sizes": sizes})
    };
    let mut by_len = pass.clone();
    by_len.sort_by_key(|s| std::cmp::Reverse(s.end - s.start));
    json!({
        "records": v.len(), "pass": pass.len(), "filtered": v.len() - pass.len(),
        "deletion": of("deletion"), "duplication": of("duplication"), "size_from": SIZES,
        "reads": seen.reads, "bin": WIN * PER_BIN as u64, "reads_per_bin": seen.per_bin, "noise": (seen.noise * 1000.0).round() / 1000.0,
        "without_reads": (seen.empty * 1000.0).round() / 1000.0, "contigs_without_reads": seen.absent,
        "copies_x": seen.x.map(r2), "copies_y": seen.y.map(r2), "ploidy_x": seen.x.map(|_| seen.ploidy.0), "ploidy_y": seen.y.map(|_| seen.ploidy.1),
        "longest": by_len.iter().take(20).map(|s| json!({"contig": s.chrom, "start": s.start + 1, "end": s.end, "kind": kind(s), "length": s.end - s.start, "copies": s.cn, "normal": s.normal, "measured": r2(s.copies)})).collect::<Vec<_>>(),
        "contigs": contigs.iter().zip(&seen.profile).map(|(c, p)| {
            let n = |k: &str| pass.iter().filter(|s| s.chrom == c.0 && kind(s) == k).count();
            json!({"contig": c.0, "deletion": n("deletion"), "duplication": n("duplication"), "profile": p.iter().map(|x| if x.is_nan() { Value::Null } else { json!(r2(*x)) }).collect::<Vec<_>>()})
        }).collect::<Vec<_>>(),
    })
}

pub fn write_vcf(f: &mut dyn io::Write, sample: &str, contigs: &[(String, u64)], reference: &str, v: &[Segment], fa: &Fasta) -> io::Result<()> {
    writeln!(f, "##fileformat=VCFv4.2\n##source=call-wgs {} cnv\n##reference={}", env!("CARGO_PKG_VERSION"), reference.rsplit(['/', '\\']).next().unwrap_or(reference))?;
    for (n, l) in contigs {
        writeln!(f, "##contig=<ID={n},length={l}>")?;
    }
    writeln!(f, "##ALT=<ID=DEL,Description=\"Fewer copies than normal\">\n##ALT=<ID=DUP,Description=\"More copies than normal\">")?;
    for (id, d) in FILTERS {
        writeln!(f, "##FILTER=<ID={id},Description=\"{}{}\">", d[..1].to_uppercase(), &d[1..])?;
    }
    for l in [
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"DEL or DUP\">",
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length, negative for deletions\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Last base\">",
        "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Ends from the read depth, on about 100 to 500 bases\">",
        "##INFO=<ID=UNSURE,Number=0,Type=Flag,Description=\"Passed, but not certain: every duplication, and deletions of low quality\">",
        "##INFO=<ID=BINS,Number=1,Type=Integer,Description=\"Bins of 500 bases that count\">",
        "##INFO=<ID=GAPS,Number=1,Type=Float,Description=\"Fraction of bins left out (unknown bases or unclear mapping)\">",
        "##INFO=<ID=UNCLEAR,Number=1,Type=Float,Description=\"Fraction of reads with mapping quality below 20\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype; . where the copies do not tell the alleles\">",
        "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">",
        "##FORMAT=<ID=NC,Number=1,Type=Integer,Description=\"Copies expected here (X and Y by the sample)\">",
        "##FORMAT=<ID=CNF,Number=1,Type=Float,Description=\"Copies as measured\">",
    ] {
        writeln!(f, "{l}")?;
    }
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")?;
    let mut seq: (String, Vec<u8>) = Default::default();
    for s in v {
        if seq.0 != s.chrom {
            seq = (s.chrom.clone(), fa.contig(&s.chrom)?);
        }
        // the base before the segment, as VCF wants it for symbolic alleles
        let pos = s.start.max(1);
        let del = s.cn < s.normal;
        let gt = match (s.normal, s.cn) {
            (1, _) => "1",
            (2, 0) => "1/1",
            (2, 1) | (2, 3) => "0/1",
            _ => "./1",
        };
        let len = (s.end - s.start) as i64;
        let kd = if del { "DEL" } else { "DUP" };
        writeln!(
            f,
            "{}\t{pos}\t.\t{}\t<{kd}>\t{:.0}\t{}\tSVTYPE={kd};SVLEN={};END={};IMPRECISE{};BINS={};GAPS={:.2};UNCLEAR={:.2}\tGT:CN:NC:CNF\t{gt}:{}:{}:{:.2}",
            s.chrom, seq.1[pos as usize - 1] as char, s.qual.clamp(0.0, 9999.0), s.filter, if del { -len } else { len }, s.end, if unsure(s) { ";UNSURE" } else { "" }, s.bins, s.gaps, s.unclear, s.cn, s.normal, s.copies
        )?;
    }
    Ok(())
}

pub fn segments(contigs: &[(String, u64)], counts: &[Counts], fa: &Fasta, o: &Opts) -> io::Result<(Vec<Segment>, Seen)> {
    use rayon::prelude::*;
    let mut every: Vec<f64> = counts.iter().flat_map(|c| (0..c.clear.len() / PER_BIN).map(|b| (b * PER_BIN..(b + 1) * PER_BIN).map(|w| c.clear[w] + c.unclear[w]).sum::<u32>() as f64)).filter(|n| *n > 0.0).collect();
    let typical = median(&mut every).max(1.0);
    drop(every);
    let build = crate::stats::build(["chr1", "1"].iter().find_map(|c| fa.index.get(*c)).map(|e| e.len));
    let mut all: Vec<(String, Vec<Bin>)> = contigs.par_iter().zip(counts).map(|(c, n)| Ok((c.0.clone(), bins(n, &fa.contig(&c.0)?, typical)))).collect::<io::Result<_>>()?;
    let m = learn(&mut all);
    let level = |name: &str| {
        let mut v: Vec<f64> = all.iter().filter(|c| short(&c.0) == name).flat_map(|c| c.1.iter().filter(|b| b.clear && !b.r.is_nan()).map(|b| b.r)).collect();
        (v.len() > 1000).then(|| median(&mut v) * 2.0)
    };
    let per_mb = 1_000_000 / (WIN as usize * PER_BIN);
    let profile = all.iter().map(|c| c.1.chunks(per_mb).map(|b| {
        let mut v: Vec<f64> = b.iter().filter(|b| b.clear && !b.r.is_nan()).map(|b| b.r).collect();
        if v.len() < per_mb / 10 { f64::NAN } else { median(&mut v) * 2.0 }
    }).collect()).collect();
    // a file that holds only a part of the genome; Y is empty in many samples
    let (mut empty, mut known, mut absent) = (0usize, 0usize, vec![]);
    for (c, v) in all.iter().filter(|c| short(&c.0) != "Y") {
        let v: Vec<&Bin> = v.iter().filter(|b| !b.r.is_nan()).collect();
        let e = v.iter().filter(|b| b.n == 0.0).count();
        // a few stray reads (mates mapped elsewhere) do not make a chromosome readable
        if e * 100 >= v.len() * 99 && e > 0 {
            absent.push(c.clone());
        }
        (empty, known) = (empty + e, known + v.len());
    }
    let empty = empty as f64 / known.max(1) as f64;
    // without reads on X, Y says nothing either: the file holds only a part of the genome
    let partial = absent.iter().any(|c| short(c) == "X");
    let (x, y) = if partial { (None, None) } else { (level("X"), level("Y")) };
    let ploidy = (x.map_or(2, |x| x.round().clamp(1.0, 4.0) as u8), y.map_or(0, |y| y.round().clamp(0.0, 3.0) as u8));
    let seen = Seen { reads: counts.iter().map(|c| c.clear.iter().chain(&c.unclear).map(|x| *x as u64).sum::<u64>()).sum(), per_bin: m.per_bin, noise: m.noise, x, y, ploidy, empty, absent, profile };
    let out: Vec<Vec<Segment>> = all
        .par_iter()
        .zip(counts)
        .map(|((chrom, v), c)| {
            let normal = match short(chrom) {
                "X" => ploidy.0,
                "Y" => ploidy.1,
                _ => 2,
            };
            // X and Y share the pseudoautosomal regions: the reads of both lie on X there
            let par = crate::stats::par(build, chrom);
            let at = |b: &Bin| par.iter().position(|p| { let x = b.w as u64 * WIN; x + WIN * PER_BIN as u64 > p.0 && x < p.1 });
            let x = short(chrom) == "X";
            let mut out = vec![];
            // no statement about a chromosome without reads
            if seen.absent.contains(chrom) || partial && short(chrom) == "Y" {
                return out;
            }
            for piece in v.chunk_by(|a, b| at(a) == at(b)) {
            let normal = match (at(&piece[0]), x) {
                (None, _) => normal,
                (Some(_), true) => ploidy.0 + ploidy.1,
                (Some(_), false) => 0,
            };
            if normal == 0 || normal as usize >= STATES {
                continue;
            }
            // Deletions are read from the bins with clear reads: elsewhere the other copies of a
            // repeat fill the gap. Duplications are read from all bins, since the reads of the
            // additional copy spread over the same places.
            for del in [true, false] {
            let used: Vec<&Bin> = piece.iter().filter(|b| !b.r.is_nan() && (b.clear || !del)).collect();
            let r: Vec<f64> = used.iter().map(|b| b.r).collect();
            let mut cn = viterbi(&r, normal as usize, m.noise, o.switch);
            if !del {
                join(&mut cn, &r, normal, o.join);
            }
            let mut i = 0;
            while i < cn.len() {
                let mut j = i + 1;
                // a stretch without usable bins ends a segment only when it is long
                while j < cn.len() && cn[j] == cn[i] && used[j].w - used[j - 1].w < PER_BIN * 200 {
                    j += 1;
                }
                if cn[i] != normal && (cn[i] < normal) == del {
                    out.push(segment(chrom, c, &used, &r, i, j, cn[i], normal, &m, o));
                }
                i = j;
            }
            }
            }
            out.sort_by_key(|s| (s.start, s.end));
            out
        })
        .collect();
    Ok((out.into_iter().flatten().collect(), seen))
}

/// In repeats a duplication falls into pieces of different copy number with normal bins between
/// them. Neighbouring pieces become one when the gap is at most `share` of the shorter one.
fn join(cn: &mut [u8], r: &[f64], normal: u8, share: f64) {
    let mut runs: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < cn.len() {
        let up = cn[i] > normal;
        let n = cn[i..].iter().take_while(|c| (**c > normal) == up).count();
        if up {
            runs.push((i, i + n));
        }
        i += n;
    }
    let mut k = 1;
    while k < runs.len() {
        let (a, b) = (runs[k - 1], runs[k]);
        if (b.0 - a.1) as f64 <= share * (a.1 - a.0).min(b.1 - b.0) as f64 {
            runs[k - 1].1 = b.1;
            runs.remove(k);
            // the longer piece may now reach the one before
            k = (k - 1).max(1);
        } else {
            k += 1;
        }
    }
    for (a, b) in runs {
        if cn[a..b].iter().any(|c| *c != cn[a]) {
            let c = (median(&mut r[a..b].to_vec()) * 2.0).round().clamp(normal as f64 + 1.0, STATES as f64 - 1.0) as u8;
            cn[a..b].fill(c);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn segment(chrom: &str, c: &Counts, used: &[&Bin], r: &[f64], i: usize, j: usize, cn: u8, normal: u8, m: &Model, o: &Opts) -> Segment {
    // ends: the window where the counts change best from one copy number to the other
    let edge = |w: usize, before: u8, after: u8| -> usize {
        let (a, z) = (w.saturating_sub(PER_BIN), (w + PER_BIN).min(c.clear.len()));
        let k = m.per_bin / PER_BIN as f64 / 2.0;
        let mu = |w: usize, cn: u8| {
            let g = used[i..j].iter().chain(used[i.saturating_sub(1)..i].iter()).find(|b| b.w <= w && w < b.w + PER_BIN).map_or(1.0, |b| m.gc[b.gc as usize] / m.per_bin);
            (k * g * cn as f64).max(0.1)
        };
        let ll = |w: usize, cn: u8| {
            let n = (c.clear[w] + c.unclear[w]) as f64;
            let l = mu(w, cn);
            n * l.ln() - l
        };
        let mut best = (f64::MIN, w);
        for s in a..=z {
            let t: f64 = (a..s).map(|w| ll(w, before)).sum::<f64>() + (s..z).map(|w| ll(w, after)).sum::<f64>();
            if t > best.0 {
                best = (t, s);
            }
        }
        best.1
    };
    let (first, last) = (used[i].w, used[j - 1].w + PER_BIN);
    let start = edge(first, normal, cn);
    let end = edge(last, cn, normal).max(start + 1);
    let mut v = r[i..j].to_vec();
    let copies = median(&mut v) * 2.0;
    let qual = r[i..j].iter().map(|x| fit(*x, cn as usize, m.noise) - fit(*x, normal as usize, m.noise)).sum::<f64>() * 10.0 / std::f64::consts::LN_10;
    let span = (last - first) / PER_BIN;
    let gaps = 1.0 - (j - i) as f64 / span.max(1) as f64;
    let (un, n) = (start..end).fold((0u64, 0u64), |a, w| (a.0 + c.unclear[w] as u64, a.1 + (c.unclear[w] + c.clear[w]) as u64));
    let unclear = un as f64 / (n as f64).max((end - start) as f64 * m.per_bin / PER_BIN as f64);
    let len = (end - start) as u64 * WIN;
    let filter = if len >= o.empty && n * 100_000 <= len {
        "NoReads"
    } else if len < o.min_len {
        "Short"
    } else if gaps > 0.5 || unclear > o.unclear && (cn < normal || qual < o.repeat_qual) {
        "Repeats"
    } else if qual < 50.0 || (copies - cn as f64).abs() > 0.35 {
        "LowQual"
    } else {
        "PASS"
    };
    Segment { chrom: chrom.to_string(), start: start as u64 * WIN, end: end as u64 * WIN, cn, normal, copies, bins: j - i, unclear, gaps, qual, filter }
}

/// counts from a text file (contig, window, clear, unclear) instead of an alignment file, to
/// measure on genomes that are not on this computer
pub fn read_counts(path: &str, contigs: &[(String, u64)]) -> io::Result<Vec<Counts>> {
    use io::BufRead;
    let mut out: Vec<Counts> = contigs.iter().map(|c| Counts { clear: vec![0; c.1.div_ceil(WIN) as usize], unclear: vec![0; c.1.div_ceil(WIN) as usize] }).collect();
    let at: BTreeMap<&str, usize> = contigs.iter().enumerate().map(|(i, c)| (c.0.as_str(), i)).collect();
    for l in io::BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(path)?)).lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        let bad = || io::Error::other(format!("{path}: {l}"));
        let Some(i) = at.get(f[0]) else { continue };
        let w: usize = f[1].parse().map_err(|_| bad())?;
        if w < out[*i].clear.len() {
            out[*i].clear[w] = f[2].parse().map_err(|_| bad())?;
            out[*i].unclear[w] = f[3].parse().map_err(|_| bad())?;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// counts of a simulated sample: het deletion, duplication, one X and a stretch of unclear reads
    #[test]
    fn finds_copy_numbers() {
        let dir = std::env::temp_dir().join(format!("callwgs-cnv-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("r.fa").to_string_lossy().into_owned();
        let mut x = 5u64;
        let mut rnd = |n: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) % n
        };
        let contigs = vec![("chr1".to_string(), 3_000_000u64), ("chrX".to_string(), 1_000_000), ("chr3".to_string(), 1_500_000)];
        let mut text = String::new();
        for (c, n) in &contigs {
            text.push_str(&format!(">{c}\n"));
            for _ in 0..n / 100 {
                text.extend((0..100).map(|_| b"ACGT"[rnd(4) as usize] as char));
                text.push('\n');
            }
        }
        std::fs::write(&fa, text).unwrap();
        crate::fasta::faidx(&fa).unwrap();
        let mut counts: Vec<Counts> = contigs.iter().map(|c| Counts { clear: vec![0; (c.1 / WIN) as usize], unclear: vec![0; (c.1 / WIN) as usize] }).collect();
        for (i, c) in counts.iter_mut().enumerate() {
            for w in 0..c.clear.len() {
                let at = w as u64 * WIN;
                let copies = match (i, at) {
                    (1, _) => 1,
                    (2, _) => 0,
                    (_, 1_000_300..1_010_300) => 1,
                    (_, 2_000_000..2_020_000) => 3,
                    _ => 2,
                };
                // binomial: 24 reads per window at two copies
                let n = (0..copies * 24).filter(|_| rnd(2) == 0).count() as u32;
                if i == 0 && (2_500_000..2_510_000).contains(&at) { c.unclear[w] = n / 4 } else { c.clear[w] = n }
            }
        }
        let (v, seen) = segments(&contigs, &counts, &Fasta::open(&fa).unwrap(), &Opts { switch: 20.0, min_len: 2000, unclear: 0.05, repeat_qual: 600.0, join: 1.0, empty: 1_000_000 }).unwrap();
        assert_eq!(seen.ploidy, (1, 0));
        // a chromosome without reads is missing data, not a deletion
        assert!(v.iter().all(|s| s.chrom != "chr3"));
        assert_eq!(seen.absent, ["chr3"]);
        assert!((seen.empty - 0.27).abs() < 0.01, "{}", seen.empty);
        let got: Vec<_> = v.iter().filter(|s| s.filter == "PASS").map(|s| (s.chrom.as_str(), s.cn, s.normal)).collect();
        assert_eq!(got, [("chr1", 1, 2), ("chr1", 3, 2)], "{v:?}");
        for (s, (a, b)) in v.iter().filter(|s| s.filter == "PASS").zip([(1_000_300u64, 1_010_300u64), (2_000_000, 2_020_000)]) {
            assert!(s.start.abs_diff(a) <= 300 && s.end.abs_diff(b) <= 300, "{s:?}");
        }
        // the report part and the page of this result
        let mut rep = summary(&v, &seen, &contigs);
        for (k, x) in [("schema", json!(SCHEMA)), ("version", json!("9")), ("sample", json!("S1")), ("reference", json!({"name": "r.fa", "build": "GRCh38"})), ("regions", json!("all chromosomes"))] {
            rep[k] = x;
        }
        let p = dir.join("S1").to_string_lossy().into_owned();
        std::fs::write(format!("{p}.json"), rep.to_string()).unwrap();
        crate::html::write(&p).unwrap();
        let part: Value = serde_json::from_str(&std::fs::read_to_string(format!("{p}.report.json")).unwrap()).unwrap();
        assert_eq!(part["quality"]["ok"], false);
        for de in [true, false] {
            let t = crate::report::text(&part, de);
            assert!(["{ $", "[sec-", "[k-", "[col-", "[f-", "[q-", "[val"].iter().all(|x| !t.contains(x)), "{t}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
