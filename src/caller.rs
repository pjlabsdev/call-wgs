//! Small-variant caller for the BRCA1/BRCA2 regions (SNVs and indels), built like the core of GATK
//! HaplotypeCaller without de-novo assembly. Research use only.
//!
//! 1. Reads: MAPQ >= 5 (CALLWGS_MIN_MAPQ); secondary, duplicate and QC-fail records skipped. Clipped as GATK and 1.1:
//!    bases past the fragment end (adapter), low-quality ends (< Q10), poly-G read-through tails.
//!    Where two mates of a fragment overlap and disagree, both bases get quality 0.
//! 2. Candidates from the alignments: mismatches with base quality >= 10, insertions and deletions
//!    (left-normalised), kept with >= 2 supporting fragments; candidates closer than 40 bp form a
//!    cluster (at most the 5 best supported), and every combination of non-overlapping candidates
//!    of a cluster is a haplotype.
//! 3. Every read over a cluster is aligned to every haplotype with a pair-HMM (global in the read,
//!    local in the haplotype): base qualities as error rates (below Q18 counted as Q6, capped at
//!    MAPQ, as GATK), gap open from GATK's CONSERVATIVE PCR indel model (Q40, lower in repeats of the
//!    read), gap continuation Q10; soft clips of 20 or more bases are uninformative.
//! 4. An indel (with CALLWGS_STRAND_ML=0 also an SNV) supported only by reads of one strand while reads of the other strand cover it
//!    against it (Fisher > Q20) is an artifact (homopolymer phasing errors); its haplotypes go.
//! 5. Overlapping alleles form a site; per site the read likelihoods are marginalised over the
//!    haplotypes (best haplotype with the allele, without it), as GATK, and the diploid genotypes are
//!    scored with GATK's priors (heterozygosity 0.001 SNV, 1.25e-4 indel). QUAL = phred
//!    P(0/0 | reads); called when QUAL >= 30 and the best genotype is not 0/0; two different alleles
//!    at one site give one record with genotype 1/2.
//! 6. Filters as GATK hard filters: QD < 2, FS > 60 (SNV) / > 200 (indel); SOR only reported.
use crate::assemble;
use crate::reads::{Op, Read};
use std::collections::HashMap;
use std::io;

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Allele {
    pub pos: u64, // 0-based position of the first REF base (VCF POS - 1)
    pub r#ref: Vec<u8>,
    pub alt: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct Call {
    pub chrom: String,
    pub allele: Allele,
    pub alt2: Option<Vec<u8>>, // second ALT of a multi-allelic record (genotype 1/2)
    pub filter: String,
    pub fs: f64,
    pub sor: f64,
    pub qual: f64,
    pub gt: (u8, u8),
    pub gq: u32,
    pub ad: (u32, u32),
    pub dp: u32,
    /// probabilities of the learned models: variant real, written genotype right (INFO PV, PG)
    pub conf: Option<(f32, f32)>,
    /// what the reads themselves say against the genotype (INFO DOUBT), empty if nothing
    pub doubt: &'static str,
    /// features for a learned call model (CALLWGS_FEATURES=1), written as INFO FT
    pub feat: Vec<f32>,
}

/// CALLWGS_SURE=P: a call is unsure (INFO flag UNSURE) when the learned models give it less than P,
/// for the variant or for the genotype; 0 writes neither the flag nor the probabilities
static SURE: std::sync::LazyLock<f32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SURE").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

impl Call {
    pub fn unsure(&self) -> bool {
        self.conf.is_some_and(|(v, g)| v.min(g) < *SURE || !self.doubt.is_empty())
    }
}

/// CALLWGS_SHARE_P=P: a heterozygous SNV whose reads carry it less often than half would do with
/// probability P is unsure (DOUBT=SHARE). Of 16 SNVs of HG003 and HG004 (chr20) that both models held for
/// certain and the truth does not have, 15 were in none of the relatives and most in about a
/// quarter of the reads: mutations of the cell line, or of a part of the body's cells
static SHARE_P: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SHARE_P").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

/// CALLWGS_FEW_P=P: a homozygous call is unsure (DOUBT=FEW) while a heterozygous site would show so few
/// reads of the other allele with more than probability P; 0.0005 asks for 11 reads without exception.
/// HG006 and HG007, chr14 at 30x: 20 of 25 false SNVs that the models held for certain were homozygous
/// calls, 19 of them from 6 to 10 reads
static FEW_P: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_FEW_P").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

/// CALLWGS_COPIES=1: copies of X and Y outside the pseudoautosomal regions, from the depth of the
/// sample. Where there is one (also chrM), a call with two alleles is unsure (DOUBT=COPIES), and a
/// homozygous one needs no reads to rule out a second allele; where there is none (Y without a Y),
/// every call is unsure
static COPIES: std::sync::OnceLock<(Option<u8>, Option<u8>, &'static str)> = std::sync::OnceLock::new();

pub fn set_copies(d: crate::reads::Depth, build: &'static str) -> (Option<u8>, Option<u8>) {
    let of = |v: Option<f64>| d.auto.filter(|a| *a > 0.0).zip(v).map(|(a, v)| v / a);
    let x = of(d.x).and_then(|r| if (0.4..=0.65).contains(&r) { Some(1) } else if r > 0.8 { Some(2) } else { None });
    let y = of(d.y).and_then(|r| if r < 0.1 { Some(0) } else if (0.3..=0.65).contains(&r) { Some(1) } else { None });
    let on = crate::cfg::var("CALLWGS_COPIES").is_ok_and(|v| v == "1");
    let c = COPIES.get_or_init(|| if on { (x, y, build) } else { (None, None, "") });
    (c.0, c.1)
}

/// copies of a place in this sample: 2 unless `set_copies` found otherwise
pub fn copies_at(chrom: &str, pos: u64) -> u8 {
    let Some((x, y, build)) = COPIES.get().filter(|c| !c.2.is_empty()) else { return 2 };
    match chrom.strip_prefix("chr").unwrap_or(chrom) {
        "M" | "MT" => 1,
        n @ ("X" | "Y") if !crate::stats::par(build, chrom).iter().any(|p| pos >= p.0 && pos < p.1) => if n == "X" { x.unwrap_or(2) } else { y.unwrap_or(2) },
        _ => 2,
    }
}

/// CALLWGS_SHARE_REF_P=P: a heterozygous call is unsure (DOUBT=SHARE) as well when so few reads show
/// the reference allele have less than this probability
static SHARE_REF_P: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SHARE_REF_P").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

/// CALLWGS_SURE_GQ=N: a call whose read likelihoods give a genotype quality below N is unsure
/// (DOUBT=GQ), also when the models hold it for certain
static SURE_GQ: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SURE_GQ").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// CALLWGS_HIGH_DEPTH=K: a call with more reads than the mean depth of the sample and K standard
/// deviations is unsure (DOUBT=DEPTH): there the reads of two copies of a sequence lie on one place,
/// and their differences look like heterozygous variants. The deviation is that of a random draw
/// and of the depth between the 200 places, so that uneven samples get a higher limit.
static HIGH_DEPTH: std::sync::OnceLock<f64> = std::sync::OnceLock::new();

pub fn set_high_depth(d: crate::reads::Depth) -> Option<f64> {
    let k: f64 = crate::cfg::var("CALLWGS_HIGH_DEPTH").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
    let limit = d.auto.filter(|_| k > 0.0).map(|m| m + k * (m + d.spread * d.spread).sqrt())?;
    Some(*HIGH_DEPTH.get_or_init(|| limit))
}

/// CALLWGS_OTHER_LEN=X: an indel is unsure (DOUBT=LENGTH) when one other length, neither the
/// reference nor a called one, is in at least X of the reads that span it (and in 3 or more): mostly
/// a second allele that was missed in a repeat
static OTHER_LEN: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_OTHER_LEN").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

/// probability of `a` or fewer of `n` reads when each allele gives half of them
pub fn half_or_less(a: u32, n: u32) -> f64 {
    if n > 1000 {
        return if a as f64 >= n as f64 * 0.4 { 1.0 } else { 0.0 };
    }
    let mut term = 0.5f64.powi(n as i32);
    let mut sum = term;
    for i in 0..a.min(n) {
        term *= (n - i) as f64 / (i + 1) as f64;
        sum += term;
    }
    sum
}

/// reads that span an indel with the repeat it lies in, and the most frequent length change among
/// them that the genotype does not explain
fn other_length<'a>(rds: impl Iterator<Item = &'a Read>, rf: &[u8], off: u64, a: &Allele, alt2: Option<&Vec<u8>>, gt: (u8, u8)) -> (u32, u32) {
    let size = |x: &[u8]| if x == b"*" { 0 } else { x.len() as i64 - a.r#ref.len() as i64 };
    let mut known = vec![size(&a.alt)];
    known.extend(alt2.map(|x| size(x)));
    if gt == (0, 1) {
        known.push(0);
    }
    let unit: &[u8] = if known[0] > 0 { &a.alt[1..] } else { &a.r#ref[1..] };
    let unit = &unit[..unit.len().min(known[0].unsigned_abs() as usize)];
    if unit.is_empty() {
        return (0, 0);
    }
    let from = a.pos + 1;
    let run = rf[(from - off) as usize..].iter().zip(unit.iter().cycle()).take(300).take_while(|(x, y)| x.eq_ignore_ascii_case(y)).count();
    let to = from + run.max(a.r#ref.len()) as u64;
    let mut seen: std::collections::BTreeMap<i64, u32> = Default::default();
    for r in rds.filter(|r| r.mapq >= 20 && r.start + 6 <= from && r.end >= to + 6) {
        let (mut x, mut net) = (r.start, 0i64);
        for &(op, l) in &r.cigar {
            let here = x + 3 >= from && x <= to + 3;
            match op {
                Op::Match => x += l as u64,
                Op::Ins if here => net += l as i64,
                Op::Del | Op::Skip => {
                    net -= if here { l as i64 } else { 0 };
                    x += l as u64;
                }
                _ => {}
            }
        }
        *seen.entry(net).or_default() += 1;
    }
    (seen.values().sum(), seen.iter().filter(|(k, _)| !known.contains(k)).map(|(_, n)| *n).max().unwrap_or(0))
}

pub struct Params {
    pub min_mapq: u8,
    pub min_base_q: u8,
    pub min_support: u32,
    pub call_qual: f64,
    pub het_snv: f64,
    pub het_indel: f64,
    pub flank: usize,
    pub low_base_q: u8,
    pub long_clip: u32,
    pub assemble: bool,          // local de-novo assembly of every cluster window
    pub max_haplotypes: usize,   // haplotypes per cluster at most (combinations first)          // soft clips of at least this length are uninformative          // base qualities below this count as Q6 in the pair-HMM (GATK: 18)
    pub strand_support_min: u32, // one-strand allele: at least this many supporting reads,
    pub strand_other_min: u32,   // at least this many reads of the other strand against it,
    pub strand_fs: f64,          // and Fisher strand test above this (phred)
    pub strand_fs_two_alleles: f64, // the same test for one allele of a 1/2 genotype (p < 0.05)
    pub stutter_tract: usize,    // indel sites in repeat tracts of at least this length (bp)
    pub stutter_cap: f64,        // get per-read evidence capped at this (log10)
    pub window_margin: u64,      // candidates this far beyond a window still join its clusters
}

pub const DEFAULT: Params =
    Params { min_mapq: 20, min_base_q: 10, min_support: 2, call_qual: 30.0, het_snv: 1e-3, het_indel: 1.25e-4, flank: 150,
             low_base_q: 18, long_clip: 20, assemble: true, max_haplotypes: 64, strand_support_min: 4, strand_other_min: 8, strand_fs: 20.0, strand_fs_two_alleles: 13.0, stutter_tract: 10, stutter_cap: 2.0, window_margin: 300 };

/// What the reads of one side (reference or alternative) look like, as features of the call model:
/// sums of mapping quality, further mismatches (Q20+, not the called variant), base quality at the
/// variant, distance to the nearer read end, proper pair, clipped 10+ bases
#[derive(Default)]
struct ReadGroup {
    n: u32,
    sum: [f32; 6],
}

impl ReadGroup {
    fn mean(&self, i: usize) -> f32 {
        if self.n == 0 { -1.0 } else { self.sum[i] / self.n as f32 }
    }
    fn add(&mut self, r: &Read, rf: &[u8], off: u64, own: &[u64]) {
        let (mut q, mut p, mut mism) = (0usize, r.start, 0);
        let mut at: Option<usize> = None;
        for &(op, n) in &r.cigar {
            let n = n as usize;
            match op {
                Op::Match => {
                    if let Some(&o) = own.first() {
                        if at.is_none() && o >= p && o < p + n as u64 {
                            at = Some(q + (o - p) as usize);
                        }
                    }
                    for i in 0..n {
                        let x = p + i as u64;
                        if x < off || (x - off) as usize >= rf.len() || r.qual[q + i] < 20 {
                            continue;
                        }
                        let (a, b) = (r.seq[q + i].to_ascii_uppercase(), rf[(x - off) as usize].to_ascii_uppercase());
                        mism += (a != b && a != b'N' && b != b'N' && !own.contains(&x)) as u32;
                    }
                    q += n;
                    p += n as u64;
                }
                Op::Ins | Op::SoftClip => q += n,
                Op::Del | Op::Skip => p += n as u64,
                _ => {}
            }
        }
        let clip = |c: Option<&(Op, u32)>| c.is_some_and(|c| c.0 == Op::SoftClip && c.1 >= 10);
        let end = at.map_or(0, |a| a.min(r.seq.len() - 1 - a));
        let v = [r.mapq as f32, mism as f32, at.map_or(0.0, |a| r.qual[a] as f32), end as f32, (r.flags & 2 != 0) as u8 as f32, (clip(r.cigar.first()) || clip(r.cigar.last())) as u8 as f32];
        self.n += 1;
        for (s, x) in self.sum.iter_mut().zip(v) {
            *s += x;
        }
    }
}

/// reads from this mapping quality on are used
pub fn min_mapq(p: &Params) -> u8 {
    MIN_MAPQ.unwrap_or(p.min_mapq)
}

fn usable(r: &Read, p: &Params) -> bool {
    // CALLWGS_SUPP=0: supplementary pieces of split reads are left out; the aligner splits a read at
    // an insertion or a breakpoint, so the piece starts at the event and argues for the reference
    let mask = if *NO_SUPP { 0xF04 } else { 0x704 };
    r.flags & mask == 0 && r.mapq >= MIN_MAPQ.unwrap_or(p.min_mapq) && !r.seq.is_empty() && !r.cigar.is_empty()
}

/// left-normalise an indel (VCF style, with anchor base) against the reference `rf` (0-based at `off`)
fn normalise(mut a: Allele, rf: &[u8], off: u64) -> Allele {
    loop {
        // trim a common last base
        if a.r#ref.len() > 1 && a.alt.len() > 1 && a.r#ref.last() == a.alt.last() {
            a.r#ref.pop();
            a.alt.pop();
            continue;
        }
        // shift left when the last bases are equal and one allele would become empty
        if a.r#ref.last() == a.alt.last() && (a.r#ref.len() == 1 || a.alt.len() == 1) && a.pos > off {
            let prev = rf[(a.pos - 1 - off) as usize];
            a.pos -= 1;
            a.r#ref.pop();
            a.alt.pop();
            a.r#ref.insert(0, prev);
            a.alt.insert(0, prev);
            continue;
        }
        break;
    }
    // trim common leading bases beyond the anchor
    while a.r#ref.len() > 1 && a.alt.len() > 1 && a.r#ref[0] == a.alt[0] && a.r#ref[1] == a.alt[1] {
        a.r#ref.remove(0);
        a.alt.remove(0);
        a.pos += 1;
    }
    a
}

/// candidate alleles with the number of supporting fragments
fn candidates(reads: &[Read], rf: &[u8], off: u64, p: &Params) -> HashMap<Allele, (u32, Vec<Vec<u8>>)> {
    let mut out: HashMap<Allele, (u32, Vec<Vec<u8>>)> = HashMap::new();
    for r in reads {
        let mut events: Vec<Allele> = vec![];
        let (mut rp, mut qp) = (r.start, 0usize);
        for &(op, len) in &r.cigar {
            let len = len as usize;
            match op {
                Op::Match => {
                    for k in 0..len {
                        let ri = rp + k as u64;
                        if ri < off || (ri - off) as usize >= rf.len() || qp + k >= r.seq.len() {
                            continue;
                        }
                        let (rb, qb) = (rf[(ri - off) as usize].to_ascii_uppercase(), r.seq[qp + k].to_ascii_uppercase());
                        if rb != qb && qb != b'N' && rb != b'N' && r.qual.get(qp + k).copied().unwrap_or(0) >= p.min_base_q {
                            events.push(Allele { pos: ri, r#ref: vec![rb], alt: vec![qb] });
                        }
                    }
                    rp += len as u64;
                    qp += len;
                }
                Op::Ins => {
                    if rp > off && ((rp - off) as usize) <= rf.len() && qp > 0 {
                        let anchor = rf[(rp - 1 - off) as usize].to_ascii_uppercase();
                        let mut alt = vec![anchor];
                        alt.extend(r.seq[qp..(qp + len).min(r.seq.len())].iter().map(|b| b.to_ascii_uppercase()));
                        events.push(normalise(Allele { pos: rp - 1, r#ref: vec![anchor], alt }, rf, off));
                    }
                    qp += len;
                }
                Op::Del => {
                    if rp > off && ((rp - off) as usize + len) <= rf.len() {
                        let s = (rp - 1 - off) as usize;
                        let refb: Vec<u8> = rf[s..s + 1 + len].iter().map(|b| b.to_ascii_uppercase()).collect();
                        events.push(normalise(Allele { pos: rp - 1, r#ref: refb.clone(), alt: vec![refb[0]] }, rf, off));
                    }
                    rp += len as u64;
                }
                Op::Skip => rp += len as u64,
                Op::SoftClip => qp += len,
                _ => {}
            }
        }
        for e in events {
            let ent = out.entry(e).or_insert((0, vec![]));
            if !ent.1.iter().any(|n| n == &r.name) {
                ent.1.push(r.name.clone());
                ent.0 += 1;
            }
        }
    }
    // CALLWGS_CLIP_RESCUE=N: an indel of 10+ bases seen in one fragment only stays when at least N
    // reads are soft-clipped (20+ bases) within its length + 10 bp of it: reads of a long insertion mostly end in
    // a clip there instead of carrying it in the CIGAR (HG003 chr20:52639314 +21 bp, one pair with
    // the insertion, eight clipped reads). Not inside tandem repeats (tract < 10): there the noise
    // indels of single reads opened many wrong clusters (HG003 chr20: indel errors 180 -> 184).
    // With the tract limit: 180 -> 183, so off (4.12.)
    let clips: Vec<u64> = if *CLIP_RESCUE > 0 {
        let mut v: Vec<u64> = vec![];
        for r in reads {
            if r.cigar.first().is_some_and(|c| c.0 == Op::SoftClip && c.1 >= p.long_clip) {
                v.push(r.start);
            }
            if r.cigar.last().is_some_and(|c| c.0 == Op::SoftClip && c.1 >= p.long_clip) {
                v.push(r.end);
            }
        }
        v.sort_unstable();
        v
    } else {
        vec![]
    };
    out.retain(|a, v| {
        v.0 >= p.min_support
            || (*CLIP_RESCUE > 0 && a.r#ref.len().abs_diff(a.alt.len()) >= 10 && a.pos >= off && tract_len(rf, (a.pos - off) as usize, a.r#ref.len()) < 10 && {
                // the clips sit where the read stops matching, up to an insertion's length away
                let m = a.r#ref.len().abs_diff(a.alt.len()) as u64 + 10;
                let lo = clips.partition_point(|&x| x + m < a.pos);
                let hi = clips.partition_point(|&x| x <= a.pos + a.r#ref.len() as u64 + m);
                hi - lo >= *CLIP_RESCUE as usize
            })
    });
    out
}

static CLIP_RESCUE: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CLIP_RESCUE").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// Read clean-up before calling, as GATK HaplotypeCaller (and brca12-wgs 1.1) do: bases past the
/// fragment end (adapter read-through, from the insert size), low-quality ends (base quality < 10)
/// and soft-clipped poly-G read-through tails of two-colour chemistry (1.1: brca12_clip_polyg.py)
/// are removed from the read.
fn clip_read(r: &mut Read) {
    let n = r.seq.len();
    if n == 0 {
        return;
    }
    let (mut a, mut b) = (0usize, n);
    // query index of a reference position (first query base at or after it)
    let qpos_of = |r: &Read, refpos: u64| -> usize {
        let (mut rp, mut qp) = (r.start, 0usize);
        for &(op, len) in &r.cigar {
            let l = len as u64;
            match op {
                Op::Match => {
                    if refpos < rp + l {
                        return qp + refpos.saturating_sub(rp) as usize;
                    }
                    rp += l;
                    qp += len as usize;
                }
                Op::Ins | Op::SoftClip => qp += len as usize,
                Op::Del | Op::Skip => {
                    if refpos < rp + l {
                        return qp;
                    }
                    rp += l;
                }
                _ => {}
            }
        }
        qp
    };
    // adapter: forward read past mate start + |insert|, reverse read before its mate's start
    if r.flags & 0x1 != 0 && r.flags & 0x8 == 0 && r.mate_tid == r.tid && r.tlen != 0 && r.mate_start >= 0 {
        if r.flags & 0x10 == 0 {
            let frag_end = r.start + r.tlen.unsigned_abs();
            if frag_end < r.end {
                b = b.min(qpos_of(r, frag_end));
            }
        } else {
            let ms = r.mate_start as u64;
            if ms > r.start {
                a = a.max(qpos_of(r, ms));
            }
        }
    }
    // poly-G (C on reverse reads) soft-clipped tail at the sequencing 3' end
    let rev = r.flags & 0x10 != 0;
    if !rev {
        if let Some(&(Op::SoftClip, k)) = r.cigar.last() {
            let k = k as usize;
            let tail = &r.seq[n - k..(n - k + 10).min(n)];
            if k >= 5 && tail.iter().filter(|&&x| x == b'G' || x == b'g').count() as f64 >= 0.8 * tail.len() as f64 {
                b = b.min(n - k);
            }
        }
    } else if let Some(&(Op::SoftClip, k)) = r.cigar.first() {
        let k = k as usize;
        let head = &r.seq[k.saturating_sub(10)..k];
        if k >= 5 && head.iter().filter(|&&x| x == b'C' || x == b'c').count() as f64 >= 0.8 * head.len() as f64 {
            a = a.max(k);
        }
    }
    // low-quality ends
    while a < b && r.qual.get(a).is_some_and(|&q| q < 10) {
        a += 1;
    }
    while b > a && r.qual.get(b - 1).is_some_and(|&q| q < 10) {
        b -= 1;
    }
    if a == 0 && b == n {
        return;
    }
    if a >= b {
        r.seq.clear();
        r.qual.clear();
        r.cigar.clear();
        return;
    }
    // new CIGAR over query bases a..b; the start moves by the reference bases before a
    let mut cig: Vec<(Op, u32)> = vec![];
    let (mut qp, mut rp) = (0usize, r.start);
    let mut new_start = None;
    for &(op, len) in &r.cigar {
        let l = len as usize;
        let (cq, cr) = match op {
            Op::Match => (true, true),
            Op::Ins | Op::SoftClip => (true, false),
            Op::Del | Op::Skip => (false, true),
            _ => (false, false),
        };
        if cq {
            let s0 = qp.max(a);
            let e0 = (qp + l).min(b);
            if e0 > s0 {
                if new_start.is_none() {
                    new_start = Some(rp + if cr { (s0 - qp) as u64 } else { 0 });
                }
                cig.push((op, (e0 - s0) as u32));
            }
            qp += l;
            if cr {
                rp += l as u64;
            }
        } else if cr {
            // a deletion inside the kept part stays, at the edges it goes
            if qp > a && qp < b {
                cig.push((op, len));
            }
            rp += l as u64;
        }
    }
    while matches!(cig.last(), Some((Op::Del | Op::Skip | Op::Ins, _))) {
        cig.pop();
    }
    while matches!(cig.first(), Some((Op::Del | Op::Skip, _))) {
        cig.remove(0);
    }
    let span: u64 = cig.iter().filter(|(o, _)| matches!(o, Op::Match | Op::Del | Op::Skip)).map(|&(_, l)| l as u64).sum();
    r.start = new_start.unwrap_or(r.start);
    r.end = r.start + span;
    r.seq = r.seq[a..b].to_vec();
    r.qual = r.qual[a..b].to_vec();
    r.cigar = cig;
}

/// GATK-style handling of overlapping mates: where both mates of a fragment cover a reference
/// position and their bases disagree, the base quality of both is set to 0 (uninformative).
static NO_SUPP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SUPP").is_ok_and(|v| v == "0"));
/// CALLWGS_MIN_MAPQ=N: reads from mapping quality N instead of 20. MQ_CAP bounds what an unclear read
/// can argue, and the models v3 see how many there are; with the models v2, 5 instead of 20 missed
/// more SNVs (HG003 chr20 FN 341->380, FP 100->75)
static MIN_MAPQ: std::sync::LazyLock<Option<u8>> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MIN_MAPQ").ok().and_then(|v| v.parse().ok()));
static FAST: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_FAST").is_ok_and(|v| v == "1"));

/// Reference position of query base `qa` when the bases qa..qb are aligned without gaps or clips.
fn gapless_start(r: &Read, qa: usize, qb: usize) -> Option<u64> {
    let (mut rp, mut qp) = (r.start, 0usize);
    for &(op, len) in &r.cigar {
        let l = len as usize;
        match op {
            Op::Match => {
                if qa >= qp && qb <= qp + l {
                    return Some(rp + (qa - qp) as u64);
                }
                rp += len as u64;
                qp += l;
            }
            Op::Ins | Op::SoftClip => {
                if qp + l > qa {
                    return None;
                }
                qp += l;
            }
            Op::Del | Op::Skip => {
                if qp > qa {
                    return None;
                }
                rp += len as u64;
            }
            _ => {}
        }
    }
    None
}

static MQ_CAP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MQ_CAP").is_ok_and(|v| v == "1"));
/// The reads (sorted by start) that can overlap [a, b): no read is longer than MAX_SPAN on the reference.
const MAX_SPAN: u64 = 2000;
fn near(rs: &[Read], a: u64, b: u64) -> &[Read] {
    let lo = rs.partition_point(|r| r.start + MAX_SPAN < a);
    let hi = rs.partition_point(|r| r.start < b);
    &rs[lo..hi.max(lo)]
}

static MAX_SPAN_CL: std::sync::LazyLock<u64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CLUSTER_SPAN").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
static PER_START: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_PER_START").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
static SPLIT_12: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SPLIT_12").is_ok_and(|v| v == "1"));
static CL_MAX: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CL_MAX").ok().and_then(|v| v.parse().ok()).unwrap_or(5));
static CL_READ_HAPS: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CL_READ_HAPS").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
static PRIOR12_SUP: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_PRIOR12_SUP").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
static FLIP_MARGIN: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_FLIP_MARGIN").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));
static CLIP_NEAR: std::sync::LazyLock<u64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CLIP_NEAR").ok().and_then(|v| v.parse().ok()).unwrap_or(100));
static READ_HAPS: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_READ_HAPS").is_ok_and(|v| v == "1"));
static ASM_SKIP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_ASM_SKIP").is_ok_and(|v| v == "1"));
static GT_CAP: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_GT_CAP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));
static MATE_CAP: std::sync::LazyLock<u8> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MATE_CAP").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

fn adjust_overlapping_mates(rs: &mut [Read]) {
    let mut by_name: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
    for (i, r) in rs.iter().enumerate() {
        if r.flags & 0x900 == 0 {
            by_name.entry(r.name.clone()).or_default().push(i);
        }
    }
    // aligned (reference position, query position) pairs in reference order; the two mates are
    // joined by a merge over these lists (the former per-base hash maps gave the same pairs)
    let ref_to_query = |r: &Read| -> Vec<(u64, usize)> {
        let mut m = Vec::with_capacity(r.seq.len());
        let (mut rp, mut qp) = (r.start, 0usize);
        for &(op, len) in &r.cigar {
            let len = len as usize;
            match op {
                Op::Match => {
                    for k in 0..len {
                        m.push((rp + k as u64, qp + k));
                    }
                    rp += len as u64;
                    qp += len;
                }
                Op::Ins | Op::SoftClip => qp += len,
                Op::Del | Op::Skip => rp += len as u64,
                _ => {}
            }
        }
        m
    };
    for idx in by_name.values().filter(|v| v.len() == 2) {
        let (a, b) = (idx[0], idx[1]);
        if rs[a].tid != rs[b].tid || rs[a].start >= rs[b].end || rs[b].start >= rs[a].end {
            continue;
        }
        let (ma, mb) = (ref_to_query(&rs[a]), ref_to_query(&rs[b]));
        let mut changes: Vec<(usize, usize, usize)> = vec![]; // (which read, query pos, new qual) encoded
        let mut j = 0usize;
        for &(pos, qa) in &ma {
            while j < mb.len() && mb[j].0 < pos {
                j += 1;
            }
            if j < mb.len() && mb[j].0 == pos {
                let qb = mb[j].1;
                let (ba, bb) = (rs[a].seq.get(qa).copied(), rs[b].seq.get(qb).copied());
                if ba.is_none() || bb.is_none() {
                    continue;
                }
                if ba != bb {
                    changes.push((a, qa, 0));
                    changes.push((b, qb, 0));
                } else if *MATE_CAP > 0 {
                    // agreeing mates are one molecule: as GATK, each base is capped at half the PCR
                    // error quality (Q45 / 2), so the fragment counts about once, not twice
                    let (x, y) = (rs[a].qual[qa], rs[b].qual[qb]);
                    if x > *MATE_CAP {
                        changes.push((a, qa, *MATE_CAP as usize));
                    }
                    if y > *MATE_CAP {
                        changes.push((b, qb, *MATE_CAP as usize));
                    }
                }
            }
        }
        for (r, q, v) in changes {
            if let Some(x) = rs[r].qual.get_mut(q) {
                *x = v as u8;
            }
        }
    }
}

/// log10 P(read | haplotype) with a pair-HMM (global in the read, local in the haplotype), GATK style
/// GATK's PCR indel error model (CONSERVATIVE, the HaplotypeCaller default): gap-open quality per
/// read position from the tandem repeat around it in the read, Q = max(10, round(41 - e^(L/3pi))),
/// L = repeat units (unit 1-8 bases) capped at 20; Q40 outside repeats, about Q33 in long ones.
fn gap_open_quals(read: &[u8]) -> Vec<f64> {
    gap_open_quals_range(read, 0, read.len())
}

/// gap-open qualities of the read positions a..b only (the repeat context still comes from the whole read)
fn gap_open_quals_range(read: &[u8], a: usize, b: usize) -> Vec<f64> {
    let n = read.len();
    let up = |b: u8| b.to_ascii_uppercase();
    (a..b)
        .map(|i| {
            // repeat unit ending at i (backward) with more than one copy, the shortest first
            let mut best: Option<(usize, usize)> = None; // (unit length, copies backward)
            for u in 1..=8usize {
                if i + 1 < u {
                    break;
                }
                let unit = &read[i + 1 - u..=i];
                let mut copies = 1;
                while i + 1 >= u * (copies + 1) && read[i + 1 - u * (copies + 1)..i + 1 - u * copies].iter().zip(unit).all(|(a, b)| up(*a) == up(*b)) {
                    copies += 1;
                }
                if copies > 1 {
                    best = Some((u, copies));
                    break;
                }
            }
            let (u, back) = best.unwrap_or((1, 1));
            let unit = &read[i + 1 - u..=i];
            let mut fwd = 0;
            while i + 1 + u * (fwd + 1) <= n && read[i + 1 + u * fwd..i + 1 + u * (fwd + 1)].iter().zip(unit).all(|(a, b)| up(*a) == up(*b)) {
                fwd += 1;
            }
            let l = ((back + fwd) as f64).min(20.0);
            (41.0 - (l / (3.0 * std::f64::consts::PI)).exp()).round().max(10.0)
        })
        .collect()
}

/// A haplotype prepared for the pair-HMM: for every read base A, C, G, T, N a 0/1 match mask
/// over the haplotype positions, so a row of the matrix is computed without branches.
pub struct HapMask {
    m: usize,
    rev_bits: Vec<u32>, // base bit sets, last haplotype base first
}

impl HapMask {
    pub fn new(hap: &[u8]) -> HapMask {
        HapMask { m: hap.len(), rev_bits: hap.iter().rev().map(|&b| base_bits(b)).collect() }
    }
}

fn base_bits(b: u8) -> u32 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15,
    }
}

/// The pair-HMM transition and emission numbers of one read, shared by all haplotypes.
pub struct ReadRows {
    bits: Vec<u32>,
    p_mis: Vec<f64>,
    p_diff: Vec<f64>,
    delta: Vec<f64>,
    mm: Vec<f64>,
}

impl ReadRows {
    pub fn new(read: &[u8], qual: &[u8], gq: &[f64]) -> ReadRows {
        let n = read.len();
        let mut r = ReadRows { bits: Vec::with_capacity(n), p_mis: Vec::with_capacity(n), p_diff: Vec::with_capacity(n), delta: Vec::with_capacity(n), mm: Vec::with_capacity(n) };
        let mut prev_delta = if n > 0 { 10f64.powf(-gq[0] / 10.0) } else { 0.0 };
        for i in 0..n {
            let q = qual.get(i).copied().unwrap_or(30) as f64;
            let e = 10f64.powf(-q / 10.0).min(0.75); // quality 0 (mates disagree, long clips): uninformative
            r.bits.push(base_bits(read[i]));
            r.p_mis.push(e / 3.0);
            r.p_diff.push(1.0 - e - e / 3.0);
            let delta = 10f64.powf(-gq[i] / 10.0);
            r.delta.push(delta);
            r.mm.push(1.0 - 2.0 * prev_delta);
            prev_delta = delta;
        }
        r
    }
}

// Anti-diagonal order: every cell of diagonal d = i + j depends only on diagonals d-1 and d-2, so a
// whole diagonal is one vectorisable loop (no dependency chain along a row, as GATK's AVX code).
// Base codes are bit sets (A 1, C 2, G 4, T 8, N 15): read and haplotype base match when they share a bit.
macro_rules! pair_hmm_body {
    ($t:ty, $rr:expr, $hap:expr, $scale_exp:expr) => {{
        let (rr, hap) = ($rr, $hap);
        let (n, m) = (rr.bits.len(), hap.m);
        let eps: $t = 0.1; // gap continuation Q10
        let gm: $t = 1.0 - eps;
        let init: $t = ((2f64).powi($scale_exp) / m as f64) as $t;
        // per read position i (1-based, index 0 unused)
        let mut pmis = vec![0 as $t; n + 1];
        let mut pmat = vec![0 as $t; n + 1];
        let mut dl = vec![0 as $t; n + 1];
        let mut mmv = vec![0 as $t; n + 1];
        let mut rb = vec![0u32; n + 1];
        for i in 1..=n {
            pmis[i] = rr.p_mis[i - 1] as $t;
            pmat[i] = (rr.p_mis[i - 1] + rr.p_diff[i - 1]) as $t;
            dl[i] = rr.delta[i - 1] as $t;
            mmv[i] = rr.mm[i - 1] as $t;
            rb[i] = rr.bits[i - 1];
        }
        // diagonals d-2, d-1, d (index = read position i)
        let z = || vec![0 as $t; n + 2];
        let (mut m2, mut i2, mut d2) = (z(), z(), z());
        let (mut m1, mut i1, mut d1) = (z(), z(), z());
        let (mut m0, mut i0, mut d0) = (z(), z(), z());
        let mut sum = 0 as $t;
        // diagonal 0: cell (0, 0) is zero; diagonal 1 starts with (0, 1)
        for d in 1..=(n + m) {
            // row 0 (local start anywhere in the haplotype)
            m0[0] = 0.0;
            i0[0] = 0.0;
            d0[0] = if d <= m { init } else { 0.0 };
            let lo = if d > m { d - m } else { 1 };
            let hi = n.min(d - 1);
            if lo <= hi {
                let len = hi - lo + 1;
                let hs = m + lo - d; // haplotype reversed: index of j = d - lo
                let (m0s, i0s, d0s) = (&mut m0[lo..=hi], &mut i0[lo..=hi], &mut d0[lo..=hi]);
                let (m2p, i2p, d2p) = (&m2[lo - 1..hi], &i2[lo - 1..hi], &d2[lo - 1..hi]);
                let (m1p, i1p) = (&m1[lo - 1..hi], &i1[lo - 1..hi]);
                let (m1s, d1s) = (&m1[lo..=hi], &d1[lo..=hi]);
                let (pmi, pma, dls, mms, rbs) = (&pmis[lo..=hi], &pmat[lo..=hi], &dl[lo..=hi], &mmv[lo..=hi], &rb[lo..=hi]);
                let hb = &hap.rev_bits[hs..hs + len];
                // equal lengths let the compiler drop the bounds checks and vectorise the loop
                let (m0s, i0s, d0s, m2p, i2p, d2p) = (&mut m0s[..len], &mut i0s[..len], &mut d0s[..len], &m2p[..len], &i2p[..len], &d2p[..len]);
                let (m1p, i1p, m1s, d1s, pmi, pma, dls, mms, rbs) = (&m1p[..len], &i1p[..len], &m1s[..len], &d1s[..len], &pmi[..len], &pma[..len], &dls[..len], &mms[..len], &rbs[..len]);
                for k in 0..len {
                    let prior = if rbs[k] & hb[k] != 0 { pma[k] } else { pmi[k] };
                    m0s[k] = prior * (m2p[k] * mms[k] + (i2p[k] + d2p[k]) * gm);
                    i0s[k] = m1p[k] * dls[k] + i1p[k] * eps;
                    d0s[k] = m1s[k] * dls[k] + d1s[k] * eps;
                }
                if hi == n {
                    sum += m0[n] + i0[n];
                }
            }
            // column 0 (j = 0) of this diagonal is zero
            if d <= n {
                m0[d] = 0.0;
                i0[d] = 0.0;
                d0[d] = 0.0;
            }
            std::mem::swap(&mut m2, &mut m1);
            std::mem::swap(&mut i2, &mut i1);
            std::mem::swap(&mut d2, &mut d1);
            std::mem::swap(&mut m1, &mut m0);
            std::mem::swap(&mut i1, &mut i0);
            std::mem::swap(&mut d1, &mut d0);
        }
        (sum as f64).log10() - $scale_exp as f64 * 2f64.log10()
    }};
}

/// Banded pair-HMM (CALLWGS_BAND=B): row i only over haplotype positions o + i - half ..= o + i + half
/// (1-based), the local start likewise only inside the band of row 0. Single precision; double
/// precision, unbanded, when the result is too small to trust.
fn hmm_banded_f32(rr: &ReadRows, hap: &HapMask, o: i64, half: usize) -> f64 {
    let (n, m) = (rr.bits.len(), hap.m);
    let eps: f32 = 0.1;
    let gm: f32 = 1.0 - eps;
    let scale = 120;
    let half = half as i64;
    let band = |i: usize| -> (usize, usize) {
        let lo = (o + i as i64 - half).max(1);
        let hi = (o + i as i64 + half).min(m as i64);
        (lo as usize, hi.max(lo - 1) as usize)
    };
    let (lo0, hi0) = band(0);
    // start probability 1/m as in the full HMM, so the band only drops paths and the haplotypes
    // keep their length term
    let init: f32 = ((2f64).powi(scale) / m as f64) as f32;
    let mut pm = vec![0f32; m + 2];
    let mut pi = vec![0f32; m + 2];
    let mut pd = vec![0f32; m + 2];
    for j in lo0.max(1)..=hi0.min(m) {
        pd[j] = init;
    }
    let (mut cm, mut ci, mut cd) = (vec![0f32; m + 2], vec![0f32; m + 2], vec![0f32; m + 2]);
    let fwd: Vec<u32> = hap.rev_bits.iter().rev().cloned().collect();
    let mut prev = (lo0, hi0);
    for i in 1..=n {
        let (lo, hi) = band(i);
        // cells of this buffer written two rows ago, outside the new band, must read as zero
        for j in prev.0.saturating_sub(1)..lo.min(m + 2) {
            cm[j] = 0.0;
            ci[j] = 0.0;
            cd[j] = 0.0;
        }
        if lo >= 1 {
            cm[lo - 1] = 0.0;
            ci[lo - 1] = 0.0;
            cd[lo - 1] = 0.0;
        }
        let k = i - 1;
        let (p_mis, p_mat, delta, mm, rb) = (rr.p_mis[k] as f32, (rr.p_mis[k] + rr.p_diff[k]) as f32, rr.delta[k] as f32, rr.mm[k] as f32, rr.bits[k]);
        if lo <= hi {
            for j in lo..=hi {
                let prior = if rb & fwd[j - 1] != 0 { p_mat } else { p_mis };
                cm[j] = prior * (pm[j - 1] * mm + (pi[j - 1] + pd[j - 1]) * gm);
                ci[j] = pm[j] * delta + pi[j] * eps;
            }
            for j in lo..=hi {
                cd[j] = cm[j - 1] * delta + cd[j - 1] * eps;
            }
        }
        // the previous row's cells right of the new band stay zero for the next rows
        if hi <= m {
            cm[hi + 1] = 0.0;
            ci[hi + 1] = 0.0;
            cd[hi + 1] = 0.0;
        }
        prev = (lo, hi);
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut pi, &mut ci);
        std::mem::swap(&mut pd, &mut cd);
    }
    let (lo, hi) = prev;
    let mut sum = 0f32;
    for j in lo..=hi.min(m) {
        sum += pm[j] + pi[j];
    }
    (sum as f64).log10() - scale as f64 * 2f64.log10()
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
fn hmm_banded_avx2(rr: &ReadRows, hap: &HapMask, o: i64, half: usize) -> f64 {
    hmm_banded_f32(rr, hap, o, half)
}

/// Banded pair-HMM for up to 8 haplotypes at once (CALLWGS_HMM8=1): the same recurrences as
/// `hmm_banded_f32`, one haplotype per lane, so the compiler vectorises over the lanes (the D state
/// is sequential along the row, but not across haplotypes). Cells past a lane's haplotype end are
/// zeroed by a lane mask; they never feed a valid cell (flow is only to j and j + 1).
macro_rules! banded_lanes_body {
    ($rr:expr, $haps:expr, $o:expr, $half:expr) => {{
        const L: usize = 8;
        let rr: &ReadRows = $rr;
        let haps: &[&HapMask] = $haps;
        let (o, half) = ($o as i64, $half as i64);
        let nl = haps.len();
        let n = rr.bits.len();
        let mmax = haps.iter().map(|h| h.m).max().unwrap_or(0);
        let eps: f32 = 0.1;
        let gm: f32 = 1.0 - eps;
        let scale = 120;
        let band = |i: usize| -> (usize, usize) {
            let lo = (o + i as i64 - half).max(1);
            let hi = (o + i as i64 + half).min(mmax as i64);
            (lo as usize, hi.max(lo - 1) as usize)
        };
        // per cell j (1-based) and lane: haplotype base bits and validity (0 past the end)
        let mut fwd = vec![[0u32; L]; mmax + 2];
        let mut valid = vec![[0f32; L]; mmax + 2];
        let mut init = [0f32; L];
        for (l, h) in haps.iter().enumerate() {
            for j in 1..=h.m {
                fwd[j][l] = h.rev_bits[h.m - j];
                valid[j][l] = 1.0;
            }
            init[l] = ((2f64).powi(scale) / h.m.max(1) as f64) as f32;
        }
        let z = [0f32; L];
        let (mut pm, mut pi, mut pd) = (vec![z; mmax + 2], vec![z; mmax + 2], vec![z; mmax + 2]);
        let (lo0, hi0) = band(0);
        for j in lo0.max(1)..=hi0.min(mmax) {
            for l in 0..L {
                pd[j][l] = init[l] * valid[j][l];
            }
        }
        let (mut cm, mut ci, mut cd) = (vec![z; mmax + 2], vec![z; mmax + 2], vec![z; mmax + 2]);
        let mut prev = (lo0, hi0);
        for i in 1..=n {
            let (lo, hi) = band(i);
            for j in prev.0.saturating_sub(1)..lo.min(mmax + 2) {
                cm[j] = z;
                ci[j] = z;
                cd[j] = z;
            }
            if lo >= 1 {
                cm[lo - 1] = z;
                ci[lo - 1] = z;
                cd[lo - 1] = z;
            }
            let k = i - 1;
            let (p_mis, p_mat, delta, mm, rb) = (rr.p_mis[k] as f32, (rr.p_mis[k] + rr.p_diff[k]) as f32, rr.delta[k] as f32, rr.mm[k] as f32, rr.bits[k]);
            if lo <= hi {
                for j in lo..=hi {
                    let (f, v) = (fwd[j], valid[j]);
                    let (pmj1, pij1, pdj1, pmj, pij) = (pm[j - 1], pi[j - 1], pd[j - 1], pm[j], pi[j]);
                    let mut m_ = z;
                    let mut i_ = z;
                    for l in 0..L {
                        let prior = if rb & f[l] != 0 { p_mat } else { p_mis };
                        m_[l] = prior * (pmj1[l] * mm + (pij1[l] + pdj1[l]) * gm) * v[l];
                        i_[l] = (pmj[l] * delta + pij[l] * eps) * v[l];
                    }
                    cm[j] = m_;
                    ci[j] = i_;
                }
                for j in lo..=hi {
                    let (a, b, v) = (cm[j - 1], cd[j - 1], valid[j]);
                    let mut d_ = z;
                    for l in 0..L {
                        d_[l] = (a[l] * delta + b[l] * eps) * v[l];
                    }
                    cd[j] = d_;
                }
            }
            if hi <= mmax {
                cm[hi + 1] = z;
                ci[hi + 1] = z;
                cd[hi + 1] = z;
            }
            prev = (lo, hi);
            std::mem::swap(&mut pm, &mut cm);
            std::mem::swap(&mut pi, &mut ci);
            std::mem::swap(&mut pd, &mut cd);
        }
        let (lo, hi) = prev;
        let mut out = [0f64; L];
        for l in 0..nl {
            let mut sum = 0f32;
            for j in lo..=hi.min(haps[l].m) {
                sum += pm[j][l] + pi[j][l];
            }
            out[l] = (sum as f64).log10() - scale as f64 * 2f64.log10();
        }
        out
    }};
}

fn hmm_banded_lanes(rr: &ReadRows, haps: &[&HapMask], o: i64, half: usize) -> [f64; 8] {
    banded_lanes_body!(rr, haps, o, half)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
fn hmm_banded_lanes_avx2(rr: &ReadRows, haps: &[&HapMask], o: i64, half: usize) -> [f64; 8] {
    banded_lanes_body!(rr, haps, o, half)
}

static HMM8: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_HMM8").is_ok_and(|v| v == "1"));

/// `pair_hmm_banded` for many haplotypes, 8 per pass
fn pair_hmm_banded_many(rr: &ReadRows, masks: &[HapMask], o: i64, half: usize) -> Vec<f64> {
    if rr.bits.is_empty() {
        return vec![0.0; masks.len()];
    }
    #[cfg(target_arch = "x86_64")]
    flush_denormals();
    let mut out = Vec::with_capacity(masks.len());
    for ch in masks.chunks(8) {
        let hs: Vec<&HapMask> = ch.iter().collect();
        #[cfg(target_arch = "x86_64")]
        let v = if *AVX2 {
            // SAFETY: the CPU has AVX2 and FMA (checked at run time)
            unsafe { hmm_banded_lanes_avx2(rr, &hs, o, half) }
        } else {
            hmm_banded_lanes(rr, &hs, o, half)
        };
        #[cfg(not(target_arch = "x86_64"))]
        let v = hmm_banded_lanes(rr, &hs, o, half);
        for (l, h) in ch.iter().enumerate() {
            let x = v[l];
            out.push(if h.m == 0 {
                0.0
            } else if x.is_finite() && x > -28.0 - 120.0 * std::f64::consts::LOG10_2 {
                x
            } else {
                hmm_f64(rr, h)
            });
        }
    }
    out
}

static BAND: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_BAND").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

fn pair_hmm_banded(rr: &ReadRows, hap: &HapMask, o: i64, half: usize) -> f64 {
    if rr.bits.is_empty() || hap.m == 0 {
        return 0.0;
    }
    #[cfg(target_arch = "x86_64")]
    flush_denormals();
    #[cfg(target_arch = "x86_64")]
    let v = if *AVX2 {
        // SAFETY: the CPU has AVX2 and FMA (checked at run time)
        unsafe { hmm_banded_avx2(rr, hap, o, half) }
    } else {
        hmm_banded_f32(rr, hap, o, half)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let v = hmm_banded_f32(rr, hap, o, half);
    if v.is_finite() && v > -28.0 - 120.0 * std::f64::consts::LOG10_2 {
        return v;
    }
    hmm_f64(rr, hap)
}

fn hmm_f32(rr: &ReadRows, hap: &HapMask) -> f64 {
    pair_hmm_body!(f32, rr, hap, 120)
}

fn hmm_f64(rr: &ReadRows, hap: &HapMask) -> f64 {
    pair_hmm_body!(f64, rr, hap, 1020)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
fn hmm_f32_avx2(rr: &ReadRows, hap: &HapMask) -> f64 {
    pair_hmm_body!(f32, rr, hap, 120)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
fn hmm_f64_avx2(rr: &ReadRows, hap: &HapMask) -> f64 {
    pair_hmm_body!(f64, rr, hap, 1020)
}

/// Single precision unless CALLWGS_HMM64=1 (as GATK: single precision first, double precision again
/// when the single precision result is too small to trust); AVX2 where the CPU has it.
static HMM64: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_HMM64").is_ok_and(|v| v == "1"));
#[cfg(target_arch = "x86_64")]
static AVX2: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma"));

/// Tiny values far from the alignment path would become subnormal numbers, which the CPU handles
/// very slowly; they are flushed to zero instead (flush-to-zero and denormals-are-zero, per thread).
#[cfg(target_arch = "x86_64")]
fn flush_denormals() {
    thread_local!(static SET: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });
    SET.with(|s| {
        if !s.get() {
            #[allow(deprecated)]
            // SAFETY: only the rounding/denormal control bits of this thread's MXCSR change
            unsafe {
                use std::arch::x86_64::{_mm_getcsr, _mm_setcsr};
                _mm_setcsr(_mm_getcsr() | 0x8040);
            }
            s.set(true);
        }
    });
}

/// log10 P(read | haplotype), pair-HMM global in the read and local in the haplotype (GATK).
/// Row by row: match and insertion states depend only on the previous row (one vectorisable
/// loop), the deletion state runs along the row (a short sequential loop).
fn pair_hmm(rr: &ReadRows, hap: &HapMask) -> f64 {
    if rr.bits.is_empty() || hap.m == 0 {
        return 0.0;
    }
    #[cfg(target_arch = "x86_64")]
    flush_denormals();
    #[cfg(target_arch = "x86_64")]
    if *AVX2 {
        // SAFETY: the CPU has AVX2 and FMA (checked at run time)
        unsafe {
            if !*HMM64 {
                let v = hmm_f32_avx2(rr, hap);
                if v.is_finite() && v > -28.0 - 120.0 * std::f64::consts::LOG10_2 {
                    return v;
                }
            }
            return hmm_f64_avx2(rr, hap);
        }
    }
    if !*HMM64 {
        let v = hmm_f32(rr, hap);
        if v.is_finite() && v > -28.0 - 120.0 * std::f64::consts::LOG10_2 {
            return v;
        }
    }
    hmm_f64(rr, hap)
}

fn log10_sum2(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    m + (10f64.powf(a - m) + 10f64.powf(b - m)).log10()
}

/// ln of n! for the Fisher exact test
fn ln_fact(n: u32) -> f64 {
    (1..=n).map(|k| (k as f64).ln()).sum()
}

/// two-sided Fisher exact test p-value of the 2x2 table [[a, b], [c, d]]
fn fisher(a: u32, b: u32, c: u32, d: u32) -> f64 {
    let (r1, r2, c1, n) = (a + b, c + d, a + c, a + b + c + d);
    let p_of = |x: u32| -> f64 {
        let (aa, bb, cc, dd) = (x, r1 - x, c1 - x, r2 + x - c1);
        (ln_fact(r1) + ln_fact(r2) + ln_fact(c1) + ln_fact(n - c1) - ln_fact(n) - ln_fact(aa) - ln_fact(bb) - ln_fact(cc) - ln_fact(dd)).exp()
    };
    let lo = c1.saturating_sub(r2);
    let hi = r1.min(c1);
    let p0 = p_of(a);
    let mut p = 0.0;
    for x in lo..=hi {
        let px = p_of(x);
        if px <= p0 * (1.0 + 1e-7) {
            p += px;
        }
    }
    p.min(1.0)
}

/// GATK StrandOddsRatio from (ref fwd, ref rev, alt fwd, alt rev)
fn sor(rf: u32, rr: u32, af: u32, ar: u32) -> f64 {
    let (rf, rr, af, ar) = (rf as f64 + 1.0, rr as f64 + 1.0, af as f64 + 1.0, ar as f64 + 1.0);
    let r = (rf * ar) / (rr * af);
    let sym = r + 1.0 / r;
    let ref_ratio = rf.min(rr) / rf.max(rr);
    let alt_ratio = af.min(ar) / af.max(ar);
    sym.ln() + ref_ratio.ln() - alt_ratio.ln()
}

/// window of the reference [ws, we) with a set of non-overlapping alleles applied
fn haplotype(rf: &[u8], off: u64, ws: u64, we: u64, alleles: &[&Allele]) -> Vec<u8> {
    let mut h = vec![];
    let mut pos = ws;
    let mut sorted: Vec<&&Allele> = alleles.iter().collect();
    sorted.sort_by_key(|a| a.pos);
    for a in sorted {
        if a.pos < pos {
            continue;
        }
        h.extend(&rf[(pos - off) as usize..(a.pos - off) as usize]);
        h.extend(&a.alt);
        pos = a.pos + a.r#ref.len() as u64;
    }
    if pos < we {
        h.extend(&rf[(pos - off) as usize..(we - off) as usize]);
    }
    h
}

/// Length of the longest tandem repeat tract (unit 1 to 4 bases, at least 2 copies) in the reference
/// that touches [i, i + len] (0-based offsets into `rf`).
static HP_STUTTER: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_HP_STUTTER").is_ok_and(|v| v == "1"));

/// Longest homopolymer run that one of the site's indels lengthens or shortens (0 if none does):
/// the inserted or deleted bases are all the base of the run that follows the anchor.
fn hp_run(rf: &[u8], off: u64, cl: &[Allele], site: &[usize]) -> usize {
    let mut best = 0;
    for &a in site {
        let (r, x) = (&cl[a].r#ref, &cl[a].alt);
        if r.len() == x.len() || r.is_empty() || x.is_empty() {
            continue;
        }
        let ch = if r.len() > x.len() { &r[x.len()..] } else { &x[r.len()..] };
        let c = ch[0].to_ascii_uppercase();
        if ch.iter().any(|b| b.to_ascii_uppercase() != c) {
            continue;
        }
        let i = (cl[a].pos - off) as usize + 1;
        if i >= rf.len() {
            continue;
        }
        let (mut l, mut b) = (i, i);
        while b < rf.len() && rf[b].to_ascii_uppercase() == c {
            b += 1;
        }
        while l > 0 && rf[l - 1].to_ascii_uppercase() == c {
            l -= 1;
        }
        best = best.max(b - l);
    }
    best
}

fn tract_len(rf: &[u8], i: usize, len: usize) -> usize {
    let up = |b: u8| b.to_ascii_uppercase();
    let hi = (i + len + 1).min(rf.len());
    let mut best = 0;
    for u in 1..=4usize {
        for s in i..hi {
            if s + u > rf.len() {
                break;
            }
            // the tract with the unit rf[s..s+u], extended right and left in phase
            let at = |x: usize| up(rf[s + (x + u * 1024 - s) % u]);
            let mut b = s + u;
            while b < rf.len() && up(rf[b]) == at(b) {
                b += 1;
            }
            let mut l = s;
            while l > 0 && up(rf[l - 1]) == at(l - 1) {
                l -= 1;
            }
            if b - l >= 2 * u {
                best = best.max(b - l);
            }
        }
    }
    best
}

static TRIM: std::sync::LazyLock<u64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_TRIM").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// Query bases of a read whose (approximate) reference position lies in [a, b): aligned bases at
/// their position, inserted bases at the base before, soft-clipped bases extended past the ends.
fn query_range(r: &Read, a: u64, b: u64) -> (usize, usize, i64) {
    let n = r.seq.len();
    let mut pos: Vec<i64> = Vec::with_capacity(n);
    let mut rp = r.start as i64;
    let lead = match r.cigar.first() { Some(&(Op::SoftClip, k)) => k as i64, _ => 0 };
    for &(op, len) in &r.cigar {
        match op {
            Op::Match => {
                for _ in 0..len {
                    pos.push(rp);
                    rp += 1;
                }
            }
            Op::Ins => (0..len).for_each(|_| pos.push(rp - 1)),
            Op::SoftClip => {
                if pos.is_empty() {
                    (0..len as i64).for_each(|k| pos.push(r.start as i64 - lead + k));
                } else {
                    (0..len as i64).for_each(|k| pos.push(rp + k));
                }
            }
            Op::Del | Op::Skip => rp += len as i64,
            _ => {}
        }
    }
    pos.resize(n, rp);
    let qa = pos.iter().position(|&x| x >= a as i64).unwrap_or(n);
    let qb = pos.iter().rposition(|&x| x < b as i64).map(|x| x + 1).unwrap_or(0).max(qa);
    (qa, qb, pos.get(qa).copied().unwrap_or(rp))
}

fn overlaps(a: &Allele, b: &Allele) -> bool {
    a.pos < b.pos + b.r#ref.len() as u64 && b.pos < a.pos + a.r#ref.len() as u64
}

/// Call variants in [start, end) (0-based) of `chrom`: candidates are grouped into clusters (gaps
/// <= 10 bp); every read is aligned (pair-HMM) against the reference and the candidate haplotypes of
/// its cluster; the best diploid pair of haplotypes gives the genotypes.
static MISMAP: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MISMAP").ok().and_then(|v| v.parse().ok()).unwrap_or(5.0));

/// Prepare reads of a window for calling: usable records, clipped as GATK, overlapping mates adjusted.
pub fn prepare_reads(raw: Vec<Read>, p: &Params) -> Vec<Read> {
    let t0 = std::time::Instant::now();
    let mut rs: Vec<Read> = Vec::with_capacity(raw.len());
    // CALLWGS_PER_START=N: at most N reads per alignment start (GATK: 50), against pile-ups
    let mut last = (u64::MAX, 0u32);
    for mut r in raw {
        if !usable(&r, p) {
            continue;
        }
        if *PER_START > 0 {
            if r.start == last.0 {
                last.1 += 1;
                if last.1 > *PER_START {
                    continue;
                }
            } else {
                last = (r.start, 1);
            }
        }
        {
            clip_read(&mut r);
            if !r.seq.is_empty() && !r.cigar.is_empty() {
                rs.push(r);
            }
        }
    }
    adjust_overlapping_mates(&mut rs);
    // by start, so a cluster finds its reads by binary search (clipping can move a start)
    rs.sort_by_key(|r| r.start);
    prof::add(5, t0.elapsed(), rs.len() as u64);
    rs
}

static TRIM_DUP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_TRIM_DUP").is_ok_and(|v| v == "1"));

/// Length of the reference stretch around an indel that repeats the indel's own sequence (a 13-bp
/// insertion into two copies of an 18-bp unit: both copies). Reads scored only inside a shorter
/// window cannot tell the copy number (HG002 chr20:4166115, true 0/1 called 1/1 with TRIM=40).
fn dup_tract(rf: &[u8], off: u64, a: &Allele) -> usize {
    let (r, x) = (&a.r#ref, &a.alt);
    if r.len() == x.len() || a.pos < off || r.is_empty() || x.is_empty() {
        return 0;
    }
    let s: Vec<u8> = (if r.len() > x.len() { &r[x.len()..] } else { &x[r.len()..] }).iter().map(|b| b.to_ascii_uppercase()).collect();
    let l = s.len();
    let i = (a.pos - off) as usize + r.len().min(x.len());
    if i > rf.len() {
        return 0;
    }
    let up = |b: u8| b.to_ascii_uppercase();
    let mut b = i;
    while b < rf.len() && up(rf[b]) == s[(b - i) % l] {
        b += 1;
    }
    let mut lo = i;
    while lo > 0 && up(rf[lo - 1]) == s[(l - (i - (lo - 1)) % l) % l] {
        lo -= 1;
    }
    b - lo
}

static STRAND2_OFF: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_STRAND2_OFF").is_ok_and(|v| v == "1"));

static ASM_CLIPS: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_ASM_CLIPS").is_ok_and(|v| v == "1"));
// CALLWGS_ASM_KMORE=1: k-mer sizes up to 85 when 25-55 all give cycles (VNTRs with long units)
static ASM_KMORE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_ASM_KMORE").is_ok_and(|v| v == "1"));

static CAND_AF: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CAND_AF").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

static FEATURES: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_FEATURES").is_ok_and(|v| v == "1"));
static MIN_QUAL: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MIN_QUAL").ok().and_then(|v| v.parse().ok()).unwrap_or(if MODEL.is_some() { 5.0 } else { 10.0 }));

/// CALLWGS_MODEL=1: a learned model (gradient-boosted trees over the FT features, trained on HG002
/// chr20 with GIAB v4.2.1 labels from vcfeval --squash-ploidy) decides PASS for every site down to
/// MIN_QUAL 5, including sites the rules filtered or left below QUAL 10. Threshold
/// CALLWGS_MODEL_THR (0.4: fewest errors on HG003 and HG004, 4.12.)
static MODEL: std::sync::LazyLock<Option<crate::gbdt::Model>> = std::sync::LazyLock::new(|| {
    // CALLWGS_MODEL=2: trained on HG002 chr17-22 (484k sites, 28 features), threshold 0.5
    // CALLWGS_MODEL=3: 39 features; mean of two models, one from HG002 chr17-22, one from HG002
    // chr15-22 with chr20 of HG001 and HG005 (the mean was better than either on HG003 and HG004)
    match crate::cfg::var("CALLWGS_MODEL").as_deref() {
        Ok("1") => Some(crate::gbdt::Model::from_text(include_str!("../models/real_v1.txt")).expect("models/real_v1.txt")),
        Ok("2") => Some(crate::gbdt::Model::from_text(include_str!("../models/real_v2.txt")).expect("models/real_v2.txt")),
        Ok("3") => Some(crate::gbdt::Model::from_text(include_str!("../models/real_v3.txt")).expect("models/real_v3.txt")),
        _ => None,
    }
});
/// CALLWGS_DEPTH_MODEL=1: with the models 3, samples of low depth are judged by models that learned
/// from halved reads as well: from LOW_FULL (mean depth) down in full, from LOW_NONE up not at all,
/// between them by the weighted mean of the log-odds. One model for all depths was worse at 39x
/// (HG003 chr20 100 -> 154 wrong SNV decisions), the models 3 alone at 19x (347 -> 572)
static LOW_MODEL: std::sync::LazyLock<Option<crate::gbdt::Model>> = std::sync::LazyLock::new(|| {
    low("CALLWGS_MODEL").then(|| crate::gbdt::Model::from_text(include_str!("../models/real_v3_low.txt")).expect("models/real_v3_low.txt"))
});
static LOW_GT_MODEL: std::sync::LazyLock<Option<crate::gbdt::Model>> = std::sync::LazyLock::new(|| {
    low("CALLWGS_GT_MODEL").then(|| crate::gbdt::Model::from_text(include_str!("../models/gt_v3_low.txt")).expect("models/gt_v3_low.txt"))
});
const LOW_FULL: f64 = 27.0;
const LOW_NONE: f64 = 37.0;
static LOW_WEIGHT: std::sync::OnceLock<f32> = std::sync::OnceLock::new();

fn low(name: &str) -> bool {
    crate::cfg::var("CALLWGS_DEPTH_MODEL").is_ok_and(|v| v == "1") && crate::cfg::var(name).as_deref() == Ok("3")
}

/// share of the models for low depth at the depth of a sample
fn low_weight(depth: f64) -> f32 {
    ((LOW_NONE - depth) / (LOW_NONE - LOW_FULL)).clamp(0.0, 1.0) as f32
}

/// the depth of the sample decides which models judge its calls; gives their share for low depth
pub fn set_depth(depth: Option<f64>) -> f32 {
    *LOW_WEIGHT.get_or_init(|| if low("CALLWGS_MODEL") || low("CALLWGS_GT_MODEL") { depth.map_or(0.0, low_weight) } else { 0.0 })
}

fn blend(m: &crate::gbdt::Model, low: &Option<crate::gbdt::Model>, x: &[f32]) -> f32 {
    match (low, LOW_WEIGHT.get().copied().unwrap_or(0.0)) {
        (Some(l), w) if w > 0.0 => {
            let z = if w < 1.0 { (1.0 - w) * m.margin(x) } else { 0.0 } + w * l.margin(x);
            1.0 / (1.0 + (-z).exp())
        }
        _ => m.prob(x),
    }
}
static MODEL_THR: std::sync::LazyLock<f32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MODEL_THR").ok().and_then(|v| v.parse().ok()).unwrap_or(if crate::cfg::var("CALLWGS_MODEL").as_deref() != Ok("1") { 0.5 } else { 0.4 }));
/// CALLWGS_GT_MODEL=1: a second model (same features, trained on the real HG002 sites, label
/// "genotype right" from plain vcfeval) flips 0/1 and 1/1 of biallelic calls it doubts
/// (probability below CALLWGS_GT_THR, 0.5)
static GT_MODEL: std::sync::LazyLock<Option<crate::gbdt::Model>> = std::sync::LazyLock::new(|| {
    match crate::cfg::var("CALLWGS_GT_MODEL").as_deref() {
        Ok("1") => Some(crate::gbdt::Model::from_text(include_str!("../models/gt_v1.txt")).expect("models/gt_v1.txt")),
        Ok("2") => Some(crate::gbdt::Model::from_text(include_str!("../models/gt_v2.txt")).expect("models/gt_v2.txt")),
        Ok("3") => Some(crate::gbdt::Model::from_text(include_str!("../models/gt_v3.txt")).expect("models/gt_v3.txt")),
        _ => None,
    }
});
/// CALLWGS_GT_THR_HET: own threshold for turning a called 0/1 into 1/1 (HG003 chr20: most wrong
/// flips went this way, with a third or more of the reads on the reference). Measured 5.12.:
/// 0.2 HG003 indel 173->163 but HG004 194->198 (true 1/1 with 10 of 27 stutter reads), 0.05 worse
/// on both; not adopted
static GT_THR_HET: std::sync::LazyLock<f32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_GT_THR_HET").ok().and_then(|v| v.parse().ok()).unwrap_or(*GT_THR));
static GT_THR: std::sync::LazyLock<f32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_GT_THR").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5));

static KEEP12: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_KEEP12").is_ok_and(|v| v == "1"));

static STRAND_ML: std::sync::LazyLock<u8> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_STRAND_ML").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

// CALLWGS_PRIOR12=x: prior of a genotype with two different alternative alleles het(a)·x instead
// of het(a)·het(b) (GATK style); in tandem repeats both alleles of a true 1/2 are usually seen,
// and het^2 folded them into 1/1 (HG003 chr20 6794936 CTT>C,CT: 1/2 lost to 2/2 by the prior alone)
static PRIOR12: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_PRIOR12").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

static CONFLICT_SEQ: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CONFLICT_SEQ").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// CALLWGS_CONFLICT_SNV=1: an SNV that at least CALLWGS_CONFLICT_SEQ fragments show stays a candidate
/// when an assembled deletion covers it, as an indel does; it can lie on the other allele. Where
/// it is called, all calls of its cluster are unsure (DOUBT=OVERLAP): the SNV can also come from
/// reads placed wrongly over the deletion.
static CONFLICT_SNV: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CONFLICT_SNV").is_ok_and(|v| v == "1"));

static SAME_SEQ: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SAME_SEQ").is_ok_and(|v| v == "1"));

/// CALLWGS_SAME_SEQ=1: of haplotypes with the same sequence only the simplest one stays. Two SNVs in
/// a repeat can give the same bases as a deletion and an insertion around it. With both sets of events
/// among the haplotypes, each event looked needless (the other set explains the reads as well) and
/// neither was called: HG004 chr20:56906434 A>G, in 29 of 32 reads.
fn one_per_sequence(haps: &mut Vec<Vec<usize>>, seqs: &mut Vec<Vec<u8>>, cl: &[Allele]) {
    // a mismatch 4, a gap 8 and 1 for each base of it
    let cost = |h: &[usize]| -> usize {
        h.iter()
            .map(|&i| {
                let (r, a) = (&cl[i].r#ref, &cl[i].alt);
                if r.len() == a.len() { 4 * r.iter().zip(a).filter(|(x, y)| x != y).count() } else { 8 + r.len().abs_diff(a.len()) }
            })
            .sum()
    };
    let mut best: HashMap<&[u8], usize> = HashMap::new();
    for (i, s) in seqs.iter().enumerate() {
        let b = best.entry(s).or_insert(i);
        if cost(&haps[i]) < cost(&haps[*b]) {
            *b = i;
        }
    }
    if best.len() == seqs.len() {
        return;
    }
    let mut keep: Vec<usize> = best.into_values().collect();
    keep.sort();
    *haps = keep.iter().map(|&i| std::mem::take(&mut haps[i])).collect();
    *seqs = keep.iter().map(|&i| std::mem::take(&mut seqs[i])).collect();
}

/// Records of two different alleles, each a set of events, over their common span: REF, first and
/// second ALT, genotype. CALLWGS_SPLIT_PARTS=1 (`apart`): events apart from each other get a record
/// each. One false long deletion among the candidates joined places 136 bases apart into one record
/// with 138 bases of REF, in which a comparison or a database lookup misses the variant.
fn split_parts(s1: &[&Allele], s2: &[&Allele], rf: &[u8], off: u64, apart: bool) -> Vec<(Allele, Option<Vec<u8>>, (u8, u8))> {
    let mut ev: Vec<(u64, u64)> = s1.iter().chain(s2).map(|a| (a.pos, a.pos + a.r#ref.len() as u64)).collect();
    ev.sort();
    let mut parts: Vec<(u64, u64)> = vec![];
    for (a, b) in ev {
        match parts.last_mut() {
            Some(l) if a < l.1 || !apart => l.1 = l.1.max(b),
            _ => parts.push((a, b)),
        }
    }
    let alt_of = |s: &[&Allele], ps: u64, pe: u64| {
        let mut evs: Vec<&&Allele> = s.iter().filter(|a| a.pos >= ps && a.pos < pe).collect();
        evs.sort_by_key(|a| a.pos);
        let mut v = vec![];
        let mut pos = ps;
        for a in evs {
            v.extend(&rf[(pos - off) as usize..(a.pos - off) as usize]);
            v.extend(&a.alt);
            pos = a.pos + a.r#ref.len() as u64;
        }
        v.extend(&rf[(pos - off) as usize..(pe - off) as usize]);
        v
    };
    parts
        .into_iter()
        .map(|(ps, pe)| {
            let refs = rf[(ps - off) as usize..(pe - off) as usize].to_vec();
            let (a1, a2) = (alt_of(s1, ps, pe), alt_of(s2, ps, pe));
            let (alt, alt2, gt) = if a1 == a2 {
                (a1, None, (1, 1))
            } else if a1 == refs {
                (a2, None, (0, 1))
            } else if a2 == refs {
                (a1, None, (0, 1))
            } else {
                (a1, Some(a2), (1, 2))
            };
            (Allele { pos: ps, r#ref: refs, alt }, alt2, gt)
        })
        .collect()
}

static SPLIT_PARTS: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SPLIT_PARTS").is_ok_and(|v| v == "1"));

static STRAND_KEEP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_STRAND_KEEP").is_ok_and(|v| v == "1"));

static CL_REST: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CL_REST").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

static CLIP_TRIGGER: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_CLIP_TRIGGER").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

static MAX_DEPTH: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MAX_DEPTH").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

static TRACT_JOIN: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_TRACT_JOIN").is_ok_and(|v| v == "1"));

/// How far a candidate pulls later candidates into its cluster: 40 bp past its end, and with
/// CALLWGS_TRACT_JOIN=1 an indel also to the end of the repeat tract it sits in (two indels in one
/// long tract are often the two haplotypes of one site: HG002 chr20:20939447 C>CTCTT and
/// 20939498 17-bp deletion, 51 bp apart in a 60-bp CTTT tract, each alone looked 1/1 or wrong)
fn reach(rf: &[u8], off: u64, x: &Allele) -> u64 {
    let e = x.pos + x.r#ref.len() as u64 + 40;
    if !*TRACT_JOIN || x.r#ref.len() == x.alt.len() || x.pos < off {
        return e;
    }
    let i = (x.pos - off) as usize + 1;
    let up = |b: u8| b.to_ascii_uppercase();
    let mut best = i;
    for u in 1..=6usize {
        if i + u > rf.len() {
            break;
        }
        let mut b = i + u;
        while b < rf.len() && up(rf[b]) == up(rf[b - u]) {
            b += 1;
        }
        if b - i >= 2 * u {
            best = best.max(b);
        }
    }
    e.max(off + best as u64 + 1)
}

/// Call variants whose cluster starts in [start, end) (0-based) of `chrom`. `rf` is the reference
/// from `off` on (upper case) and must cover the reads plus a margin; `rs` are the prepared reads
/// overlapping the window with its margin. Candidates are grouped into clusters (gaps <= 40 bp);
/// a cluster belongs to the window holding its first candidate, so windows never split one.
pub fn call_window(rs: &[Read], rf: &[u8], off: u64, chrom: &str, start: u64, end: u64, p: &Params) -> Vec<Call> {
    let t_c = std::time::Instant::now();
    let cands = candidates(rs, rf, off, p);
    prof::add(0, t_c.elapsed(), cands.len() as u64);
    let lo = start.saturating_sub(p.window_margin);
    let hi = end + p.window_margin;
    let mut keys: Vec<Allele> = cands.keys().filter(|a| a.pos >= lo && a.pos < hi && a.pos >= off + p.flank as u64 && a.pos + (a.r#ref.len() + p.flank) as u64 <= off + rf.len() as u64).cloned().collect();
    // CALLWGS_CAND_AF=x: substitutions seen in fewer than x of the fragments covering them are
    // sequencing noise for a germline caller; they open no cluster and add no haplotypes
    if *CAND_AF > 0.0 {
        let mut dd = vec![0i32; rf.len() + 1];
        for r in rs {
            let (a, b) = (r.start.max(off) - off, r.end.max(off) - off);
            let (a, b) = ((a as usize).min(rf.len()), (b as usize).min(rf.len()));
            if a < b {
                dd[a] += 1;
                dd[b] -= 1;
            }
        }
        let mut depth = vec![0u32; rf.len()];
        let mut c = 0i32;
        for i in 0..rf.len() {
            c += dd[i];
            depth[i] = c.max(0) as u32;
        }
        // substitutions near an indel candidate stay: in repeats they hold reads that would
        // otherwise count for the reference (homozygous homopolymer deletions turned 0/1)
        let mut indel_pos: Vec<u64> = keys.iter().filter(|a| a.r#ref.len() != a.alt.len()).map(|a| a.pos).collect();
        indel_pos.sort();
        keys.retain(|a| {
            if a.r#ref.len() != 1 || a.alt.len() != 1 {
                return true;
            }
            let k = indel_pos.partition_point(|&x| x + 60 < a.pos);
            if k < indel_pos.len() && indel_pos[k] <= a.pos + 60 {
                return true;
            }
            let d = depth[(a.pos - off) as usize].max(1) as f64;
            cands[a].0 as f64 >= *CAND_AF * d
        });
    }
    // CALLWGS_CLIP_TRIGGER=N: N or more reads soft-clipped (20+ bases) within 10 bp of each other,
    // with no candidate within 100 bp, open a cluster for the assembly alone (marked by an allele
    // with REF == ALT that is never genotyped), as GATK's active regions do: long insertions whose
    // reads all end in clips leave no CIGAR event (HG003 chr20:53632114 +42 bp, 52639314 +21 bp)
    if *CLIP_TRIGGER > 0 {
        let mut clips: Vec<u64> = vec![];
        for r in rs {
            if r.cigar.first().is_some_and(|c| c.0 == Op::SoftClip && c.1 >= p.long_clip) {
                clips.push(r.start);
            }
            if r.cigar.last().is_some_and(|c| c.0 == Op::SoftClip && c.1 >= p.long_clip) {
                clips.push(r.end);
            }
        }
        clips.sort_unstable();
        let mut kpos: Vec<u64> = keys.iter().map(|a| a.pos).collect();
        kpos.sort_unstable();
        let mut i = 0;
        while i < clips.len() {
            let mut j = i;
            while j + 1 < clips.len() && clips[j + 1] <= clips[i] + 10 {
                j += 1;
            }
            let x = clips[i];
            if j + 1 - i >= *CLIP_TRIGGER as usize && x >= lo && x < hi && x >= off + p.flank as u64 && x + (p.flank as u64) < off + rf.len() as u64 {
                // CALLWGS_CLIP_NEAR=d: free of candidates only within d bases instead of 100 (HG004
                // chr20 16134624, 38-base insertion: 7 reads clipped there, SNV candidates 90 bp away)
                let d = *CLIP_NEAR;
                let k = kpos.partition_point(|&y| y + d < x);
                if k >= kpos.len() || kpos[k] > x + d {
                    let b = rf[(x - off) as usize];
                    keys.push(Allele { pos: x, r#ref: vec![b], alt: vec![b] });
                    kpos.insert(k, x);
                }
                i = j + 1;
            } else {
                i += 1;
            }
        }
    }
    keys.sort();
    // clusters of candidates
    let mut clusters: Vec<Vec<Allele>> = vec![];
    for a in keys {
        match clusters.last_mut() {
            Some(c) if a.pos <= c.iter().map(|x| reach(rf, off, x)).max().unwrap() && (*MAX_SPAN_CL == 0 || a.pos < c[0].pos + *MAX_SPAN_CL) => c.push(a),
            _ => clusters.push(vec![a]),
        }
    }
    clusters.retain(|c| c[0].pos >= start && c[0].pos < end);
    let mut calls = vec![];
    let n_calls = std::cell::Cell::new(0usize);
    // the second value: candidates that did not fit into their cluster (CALLWGS_CL_REST), and the
    // number of calls before that cluster
    let mut todo: std::collections::VecDeque<(Vec<Allele>, Option<usize>)> = clusters.into_iter().map(|c| (c, None)).collect();
    while let Some((mut cl0, rest)) = todo.pop_front() {
        let first = rest.unwrap_or(calls.len());
        if rest.is_some() {
            // next to an indel of the cluster they are mostly the same change seen by reads aligned
            // without it (HG003, HG006, HG007: 46 of 48 false ones there, 33 of 47 real ones not)
            cl0.retain(|a| !calls[first..].iter().any(|c: &Call| c.filter != "Strand" && (c.allele.r#ref.len() != c.allele.alt.len() || c.alt2.as_ref().is_some_and(|b| b.len() != c.allele.r#ref.len())) && c.allele.pos.abs_diff(a.pos) <= 60));
            if cl0.is_empty() {
                continue;
            }
        }
        let _g = prof::ClusterGuard::new(&n_calls);
        // alignment candidates: the best supported 5 of a cluster form all combinations
        let trigger = cl0.iter().any(|a| a.r#ref == a.alt);
        let mut cl: Vec<Allele> = cl0.iter().filter(|a| a.r#ref != a.alt).cloned().collect();
        // CALLWGS_CL_MAX=N: keep N instead of 5 (dense het SNV runs lost their weakest SNV:
        // HG003 chr20 5309435 between 5 called SNVs in 37 bp, 13 alt reads at MAPQ 60)
        // (only clusters of substitutions: with indels it cost indel FN, HG003 87->106 at 6)
        let cl_max = if cl.iter().all(|a| a.r#ref.len() == 1 && a.alt.len() == 1) { *CL_MAX } else { 5 };
        if cl.len() > cl_max {
            cl.sort_by_key(|a| std::cmp::Reverse(cands[a].0));
            let mut left = cl.split_off(cl_max);
            // CALLWGS_CL_REST=20: up to 20 SNVs that do not fit are genotyped as a cluster of their own
            // instead of being dropped without a record. Larger groups lie in the satellites (chr20 25.5 to
            // 33 Mb took twice the time with them) and gave no real variant in HG003 and HG004
            if *CL_REST > 0 {
                left.retain(|a| a.r#ref.len() == 1 && a.alt.len() == 1 && !cl.iter().any(|b| overlaps(a, b)));
                if !left.is_empty() && (rest.is_some() || left.len() <= *CL_REST) {
                    left.sort();
                    todo.push_front((left, Some(first)));
                }
            }
            cl.sort();
        }
        let n_sub = cl.len();
        // local assembly over the cluster window: complex alleles the aligner placed differently
        let mut asm_haps: Vec<Vec<Allele>> = vec![];
        // CALLWGS_ASM_SKIP=1: a cluster of substitutions only, where no read over it has a gap or a
        // soft clip, holds nothing an assembly could find; it is not assembled
        let simple = *ASM_SKIP && cl0.iter().all(|a| a.r#ref.len() == 1 && a.alt.len() == 1) && {
            let cs0 = cl0[0].pos;
            let ce0 = cl0.iter().map(|a| a.pos + 1).max().unwrap();
            near(rs, cs0.saturating_sub(50), ce0 + 50).iter().filter(|r| r.start < ce0 + 50 && r.end + 50 > cs0).all(|r| r.cigar.iter().all(|c| c.0 == Op::Match))
        };
        if p.assemble && !simple && rest.is_none() {
            let cs0 = cl0.iter().map(|a| a.pos).min().unwrap();
            let ce0 = cl0.iter().map(|a| a.pos + a.r#ref.len() as u64).max().unwrap();
            let ws0 = cs0.saturating_sub(p.flank as u64).max(off);
            let we0 = (ce0 + p.flank as u64).min(off + rf.len() as u64);
            let refw = &rf[(ws0 - off) as usize..(we0 - off) as usize];
            let reads: Vec<(&[u8], &[u8])> = near(rs, ws0, we0)
                .iter()
                .filter(|r| r.start < we0 && r.end > ws0)
                .map(|r| {
                    // long soft clips are not used
                    // (CALLWGS_ASM_CLIPS=1: they are, as in GATK: a read clipped at an insertion
                    // longer than the aligner's gap carries the inserted sequence only in its clip)
                    let a = match r.cigar.first() { Some(&(Op::SoftClip, k)) if k >= p.long_clip && !*ASM_CLIPS && !trigger => k as usize, _ => 0 };
                    let b = match r.cigar.last() { Some(&(Op::SoftClip, k)) if k >= p.long_clip && !*ASM_CLIPS && !trigger => r.seq.len() - k as usize, _ => r.seq.len() };
                    let b = b.max(a);
                    (&r.seq[a..b], &r.qual[a..b])
                })
                .collect();
            let dbg = crate::cfg::var("CALLWGS_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| d >= ws0 && d < we0);
            let t_a = std::time::Instant::now();
            let assembled = assemble::assemble(refw, &reads, if *ASM_KMORE { &assemble::MORE_K } else { &assemble::DEFAULT });
            prof::add(1, t_a.elapsed(), 1);
            if dbg {
                eprintln!("assembly window {}-{}: {} haplotypes", ws0 + 1, we0, assembled.len());
                for h in &assembled {
                    eprintln!("  {}", String::from_utf8_lossy(h));
                }
            }
            for h in assembled.iter().skip(1) {
                let t_e = std::time::Instant::now();
                let ev0 = assemble::events(refw, h);
                prof::add(10, t_e.elapsed(), 1);
                let mut ev: Vec<Allele> = ev0.into_iter().map(|(o, r, a)| Allele { pos: ws0 + o as u64, r#ref: r, alt: a }).collect();
                // left-align each event only where the haplotype stays the same (an indel must not
                // slide over a neighbouring event of the same haplotype)
                for i in 0..ev.len() {
                    let n = normalise(ev[i].clone(), rf, off);
                    if n != ev[i] {
                        let mut trial = ev.clone();
                        trial[i] = n;
                        let ok = trial.iter().enumerate().all(|(x, a)| trial[x + 1..].iter().all(|b| !overlaps(a, b)))
                            && haplotype(rf, off, ws0, we0, &trial.iter().collect::<Vec<_>>()) == *h;
                        if ok {
                            ev = trial;
                        }
                    }
                }
                if dbg {
                    eprintln!("events {:?}", ev.iter().map(|a| (a.pos + 1, String::from_utf8_lossy(&a.r#ref).into_owned(), String::from_utf8_lossy(&a.alt).into_owned())).collect::<Vec<_>>());
                }
                let ev: Vec<Allele> = ev.into_iter().filter(|a| a.pos + 20 >= cs0 && a.pos < ce0 + 20 && a.pos >= off + p.flank as u64).collect();
                if !ev.is_empty() && !asm_haps.contains(&ev) {
                    asm_haps.push(ev);
                }
            }
        }
        for h in &asm_haps {
            for a in h {
                if !cl.contains(a) {
                    cl.push(a.clone());
                }
            }
        }
        if cl.is_empty() {
            continue;
        }
        let cs = cl.iter().map(|a| a.pos).min().unwrap();
        let ce = cl.iter().map(|a| a.pos + a.r#ref.len() as u64).max().unwrap();
        let ws = cs.saturating_sub(p.flank as u64).max(off);
        let we = (ce + p.flank as u64).min(off + rf.len() as u64);
        // haplotypes: every combination of the alignment candidates without overlapping alleles,
        // every assembled haplotype, and each assembled haplotype with one more alignment candidate.
        // An alignment candidate that overlaps an assembled event without being it is another
        // representation of that allele and is left out (representations must not be mixed).
        let no_overlap = |set: &[usize]| set.iter().enumerate().all(|(x, &i)| set[x + 1..].iter().all(|&j| !overlaps(&cl[i], &cl[j])));
        let covered = std::cell::RefCell::new(vec![]);
        let conflict: Vec<bool> = (0..n_sub)
            .map(|i| {
                asm_haps.iter().flatten().any(|e| {
                    if e == &cl[i] || !overlaps(e, &cl[i]) {
                        return false;
                    }
                    // CALLWGS_CONFLICT_SEQ=N: only another representation of the same sequence
                    // conflicts; a different allele at the same place (T>TGG next to an assembled
                    // T>TG) stays a candidate (HG003 chr20: 1/2 sites in repeats called 1/1 because
                    // the assembly kept only one of the two alleles)
                    // only well supported candidates (CALLWGS_CONFLICT_SEQ=N fragments): noise
                    // indels of a few reads in repeats crowded out the assembled haplotypes
                    if *CONFLICT_SEQ == 0 || cands.get(&cl[i]).map_or(0, |c| c.0) < *CONFLICT_SEQ || e.r#ref.len() == e.alt.len() {
                        return true;
                    }
                    if cl[i].r#ref.len() == cl[i].alt.len() {
                        let keep = *CONFLICT_SNV && e.r#ref.len() > e.alt.len();
                        if keep {
                            covered.borrow_mut().push(i);
                        }
                        return !keep;
                    }
                    let a = e.pos.min(cl[i].pos).saturating_sub(60).max(off);
                    let b = (e.pos + e.r#ref.len() as u64).max(cl[i].pos + cl[i].r#ref.len() as u64);
                    let b = (b + 60 + tract_len(rf, (cl[i].pos - off) as usize, cl[i].r#ref.len()) as u64).min(off + rf.len() as u64);
                    haplotype(rf, off, a, b, &[e]) == haplotype(rf, off, a, b, &[&cl[i]])
                })
            })
            .collect();
        let free: Vec<usize> = (0..n_sub).filter(|&i| !conflict[i]).collect();
        let mut haps: Vec<Vec<usize>> = vec![];
        // CALLWGS_READ_HAPS=1 with more than 2 candidates: instead of every combination, the
        // reference, each candidate alone and every combination seen together in at least
        // `min_support` fragments (real haplotypes show up in reads, random combinations do not)
        // CALLWGS_CL_READ_HAPS=K: the same for clusters with more than K free candidates only
        // (2^N combinations grow too fast once CL_MAX is raised)
        let masks: Vec<u32> = if (*READ_HAPS && free.len() > 2) || (*CL_READ_HAPS > 0 && free.len() > *CL_READ_HAPS) {
            let mut by_frag: HashMap<&[u8], u32> = HashMap::new();
            for (bit, &i) in free.iter().enumerate() {
                if let Some((_, names)) = cands.get(&cl[i]) {
                    for nm in names {
                        *by_frag.entry(nm.as_slice()).or_insert(0) |= 1 << bit;
                    }
                }
            }
            let mut cnt: HashMap<u32, u32> = HashMap::new();
            for &m in by_frag.values() {
                *cnt.entry(m).or_insert(0) += 1;
            }
            let mut v: Vec<u32> = vec![0];
            v.extend((0..free.len()).map(|b| 1u32 << b));
            let mut seen: Vec<u32> = cnt.into_iter().filter(|&(m, c)| c >= p.min_support && m.count_ones() > 1).map(|(m, _)| m).collect();
            seen.sort();
            v.extend(seen);
            v
        } else {
            (0u32..(1u32 << free.len())).collect()
        };
        for mask in masks {
            let set: Vec<usize> = (0..free.len()).filter(|i| mask & (1 << i) != 0).map(|i| free[i]).collect();
            if no_overlap(&set) && !haps.contains(&set) {
                haps.push(set);
            }
        }
        for h in &asm_haps {
            let mut set: Vec<usize> = h.iter().map(|a| cl.iter().position(|x| x == a).unwrap()).collect();
            set.sort();
            set.dedup();
            if !no_overlap(&set) {
                continue;
            }
            let mut add = vec![set.clone()];
            for &i in &free {
                if !set.contains(&i) {
                    let mut t = set.clone();
                    t.push(i);
                    t.sort();
                    if no_overlap(&t) {
                        add.push(t);
                    }
                }
            }
            for t in add {
                if haps.len() < p.max_haplotypes && !haps.contains(&t) {
                    haps.push(t);
                }
            }
        }
        // trimmed evaluation window (CALLWGS_TRIM bases around the cluster, more in tandem repeats):
        // the reads are scored only over it, the haplotypes reach a little further for indels
        let trim_win: Option<(u64, u64)> = (*TRIM > 0).then(|| {
            let tract = cl.iter().map(|a| tract_len(rf, (a.pos - off) as usize, a.r#ref.len())).max().unwrap_or(0) as u64;
            let dup = if *TRIM_DUP { cl.iter().map(|a| dup_tract(rf, off, a)).max().unwrap_or(0) as u64 } else { 0 };
            let t = (*TRIM).max(tract + 20).max(dup + 20);
            (cs.saturating_sub(t).max(off), (ce + t).min(off + rf.len() as u64))
        });
        let (ws, we) = match trim_win {
            Some((ta, tb)) => {
                let slack = 20 + cl.iter().map(|a| a.r#ref.len().max(a.alt.len())).max().unwrap_or(1) as u64;
                (ta.saturating_sub(slack).max(off), (tb + slack).min(off + rf.len() as u64))
            }
            None => (ws, we),
        };
        let mut seqs: Vec<Vec<u8>> = haps.iter().map(|h| haplotype(rf, off, ws, we, &h.iter().map(|&i| &cl[i]).collect::<Vec<_>>())).collect();
        if *SAME_SEQ {
            one_per_sequence(&mut haps, &mut seqs, &cl);
        }
        let mut rds: Vec<&Read> = near(rs, cs, ce).iter().filter(|r| r.start < ce && r.end > cs).collect();
        // CALLWGS_MAX_DEPTH=N: a cluster under more than N reads (collapsed repeats, satellites) is
        // genotyped from N evenly spaced reads; the pair-HMM cost there grew with depth squared
        // (reads x haplotypes from those reads)
        let depth_all = rds.len();
        if *MAX_DEPTH > 0 && rds.len() > *MAX_DEPTH {
            let n = rds.len();
            rds = (0..*MAX_DEPTH).map(|k| rds[k * n / *MAX_DEPTH]).collect();
        }
        if rds.is_empty() {
            continue;
        }
        // base qualities as GATK HaplotypeCaller: below Q18 lowered to Q6, capped at the read's MAPQ
        // (quality 0 of disagreeing mates stays uninformative)
        let quals: Vec<Vec<u8>> = rds
            .iter()
            .map(|r| {
                let mut q: Vec<u8> = r.qual.iter().map(|&q| if q == 0 { 0 } else if q < p.low_base_q { 6 } else { q.min(r.mapq) }).collect();
                // long soft clips (chimeric or junk read ends) are no evidence: uninformative; short
                // ones stay (a read ending inside a homopolymer is often clipped by a few bases)
                // (in a cluster opened by clips, CALLWGS_CLIP_TRIGGER, the clipped bases are the evidence)
                if let Some(&(Op::SoftClip, k)) = r.cigar.first().filter(|c| c.1 >= p.long_clip && !trigger) {
                    q.iter_mut().take(k as usize).for_each(|x| *x = 0);
                }
                if let Some(&(Op::SoftClip, k)) = r.cigar.last().filter(|c| c.1 >= p.long_clip && !trigger) {
                    let n = q.len();
                    q.iter_mut().skip(n.saturating_sub(k as usize)).for_each(|x| *x = 0);
                }
                q
            })
            .collect();
        let t_h = std::time::Instant::now();
        let cells: u64 = rds.iter().map(|r| r.seq.len() as u64).sum::<u64>() * seqs.iter().map(|h| h.len() as u64).sum::<u64>();
        let masks: Vec<HapMask> = seqs.iter().map(|h| HapMask::new(h)).collect();
        let hap_shift: usize = cl.iter().map(|a| a.r#ref.len().abs_diff(a.alt.len())).sum();
        let fast_ok = *FAST
            && cl.iter().all(|a| a.r#ref.len() == 1 && a.alt.len() == 1)
            && cl.iter().map(|a| tract_len(rf, (a.pos - off) as usize, 1)).max().unwrap_or(0) < 8;
        let lik: Vec<Vec<f64>> = rds
            .iter()
            .zip(&quals)
            .map(|(r, q)| {
                let (qa, qb, pa) = match trim_win {
                    Some((ta, tb)) => query_range(r, ta, tb),
                    None => query_range(r, 0, u64::MAX),
                };
                // fast path (CALLWGS_FAST=1): substitutions only, outside tandem repeats, and the read
                // aligned without gaps or clips over the scored bases: the gapless path dominates the
                // pair-HMM sum, so the likelihood is the product of the base emissions along it
                if fast_ok {
                    if let Some(start) = gapless_start(r, qa, qb) {
                        if start >= ws && start + (qb - qa) as u64 <= we {
                            let o = (start - ws) as usize;
                            prof::add(7, std::time::Duration::ZERO, 1);
                            return seqs
                                .iter()
                                .map(|h| {
                                    let mut l = 0.0;
                                    for k in qa..qb {
                                        let e = 10f64.powf(-(q[k] as f64) / 10.0).min(0.75);
                                        let (rb, hb) = (r.seq[k].to_ascii_uppercase(), h[o + k - qa]);
                                        l += if rb == hb || rb == b'N' || hb == b'N' { (1.0 - e).log10() } else { (e / 3.0).log10() };
                                    }
                                    l
                                })
                                .collect();
                        }
                    }
                }
                prof::add(3, std::time::Duration::ZERO, 1);
                let gq = gap_open_quals_range(&r.seq, qa, qb);
                let rr = ReadRows::new(&r.seq[qa..qb], &q[qa..qb], &gq);
                if *BAND > 0 {
                    // band around the read's own diagonal on the haplotypes: wide enough for the
                    // cluster's indels and the read's own gaps
                    let gaps: usize = r.cigar.iter().filter(|c| matches!(c.0, Op::Ins | Op::Del)).map(|c| c.1 as usize).sum();
                    let half = *BAND + hap_shift + gaps;
                    let o = pa - ws as i64;
                    if *HMM8 {
                        return pair_hmm_banded_many(&rr, &masks, o, half);
                    }
                    return masks.iter().map(|h| pair_hmm_banded(&rr, h, o, half)).collect();
                }
                masks.iter().map(|h| pair_hmm(&rr, h)).collect()
            })
            .collect();
        prof::add(2, t_h.elapsed(), cells);
        let _t_gt = prof::Timer(11, std::time::Instant::now());
        // one-strand alleles: an allele that only reads of one strand support while the other strand
        // covers the site with reads against it is a sequencing artifact (e.g. phasing errors after a
        // long homopolymer); haplotypes containing it are not considered
        let mut artifact = vec![false; cl.len()];
        // CALLWGS_STRAND_ML=1: one-strand alleles stay in, their strand test is a feature of the
        // learned model instead (HG003 chr20: 47 of 276 missed SNVs had alt reads on one strand only).
        // Measured 4.12. (model retrained with the feature): HG003 +19 TP / +23 FP, HG004 +8 / +13,
        // no gain; off
        // =2: only SNVs stay in. With the models v3 their errors fall in all samples (see CHANGELOG),
        // those of the indels rise (HG003 chr20 135 -> 144)
        let mut art_score = vec![0f64; cl.len()];
        for i in 0..cl.len() {
            let (mut sf, mut sr, mut nf, mut nr) = (0u32, 0u32, 0u32, 0u32);
            for (k, l) in lik.iter().enumerate() {
                let with = haps.iter().enumerate().filter(|(_, h)| h.contains(&i)).map(|(x, _)| l[x]).fold(f64::NEG_INFINITY, f64::max);
                let without = haps.iter().enumerate().filter(|(_, h)| !h.contains(&i)).map(|(x, _)| l[x]).fold(f64::NEG_INFINITY, f64::max);
                let rev = rds[k].flags & 0x10 != 0;
                if with - without > 0.2 {
                    if rev { sr += 1 } else { sf += 1 }
                } else if without - with > 0.2 {
                    if rev { nr += 1 } else { nf += 1 }
                }
            }
            let one_sided = (sf == 0 && nf >= p.strand_other_min && sr >= p.strand_support_min)
                || (sr == 0 && nr >= p.strand_other_min && sf >= p.strand_support_min);
            if one_sided {
                art_score[i] = -10.0 * fisher(nf, nr, sf, sr).max(1e-300).log10();
            }
            if one_sided && -10.0 * fisher(nf, nr, sf, sr).max(1e-300).log10() > p.strand_fs && !(*STRAND_ML == 1 || *STRAND_ML == 2 && cl[i].r#ref.len() == cl[i].alt.len()) {
                artifact[i] = true;
                // CALLWGS_STRAND_KEEP=1: written as rejected (FILTER Strand) instead of vanishing;
                // among them are real indels whose reads happen to be of one strand
                if *STRAND_KEEP && !*FEATURES {
                    calls.push(Call { chrom: chrom.to_string(), allele: cl[i].clone(), alt2: None, qual: 0.0, gt: (0, 1), gq: 0, ad: (nf + nr, sf + sr), dp: rds.len() as u32, filter: "Strand".into(), fs: art_score[i], sor: sor(nf, nr, sf, sr), conf: None, doubt: "", feat: vec![] });
                }
            }
        }
        let usable_h: Vec<usize> = (0..haps.len()).filter(|&x| !haps[x].iter().any(|&i| artifact[i])).collect();
        // sites: groups of overlapping alleles, genotyped one by one with the read likelihoods
        // marginalised over the haplotypes (as GATK): an allele draws its evidence only from the
        // reads that need it, not from other alleles on the same haplotype
        let alive: Vec<usize> = (0..cl.len()).filter(|&i| !artifact[i]).collect();
        let mut sites: Vec<Vec<usize>> = vec![];
        for &i in &alive {
            let hit: Vec<usize> = (0..sites.len()).filter(|&k| sites[k].iter().any(|&j| overlaps(&cl[i], &cl[j]))).collect();
            let mut merged = vec![i];
            for &k in hit.iter().rev() {
                merged.extend(sites.remove(k));
            }
            merged.sort();
            sites.push(merged);
        }
        sites.sort();
        let (first_call, mut covered_called) = (calls.len(), false);
        for site in sites {
            // the site's alleles are the distinct combinations of its events on the haplotypes (an
            // assembled complex allele can hold several events of one site)
            let sig_of = |x: usize| -> Vec<usize> { site.iter().cloned().filter(|a| haps[x].contains(a)).collect() };
            let mut sigs: Vec<Vec<usize>> = vec![];
            for &x in &usable_h {
                let sg = sig_of(x);
                if !sg.is_empty() && !sigs.contains(&sg) {
                    sigs.push(sg);
                }
            }
            sigs.sort();
            let k = sigs.len();
            if k == 0 {
                continue;
            }
            // per read: log10 likelihood of each allele of the site (0 = none of them)
            let hap_idx: Vec<(usize, usize)> = usable_h
                .iter()
                .map(|&x| {
                    let sg = sig_of(x);
                    (x, if sg.is_empty() { 0 } else { sigs.iter().position(|y| y == &sg).unwrap() + 1 })
                })
                .collect();
            let la: Vec<Vec<f64>> = lik
                .iter()
                .zip(&rds)
                .map(|(l, rd)| {
                    let mut v = vec![-1e9f64; k + 1];
                    for &(x, idx) in &hap_idx {
                        v[idx] = v[idx].max(l[x]);
                    }
                    // a read is at most this much (log10) more likely on one allele than on another
                    // (as GATK HaplotypeCaller's global read mismapping rate, there Q45): one misplaced
                    // read whose mismatches fit a large indel perfectly must not outweigh dozens of
                    // reference reads. 5.0 instead of 4.5: at 4.5 HG007 NovaSeq chr13:32347011
                    // T>TTTTATAAAA (2 of 7 reads, true 0/1) fell to QUAL 29.8, just below the call limit
                    // CALLWGS_MQ_CAP=1: the read's own mapping quality bounds it as well (MAPQ 20: the
                    // read is elsewhere with probability 1 %, so it argues at most 2 log10)
                    let cap = if *MQ_CAP { MISMAP.min(rd.mapq as f64 / 10.0) } else { *MISMAP };
                    if cap > 0.0 {
                        let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                        for x in v.iter_mut() {
                            if *x > -1e8 {
                                *x = x.max(mx - cap);
                            }
                        }
                    }
                    v
                })
                .collect();
            if crate::cfg::var("CALLWGS_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| site.iter().any(|&a| cl[a].pos + 1 == d)) {
                eprintln!("site {:?}", site.iter().map(|&a| (cl[a].pos + 1, String::from_utf8_lossy(&cl[a].r#ref).into_owned(), String::from_utf8_lossy(&cl[a].alt).into_owned())).collect::<Vec<_>>());
                eprintln!("cluster {:?} haps {:?}", cl.iter().map(|a| a.pos + 1).collect::<Vec<_>>(), haps);
                for (r, v) in rds.iter().zip(&la) {
                    if crate::cfg::var("CALLWGS_DEBUG_ALL").is_ok() || v[1..].iter().any(|&x| x > v[0] + 0.2) {
                        eprintln!("{} flags={} start={} {:?}", String::from_utf8_lossy(&r.name), r.flags, r.start + 1, v.iter().map(|x| (x * 100.0).round() / 100.0).collect::<Vec<_>>());
                    }
                }
            }
            // stutter: in a long repeat tract a read can show a neighbouring tract length by
            // polymerase slippage, so one read argues at most `stutter_cap` (log10) against an
            // indel allele there; otherwise a few slipped reads turn a homozygous indel into 0/1
            let all_indel = sigs.iter().all(|sg| sg.iter().all(|&e| cl[e].r#ref.len() != cl[e].alt.len()));
            let tract = site.iter().map(|&a| tract_len(rf, (cl[a].pos - off) as usize, cl[a].r#ref.len())).max().unwrap_or(0);
            let cap = crate::cfg::var("CALLWGS_STUTTER_CAP").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(p.stutter_cap);
            // used only to choose among the non-reference genotypes (0/1 or 1/1), never for calling
            // CALLWGS_GT_CAP: at SNV sites, a read argues at most this much (log10) against an allele
            // when choosing among the non-reference genotypes (a few reads of the other allele at a
            // homozygous site come from mismapping or contamination, not from a second allele)
            let stutter = all_indel && tract >= p.stutter_tract && cap > 0.0;
            let all_snv = sigs.iter().all(|sg| sg.iter().all(|&e| cl[e].r#ref.len() == cl[e].alt.len()));
            let cap = match (stutter, *GT_CAP > 0.0 && all_snv) {
                (true, true) => cap.min(*GT_CAP),
                (true, false) => cap,
                (false, true) => *GT_CAP,
                (false, false) => 0.0,
            };
            // CALLWGS_HP_STUTTER=1: in a long homopolymer a read shows a neighbouring run length far
            // more often than Q-scores say (HG002 chr20, true 1/1 one-base indels: reference reads
            // median 3 % at runs of 16-19, 6 % at 20-23, 17 % at 24+), so the cap follows the run
            // length: s(L) = min(0.25, 0.002 e^(0.17 L)), a read argues at most -log10 s(L) against
            let cap = match (*HP_STUTTER && all_indel && k == 1, hp_run(rf, off, &cl, &site)) {
                (true, l) if l >= 14 => {
                    let c = -(0.002 * (0.17 * l as f64).exp()).min(0.25).log10();
                    if cap > 0.0 { cap.min(c) } else { c }
                }
                _ => cap,
            };
            let la_c: Option<Vec<Vec<f64>>> = (cap > 0.0).then(|| {
                la.iter()
                    .map(|v| {
                        let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                        v.iter().map(|&x| if x > -1e8 { x.max(mx - cap) } else { x }).collect()
                    })
                    .collect()
            });
            let het = |a: usize| if sigs[a - 1].iter().any(|&e| cl[e].r#ref.len() != cl[e].alt.len()) { p.het_indel } else { p.het_snv };
            // CALLWGS_PRIOR12_SUP=N: two different alleles that each have at least N reads preferring
            // them by more than 2 log10 over every other allele and REF get the prior of a
            // homozygous allele instead of het^2 (HG003 chr20 6794936 CTT>C,CT: 21 and 4 reads,
            // the likelihoods favoured 1/2 by 3 log10 and the het^2 prior turned it into 1/1)
            let sup: Vec<u32> = (0..=k)
                .map(|a| {
                    if *PRIOR12_SUP == 0 {
                        return 0;
                    }
                    la.iter().filter(|v| (0..=k).filter(|&o| o != a).all(|o| v[a] - v[o] > 2.0)).count() as u32
                })
                .collect();
            let mut gts: Vec<(usize, usize, f64)> = vec![];
            for x in 0..=k {
                for y in x..=k {
                    let mut ll = 0.0;
                    for v in &la {
                        ll += log10_sum2(v[x], v[y]) - 2f64.log10();
                    }
                    let prior = match (x, y) {
                        (0, 0) => 0.0,
                        (0, b) => het(b).log10(),
                        (a, b) if a == b => (het(a) / 2.0).log10(),
                        (a, b) if *PRIOR12_SUP > 0 && sup[a] >= *PRIOR12_SUP && sup[b] >= *PRIOR12_SUP => (het(a).min(het(b)) / 2.0).log10(),
                        (a, b) => het(a).log10() + if *PRIOR12 > 0.0 { PRIOR12.log10() } else { het(b).log10() },
                    };
                    gts.push((x, y, ll + prior));
                }
            }
            // two different alleles: one that only reads of one strand prefer over the other allele and
            // REF, while reads of the other strand cover the site against it, is a sequencing artifact
            // (homopolymer phasing); the genotypes with it are dropped
            let first = gts.iter().cloned().max_by(|a, b| a.2.partial_cmp(&b.2).unwrap()).unwrap();
            if first.0 != 0 && first.0 != first.1 && !*STRAND2_OFF {
                for (a, b) in [(first.0, first.1), (first.1, first.0)] {
                    let (mut sf, mut sr, mut nf, mut nr) = (0u32, 0u32, 0u32, 0u32);
                    for (r, v) in rds.iter().zip(&la) {
                        let rev = r.flags & 0x10 != 0;
                        let other = v[b].max(v[0]);
                        if v[a] - other > 0.2 {
                            if rev { sr += 1 } else { sf += 1 }
                        } else if other - v[a] > 0.2 {
                            if rev { nr += 1 } else { nf += 1 }
                        }
                    }
                    let one_sided = (sf == 0 && nf >= p.strand_other_min && sr >= p.strand_support_min)
                        || (sr == 0 && nr >= p.strand_other_min && sf >= p.strand_support_min);
                    if crate::cfg::var("CALLWGS_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| site.iter().any(|&x| cl[x].pos + 1 == d)) {
                        eprintln!("strand allele {a}: support f{sf} r{sr} against f{nf} r{nr}");
                    }
                    if one_sided && -10.0 * fisher(nf, nr, sf, sr).max(1e-300).log10() > p.strand_fs_two_alleles {
                        gts.retain(|g| g.0 != a && g.1 != a);
                        break;
                    }
                }
            }
            let mx = gts.iter().map(|g| g.2).fold(f64::NEG_INFINITY, f64::max);
            let tot = mx + gts.iter().map(|g| 10f64.powf(g.2 - mx)).sum::<f64>().log10();
            let best = gts.iter().cloned().max_by(|a, b| a.2.partial_cmp(&b.2).unwrap()).unwrap();
            let (mut bx, mut by) = (best.0, best.1);
            // CALLWGS_KEEP12=1: the capped choice is meant against slipped reads turning 1/1 into 0/1;
            // when the uncapped likelihoods already favour two different alleles despite their
            // prior (het^2), the capping must not fold them back into one (HG003 chr20: 21 of 30
            // indel genotype errors were true 1/2 in repeat tracts called 1/1 or 0/1)
            let keep12 = *KEEP12 && bx != 0 && bx != by;
            if let (Some(lc), true) = (&la_c, by != 0 && !keep12) {
                let mut top = f64::NEG_INFINITY;
                for &(x, y, _) in gts.iter().filter(|g| g.1 != 0) {
                    let prior = match (x, y) {
                        (0, b) => het(b).log10(),
                        (a, b) if a == b => (het(a) / 2.0).log10(),
                        (a, b) if *PRIOR12_SUP > 0 && sup[a] >= *PRIOR12_SUP && sup[b] >= *PRIOR12_SUP => (het(a).min(het(b)) / 2.0).log10(),
                        (a, b) => het(a).log10() + if *PRIOR12 > 0.0 { PRIOR12.log10() } else { het(b).log10() },
                    };
                    let ll: f64 = lc.iter().map(|v| log10_sum2(v[x], v[y]) - 2f64.log10()).sum::<f64>() + prior;
                    if ll > top {
                        top = ll;
                        (bx, by) = (x, y);
                    }
                }
            }
            if crate::cfg::var("CALLWGS_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| site.iter().any(|&a| cl[a].pos + 1 == d)) {
                eprintln!("sigs {sigs:?} gts {gts:?} artifact {artifact:?}");
            }
            let qual = (-10.0 * (gts[0].2 - tot)).min(10000.0);
            // CALLWGS_FEATURES=1: also sites down to CALLWGS_MIN_QUAL (and sites whose best genotype
            // is 0/0 there, with their best non-reference genotype) are written, filtered
            // LowQual/RefCall, so that a learned model can rescue them
            let mut extra_filter: Option<&str> = None;
            if by == 0 {
                if !((*FEATURES || MODEL.is_some()) && qual >= *MIN_QUAL) {
                    continue;
                }
                let nr = gts.iter().filter(|g| g.1 != 0).cloned().max_by(|a, b| a.2.partial_cmp(&b.2).unwrap());
                match nr {
                    Some(g) => (bx, by) = (g.0, g.1),
                    None => continue,
                }
                extra_filter = Some("RefCall");
            }
            if qual < p.call_qual {
                if !((*FEATURES || MODEL.is_some()) && qual >= *MIN_QUAL) {
                    continue;
                }
                extra_filter.get_or_insert("LowQual");
            }
            let mut sorted: Vec<f64> = gts.iter().map(|g| g.2).collect();
            sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
            let gq = ((sorted[0] - sorted.get(1).copied().unwrap_or(f64::NEG_INFINITY)) * 10.0).round().clamp(0.0, 99.0) as u32;
            // records: one per event of the called allele; two different alleles at the site give one
            // record over their span with a common REF and two ALTs
            // CALLWGS_SPLIT_12=1: two alleles whose events sit at different positions (e.g. a deletion
            // on one haplotype and a substitution inside it on the other) are written as one record
            // per event, as GATK: an event inside the other allele's deletion gets the allele *
            let separable = |s1: &Vec<usize>, s2: &Vec<usize>| s1.iter().all(|&a| s2.iter().all(|&b| a == b || cl[a].pos != cl[b].pos));
            let records: Vec<(Allele, Option<Vec<u8>>, (u8, u8))> = if *SPLIT_12 && bx != 0 && bx != by && separable(&sigs[bx - 1], &sigs[by - 1]) {
                let (s1, s2) = (&sigs[bx - 1], &sigs[by - 1]);
                let mut ev: Vec<usize> = s1.iter().chain(s2.iter()).cloned().collect();
                ev.sort_by_key(|&e| (cl[e].pos, e));
                ev.dedup();
                let covered = |e: usize, other: &Vec<usize>| other.iter().any(|&d| d != e && cl[d].r#ref.len() > cl[d].alt.len() && cl[e].pos > cl[d].pos && cl[e].pos < cl[d].pos + cl[d].r#ref.len() as u64);
                ev.into_iter()
                    .map(|e| {
                        let (in1, in2) = (s1.contains(&e), s2.contains(&e));
                        let other = if in1 { s2 } else { s1 };
                        if in1 && in2 {
                            (cl[e].clone(), None, (1u8, 1u8))
                        } else if covered(e, other) {
                            (cl[e].clone(), Some(b"*".to_vec()), (1, 2))
                        } else {
                            (cl[e].clone(), None, (0, 1))
                        }
                    })
                    .collect()
            } else if bx != 0 && bx != by {
                let of = |sg: &Vec<usize>| sg.iter().map(|&e| &cl[e]).collect::<Vec<_>>();
                split_parts(&of(&sigs[bx - 1]), &of(&sigs[by - 1]), rf, off, *SPLIT_PARTS)
            } else {
                sigs[by - 1].iter().map(|&e| (cl[e].clone(), None, if bx == 0 { (0, 1) } else { (1, 1) })).collect()
            };
            // AD and strand: each read goes to the best of REF and the called alleles (margin 0.2 log10)
            let mut opts = vec![0usize, bx, by];
            opts.sort();
            opts.dedup();
            let (mut adr, mut ada, mut rf_, mut rr_, mut af_, mut ar_) = (0u32, 0u32, 0u32, 0u32, 0u32, 0u32);
            let own: Vec<u64> = sigs[by - 1].iter().map(|&e| cl[e].pos).collect();
            let mut group = [ReadGroup::default(), ReadGroup::default()]; // reference, alternative
            for (r, v) in rds.iter().zip(&la) {
                let mut o: Vec<(f64, usize)> = opts.iter().map(|&x| (v[x], x)).collect();
                o.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
                if o[0].0 - o[1].0 <= 0.2 {
                    continue;
                }
                let rev = r.flags & 0x10 != 0;
                group[(o[0].1 != 0) as usize].add(r, rf, off, &own);
                if o[0].1 == 0 {
                    adr += 1;
                    if rev { rr_ += 1 } else { rf_ += 1 }
                } else {
                    ada += 1;
                    if rev { ar_ += 1 } else { af_ += 1 }
                }
            }
            let indel = records.iter().any(|(a, a2, _)| a.r#ref.len() != a.alt.len() || a2.is_some());
            let fs = -10.0 * fisher(rf_, rr_, af_, ar_).max(1e-300).log10();
            let so = sor(rf_, rr_, af_, ar_);
            let qd = if ada > 0 { qual / ada as f64 } else { 0.0 };
            let mut filters = vec![];
            if qd < 2.0 {
                filters.push("QD");
            }
            if (!indel && fs > 60.0) || (indel && fs > 200.0) {
                filters.push("FS");
            }
            // SOR is reported but not used as a filter on its own: it removed real SNVs in HG001
            if let Some(x) = extra_filter {
                filters.insert(0, x);
            }
            let feat: Vec<f32> = if *FEATURES || MODEL.is_some() || GT_MODEL.is_some() {
                let lk = |f: &dyn Fn(&(usize, usize, f64)) -> bool| gts.iter().filter(|g| f(g)).map(|g| g.2).fold(f64::NEG_INFINITY, f64::max);
                let top = gts.iter().map(|g| g.2).fold(f64::NEG_INFINITY, f64::max);
                let l00 = lk(&|g| g.0 == 0 && g.1 == 0) - top;
                let lhet = lk(&|g| g.0 == 0 && g.1 != 0) - top;
                let lhom = lk(&|g| g.0 != 0 && g.0 == g.1) - top;
                let l12 = lk(&|g| g.0 != 0 && g.0 != g.1) - top;
                let nmq = rds.len().max(1) as f32;
                let mq_mean = rds.iter().map(|r| r.mapq as f32).sum::<f32>() / nmq;
                let mq_low = rds.iter().filter(|r| r.mapq < 40).count() as f32 / nmq;
                let clipped = rds.iter().filter(|r| r.cigar.first().is_some_and(|c| c.0 == Op::SoftClip && c.1 >= 20) || r.cigar.last().is_some_and(|c| c.0 == Op::SoftClip && c.1 >= 20)).count() as f32 / nmq;
                let a0 = &sigs[by - 1];
                let dlen: i64 = a0.iter().map(|&e| cl[e].alt.len() as i64 - cl[e].r#ref.len() as i64).sum();
                let (cs1, ce1) = (cl.iter().map(|a| a.pos).min().unwrap(), cl.iter().map(|a| a.pos + a.r#ref.len() as u64).max().unwrap());
                let cap = |x: f64| x.max(-100.0) as f32;
                vec![
                    qual as f32, gq as f32, if bx == 0 { 0.0 } else if bx == by { 1.0 } else { 2.0 },
                    adr as f32, ada as f32, rds.len() as f32, ada as f32 / (adr + ada).max(1) as f32, qd as f32, fs as f32, so as f32,
                    indel as u8 as f32, dlen as f32, tract as f32, hp_run(rf, off, &cl, &site) as f32,
                    mq_mean, mq_low, cl.len() as f32, haps.len() as f32,
                    cap(l00), cap(lhet), cap(lhom), cap(l12),
                    af_ as f32 / ada.max(1) as f32, clipped, (ce1 - cs1) as f32, k as f32,
                    (rds.len() as u32 - adr - ada) as f32,
                    site.iter().map(|&a| art_score[a]).fold(0.0, f64::max).min(1000.0) as f32,
                    // from model v5 on
                    group[1].mean(0), group[0].mean(0), group[1].mean(1), group[0].mean(1), group[1].mean(2), group[1].mean(3),
                    group[1].mean(4), group[1].mean(5), group[0].mean(5), depth_all as f32,
                    rds.iter().filter(|r| r.mapq < 20).count() as f32 / nmq,
                ]
            } else {
                vec![]
            };
            // the models saw the features as written to the VCF, rounded to 4 decimals
            let fx: Vec<f32> = feat.iter().map(|x| format!("{x:.4}").parse().unwrap_or(f32::NAN)).collect();
            let p_real = MODEL.as_ref().map(|m| blend(m, &LOW_MODEL, &fx));
            let p_gt = GT_MODEL.as_ref().map(|m| blend(m, &LOW_GT_MODEL, &fx));
            if let Some(p) = p_real {
                if p >= *MODEL_THR {
                    filters.clear();
                } else if extra_filter.is_some() && !*FEATURES {
                    continue;
                } else if extra_filter.is_none() {
                    filters.insert(0, "ML");
                }
            }
            let mut flip = p_gt.is_some_and(|p| fx.get(2).is_some_and(|&k| k < 1.5) && records.iter().all(|r| r.1.is_none()) && p < if bx == 0 { *GT_THR_HET } else { *GT_THR });
            // CALLWGS_FLIP_MARGIN=M: the model does not overturn a genotype that the uncapped read
            // likelihoods (with priors) favour by more than M log10 over the other one (HG003 chr20:
            // 1-base indels in homopolymers of 17-23, AD 16,8 / 9,18 / 9,14, 0/1 ahead by 13-22
            // log10, were turned into 1/1)
            // (indels only: for SNVs the model's flips against the likelihoods were right more often,
            // SNV FN+FP HG003 431->446 with M=10)
            if flip && *FLIP_MARGIN > 0.0 && by != 0 && records.iter().any(|r| r.0.r#ref.len() != r.0.alt.len()) {
                let sc = |x: usize, y: usize| gts.iter().find(|g| g.0 == x && g.1 == y).map(|g| g.2);
                if let (Some(h), Some(o)) = (sc(0, by), sc(by, by)) {
                    if (h - o).abs() > *FLIP_MARGIN {
                        flip = false;
                    }
                }
            }
            let conf = match (p_real, p_gt) {
                (Some(v), Some(g)) if *SURE > 0.0 => Some((v, if flip { 1.0 - g } else { g })),
                _ => None,
            };
            let feat = if *FEATURES { feat } else { vec![] };
            covered_called |= [bx, by].iter().any(|&a| a > 0 && sigs[a - 1].iter().any(|i| covered.borrow().contains(i)));
            for (allele, alts, gt) in records {
                let gt = if flip { if gt == (0, 1) { (1, 1) } else if gt == (1, 1) { (0, 1) } else { gt } } else { gt };
                n_calls.set(n_calls.get() + 1);
                let copies = copies_at(chrom, allele.pos);
                let conf = conf.map(|(v, g)| (v, if copies == 1 && gt == (1, 1) { 1.0 } else { g }));
                let doubt = if conf.is_none() {
                    ""
                } else if copies == 0 || copies == 1 && gt != (1, 1) {
                    "COPIES"
                } else if copies == 2 && alts.is_none() && gt == (1, 1) && *FEW_P > 0.0 && half_or_less(adr, adr + ada) > *FEW_P {
                    "FEW"
                } else if alts.is_none() && allele.r#ref.len() == allele.alt.len() {
                    if gt == (0, 1) && ada < adr && half_or_less(ada, adr + ada) < *SHARE_P { "SHARE" } else { "" }
                } else if *OTHER_LEN > 0.0 {
                    let (n, k) = other_length(rds.iter().copied(), rf, off, &allele, alts.as_ref(), gt);
                    if k >= 3 && k as f64 >= *OTHER_LEN * n as f64 { "LENGTH" } else { "" }
                } else {
                    ""
                };
                let doubt = if conf.is_none() || !doubt.is_empty() {
                    doubt
                } else if gt == (0, 1) && adr < ada && half_or_less(adr, adr + ada) < *SHARE_REF_P {
                    "SHARE"
                } else if gq < *SURE_GQ {
                    "GQ"
                } else if copies == 2 && HIGH_DEPTH.get().is_some_and(|&d| (adr + ada) as f64 > d) {
                    "DEPTH"
                } else {
                    ""
                };
                calls.push(Call {
                    chrom: chrom.to_string(),
                    allele,
                    alt2: alts,
                    qual,
                    gt,
                    gq,
                    ad: (adr, ada),
                    dp: rds.len() as u32,
                    filter: if filters.is_empty() { "PASS".into() } else { filters.join(";") },
                    fs,
                    sor: so,
                    conf,
                    doubt,
                    feat: feat.clone(),
                });
            }
        }
        if covered_called {
            calls[first_call..].iter_mut().filter(|c| c.conf.is_some() && c.doubt.is_empty()).for_each(|c| c.doubt = "OVERLAP");
        }
    }
    calls.sort_by_key(|a| (a.allele.pos, a.filter == "Strand"));
    doubt_near(&mut calls);
    doubt_misfit(&mut calls, rs, rf, off, (start, end));
    calls
}

/// CALLWGS_NEAR=N: the pieces of one replaced stretch are only right together, so a call within N
/// bases of an unsure indel is unsure as well (DOUBT=NEAR)
static NEAR: std::sync::LazyLock<u64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_NEAR").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

fn doubt_near(calls: &mut [Call]) {
    if *NEAR == 0 {
        return;
    }
    let end = |c: &Call| c.allele.pos + c.allele.r#ref.len() as u64;
    let bad: Vec<(u64, u64)> = calls.iter().filter(|c| c.filter == "PASS" && c.unsure() && (c.alt2.is_some() || c.allele.r#ref.len() != c.allele.alt.len())).map(|c| (c.allele.pos, end(c))).collect();
    for c in calls.iter_mut().filter(|c| c.filter == "PASS" && c.conf.is_some() && !c.unsure()) {
        if bad.iter().any(|b| b.0 < end(c) + *NEAR && c.allele.pos < b.1 + *NEAR) {
            c.doubt = "NEAR";
        }
    }
}

/// CALLWGS_MISFIT=P: an SNV is unsure (DOUBT=MISFIT) when at least the share P of its reads differs
/// from the reference within 50 bases of it in a way that no call explains. Such reads come from an
/// allele that was not found or from another copy of the sequence; both can make the genotype wrong
/// although the models hold it for certain (HLA genes of HG002). Not for indels: there the mark hit
/// 1.3 to 1.8 % of the real ones and 1 of 24 false ones.
static MISFIT: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_MISFIT").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

fn doubt_misfit(calls: &mut [Call], rs: &[Read], rf: &[u8], off: u64, window: (u64, u64)) {
    if *MISFIT <= 0.0 {
        return;
    }
    // what the calls explain; an indel in a repeat may be aligned anywhere in it
    let mut known: Vec<(u64, u64)> = vec![];
    let mut spans: Vec<(u64, u64)> = calls
        .iter()
        .filter(|c| c.filter == "PASS")
        .map(|c| {
            let n = c.allele.r#ref.len();
            let tract = if is_snv(c) { 0 } else { tract_len(rf, (c.allele.pos - off) as usize, n) };
            (c.allele.pos, c.allele.pos + (n + tract) as u64 + 1)
        })
        .collect();
    spans.sort();
    for (a, b) in spans {
        match known.last_mut() {
            Some(l) if a <= l.1 => l.1 = l.1.max(b),
            _ => known.push((a, b)),
        }
    }
    for c in calls.iter_mut().filter(|c| c.filter == "PASS" && c.conf.is_some() && !c.unsure() && is_snv(c)) {
        let (p, a, b) = (c.allele.pos, c.allele.pos.saturating_sub(50).max(window.0), (c.allele.pos + 50).min(window.1));
        let (mut n, mut k) = (0u32, 0u32);
        for r in near(rs, p, p + 1).iter().filter(|r| r.start <= p && r.end > p) {
            n += 1;
            k += misfits(r, rf, off, &known, a, b) as u32;
        }
        if k as f64 >= *MISFIT * n as f64 {
            c.doubt = "MISFIT";
        }
    }
}

fn is_snv(c: &Call) -> bool {
    c.allele.r#ref.len() == 1 && c.allele.alt.len() == 1 && c.alt2.as_ref().is_none_or(|a| a.len() == 1)
}

/// does the read differ from the reference in a..b outside of `known`: a base of quality 20 or more,
/// an indel, or 5 or more clipped bases?
fn misfits(r: &Read, rf: &[u8], off: u64, known: &[(u64, u64)], a: u64, b: u64) -> bool {
    let new = |x: u64| {
        let i = known.partition_point(|k| k.1 <= x);
        x >= a && x < b && known.get(i).is_none_or(|k| k.0 > x)
    };
    let (mut q, mut x) = (0usize, r.start);
    for &(op, len) in &r.cigar {
        let l = len as usize;
        match op {
            Op::Match => {
                for y in a.max(x)..b.min(x + len as u64) {
                    let i = q + (y - x) as usize;
                    let Some(&g) = rf.get((y - off) as usize) else { break };
                    if r.qual[i] >= 20 && !r.seq[i].eq_ignore_ascii_case(&g) && r.seq[i] != b'N' && new(y) {
                        return true;
                    }
                }
                q += l;
                x += len as u64;
            }
            Op::Ins => {
                if new(x.saturating_sub(1)) && new(x) {
                    return true;
                }
                q += l;
            }
            Op::SoftClip => {
                if l >= 5 && new(x) {
                    return true;
                }
                q += l;
            }
            Op::Del | Op::Skip => {
                if new(x) {
                    return true;
                }
                x += len as u64;
            }
            _ => {}
        }
    }
    false
}

pub fn write_vcf_header(f: &mut dyn std::io::Write, sample: &str, contigs: &[(String, u64)], command: &str) -> io::Result<()> {
    writeln!(f, "##fileformat=VCFv4.2")?;
    writeln!(f, "##source=call-wgs {}", env!("CARGO_PKG_VERSION"))?;
    writeln!(f, "##call-wgsCommand={command}")?;
    for (c, l) in contigs {
        writeln!(f, "##contig=<ID={c},length={l}>")?;
    }
    writeln!(f, "##FILTER=<ID=QD,Description=\"QUAL / alt reads < 2\">")?;
    writeln!(f, "##FILTER=<ID=FS,Description=\"FS > 60 (SNV) or > 200 (indel)\">")?;
    if *STRAND_KEEP {
        writeln!(f, "##FILTER=<ID=Strand,Description=\"only reads of one strand show the variant, many of the other do not; not genotyped (GT 0/1, GQ 0, QUAL 0)\">")?;
    }
    if *FEATURES {
        writeln!(f, "##FILTER=<ID=LowQual,Description=\"QUAL below the call threshold (CALLWGS_FEATURES)\">")?;
        writeln!(f, "##FILTER=<ID=RefCall,Description=\"best genotype 0/0, best non-reference genotype shown (CALLWGS_FEATURES)\">")?;
        writeln!(f, "##INFO=<ID=FT,Number=.,Type=Float,Description=\"features for a learned call model\">")?;
    }
    if MODEL.is_some() {
        writeln!(f, "##FILTER=<ID=ML,Description=\"rejected by the learned call model (CALLWGS_MODEL)\">")?;
    }
    writeln!(f, "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled Fisher exact test for strand bias\">")?;
    writeln!(f, "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Strand odds ratio (GATK)\">")?;
    if *SURE > 0.0 && MODEL.is_some() && GT_MODEL.is_some() {
        writeln!(f, "##INFO=<ID=PV,Number=1,Type=Float,Description=\"Probability of the learned model that the variant is real\">")?;
        writeln!(f, "##INFO=<ID=PG,Number=1,Type=Float,Description=\"Probability of the learned model that the genotype is right, given a real variant\">")?;
        writeln!(f, "##INFO=<ID=UNSURE,Number=0,Type=Flag,Description=\"PV or PG below {} (CALLWGS_SURE), or DOUBT\">", *SURE)?;
        writeln!(f, "##INFO=<ID=DOUBT,Number=1,Type=String,Description=\"SHARE: fewer reads carry one of the alleles than fits a heterozygous genotype; FEW: too few reads to rule out a second allele; LENGTH: many reads show another length than the genotype; NEAR: next to an unsure indel; OVERLAP: an SNV under a possible deletion was called there; GQ: the reads alone give a genotype quality below 20; DEPTH: far more reads than elsewhere, as from two copies of a sequence; MISFIT: many reads show differences nearby that no call explains; COPIES: two alleles where the sample has one copy, or a call where it has none\">")?;
    }
    writeln!(f, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(f, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads supporting REF and ALT (pair-HMM likelihood ratio > 0.2 log10)\">")?;
    writeln!(f, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Reads overlapping the variant\">")?;
    writeln!(f, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">")?;
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")?;
    Ok(())
}

pub fn write_vcf_records(f: &mut dyn std::io::Write, calls: &[Call]) -> io::Result<()> {
    for c in calls {
        let alt = match &c.alt2 {
            Some(a2) => format!("{},{}", String::from_utf8_lossy(&c.allele.alt), String::from_utf8_lossy(a2)),
            None => String::from_utf8_lossy(&c.allele.alt).into_owned(),
        };
        let ad = match &c.alt2 {
            Some(_) => format!("{},{},{}", c.ad.0, c.ad.1, 0),
            None => format!("{},{}", c.ad.0, c.ad.1),
        };
        writeln!(
            f,
            "{}\t{}\t.\t{}\t{}\t{:.2}\t{}\tFS={:.3};SOR={:.3}{}{}\tGT:AD:DP:GQ\t{}/{}:{}:{}:{}",
            c.chrom, c.allele.pos + 1, String::from_utf8_lossy(&c.allele.r#ref), alt, c.qual, c.filter, c.fs, c.sor,
            // rounded down, so that a probability below the limit never reads as the limit
            c.conf.map_or(String::new(), |(v, g)| format!(";PV={:.4};PG={:.4}{}", (v * 1e4).floor() / 1e4, (g * 1e4).floor() / 1e4, if c.unsure() { ";UNSURE" } else { "" }.to_string() + &if c.doubt.is_empty() { String::new() } else { format!(";DOUBT={}", c.doubt) })),
            if c.feat.is_empty() { String::new() } else { format!(";FT={}", c.feat.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(",")) },
            c.gt.0, c.gt.1, ad, c.dp, c.gq
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod stutter_tests {
    #[test]
    fn copies_by_place() {
        let d = crate::reads::Depth { auto: Some(37.0), spread: 0.0, x: Some(18.3), y: Some(15.3) };
        assert_eq!(super::copies_at("chrX", 50_000_000), 2);
        // the only test that sets the copies: the value stays for the process
        super::COPIES.set((Some(1), Some(1), "GRCh38")).unwrap();
        assert_eq!(super::set_copies(d, "GRCh38"), (Some(1), Some(1)));
        let at = [("chrX", 50_000_000), ("chrX", 1_000_000), ("Y", 10_000_000), ("chrM", 100), ("chr1", 100)];
        assert_eq!(at.map(|(c, p)| super::copies_at(c, p)), [1, 2, 1, 1, 2]);
    }

    #[test]
    fn reads_against_the_genotype() {
        assert!(super::half_or_less(9, 45) < 0.001 && super::half_or_less(18, 40) > 0.2 && super::half_or_less(600, 1200) > 0.4);
        // (CA)10 after the anchor at 9; reads of 60 bases with +2, +4 and no change
        let rf = [b"GATTACAGTT".to_vec(), b"CA".repeat(10), b"GTTGCATTGACCTTGAGGTTACGGA".to_vec()].concat();
        let read = |ins: u32| crate::reads::Read {
            name: vec![], flags: 0, tid: 0, start: 0, end: rf.len() as u64, mapq: 60,
            cigar: if ins == 0 { vec![(crate::reads::Op::Match, rf.len() as u32)] } else { vec![(crate::reads::Op::Match, 10), (crate::reads::Op::Ins, ins), (crate::reads::Op::Match, rf.len() as u32 - 10)] },
            mate_tid: -1, mate_start: -1, tlen: 0, seq: vec![], qual: vec![],
        };
        let reads: Vec<_> = [2, 2, 2, 2, 4, 4, 4, 0].map(read).into();
        let a = super::Allele { pos: 9, r#ref: b"T".to_vec(), alt: b"TCA".to_vec() };
        assert_eq!(super::other_length(reads.iter(), &rf, 0, &a, None, (1, 1)), (8, 3));
        assert_eq!(super::other_length(reads.iter(), &rf, 0, &a, Some(&b"TCACA".to_vec()), (1, 2)), (8, 1));
    }

    #[test]
    fn weight_of_the_models_for_low_depth() {
        assert_eq!([15.0, 27.0, 32.0, 37.0, 60.0].map(super::low_weight), [1.0, 1.0, 0.5, 0.0, 0.0]);
    }

    use super::tract_len;

    #[test]
    fn tract_length_of_homopolymers_and_short_repeats() {
        // 0-based offsets: "GC" + 19 T + "GAG"
        let rf = b"GCTTTTTTTTTTTTTTTTTTTGAG";
        assert_eq!(tract_len(rf, 1, 3), 19);
        // dinucleotide repeat CA x 6
        let rf = b"GTCACACACACACAGT";
        assert_eq!(tract_len(rf, 1, 3), 12);
        // no repeat: the longest stretch is a 2-base run
        assert_eq!(tract_len(b"ACGTACGGTA", 5, 1), 2);
    }

    #[test]
    fn homopolymer_run_of_an_indel() {
        use super::{Allele, hp_run};
        // "GC" + 19 T + "GAG", contig offset 100: deleting one T after the C anchor at 101
        let rf = b"GCTTTTTTTTTTTTTTTTTTTGAG";
        let del = Allele { pos: 101, r#ref: b"CT".to_vec(), alt: b"C".to_vec() };
        let ins = Allele { pos: 101, r#ref: b"C".to_vec(), alt: b"CTT".to_vec() };
        let other = Allele { pos: 101, r#ref: b"C".to_vec(), alt: b"CA".to_vec() };
        let snv = Allele { pos: 101, r#ref: b"C".to_vec(), alt: b"A".to_vec() };
        let cl = vec![del, ins, other, snv];
        assert_eq!(hp_run(rf, 100, &cl, &[0]), 19);
        assert_eq!(hp_run(rf, 100, &cl, &[1]), 19);
        // an inserted A next to the T run lengthens no run of A here (the run is the A itself)
        assert_eq!(hp_run(rf, 100, &cl, &[2]), 0);
        assert_eq!(hp_run(rf, 100, &cl, &[3]), 0);
    }

    #[test]
    fn stretch_that_repeats_an_indel() {
        use super::{Allele, dup_tract};
        // anchor G, then two copies of ACGTTGCA, then CC; inserting ACGTTGCA after the anchor
        let rf = b"TTGACGTTGCAACGTTGCACCTT";
        let ins = Allele { pos: 2, r#ref: b"G".to_vec(), alt: b"GACGTTGCA".to_vec() };
        assert_eq!(dup_tract(rf, 0, &ins), 16);
        // deleting the first copy: the same stretch
        let del = Allele { pos: 2, r#ref: b"GACGTTGCA".to_vec(), alt: b"G".to_vec() };
        assert_eq!(dup_tract(rf, 0, &del), 16);
        let snv = Allele { pos: 2, r#ref: b"G".to_vec(), alt: b"T".to_vec() };
        assert_eq!(dup_tract(rf, 0, &snv), 0);
    }

    #[test]
    fn banded_hmm_equals_full_hmm_when_the_band_covers_everything() {
        use super::{HapMask, ReadRows, hmm_f64, hmm_banded_f32};
        let hap = b"ACGTTGCATTTTTTTTGACCAGTAGGCTAGCTAACGTAGCTAGCTTTGACG";
        let read = b"TTGCATTTTTTTGACCAGTAGGCTAGCTAACG"; // one T fewer than the haplotype
        let q = vec![30u8; read.len()];
        let gq = vec![45.0f64; read.len() + 1];
        let rr = ReadRows::new(read, &q, &gq);
        let h = HapMask::new(hap);
        let full = hmm_f64(&rr, &h);
        let wide = hmm_banded_f32(&rr, &h, 3, hap.len() + read.len());
        assert!((full - wide).abs() < 1e-3, "{full} {wide}");
        // a band of 8 around the read's true start (offset 3) keeps the dominant path
        // eight lanes (here three haplotypes of different length) give the single-lane numbers
        let h2 = HapMask::new(&hap[..40]);
        let h3 = HapMask::new(&hap[2..]);
        let many = super::pair_hmm_banded_many(&rr, &[HapMask::new(hap), h2, h3], 3, 8);
        let one: Vec<f64> = [HapMask::new(hap), HapMask::new(&hap[..40]), HapMask::new(&hap[2..])].iter().map(|x| super::pair_hmm_banded(&rr, x, 3, 8)).collect();
        assert_eq!(many, one);
        let narrow = hmm_banded_f32(&rr, &h, 3, 8);
        assert!((full - narrow).abs() < 0.05, "{full} {narrow}");
    }
}

/// Time and counts per step (CALLWGS_PROFILE=1): 0 candidates, 1 assembly, 2 pair-HMM, 3 haplotypes.
pub mod prof {
    use std::sync::atomic::{AtomicU64, Ordering};
    static NS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];
    static N: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];
    /// time until the end of the scope, booked to a slot
    pub struct Timer(pub usize, pub std::time::Instant);
    impl Drop for Timer {
        fn drop(&mut self) {
            add(self.0, self.1.elapsed(), 1);
        }
    }
    /// time of one cluster, booked as with or without a call (slots 8 and 9)
    pub struct ClusterGuard<'a> {
        t: std::time::Instant,
        n0: usize,
        n: &'a std::cell::Cell<usize>,
    }
    impl<'a> ClusterGuard<'a> {
        pub fn new(n: &'a std::cell::Cell<usize>) -> Self {
            ClusterGuard { t: std::time::Instant::now(), n0: n.get(), n }
        }
    }
    impl Drop for ClusterGuard<'_> {
        fn drop(&mut self) {
            add(if self.n.get() > self.n0 { 9 } else { 8 }, self.t.elapsed(), 1);
        }
    }
    pub fn add(i: usize, d: std::time::Duration, n: u64) {
        NS[i].fetch_add(d.as_nanos() as u64, Ordering::Relaxed);
        N[i].fetch_add(n, Ordering::Relaxed);
    }
    pub fn report() {
        if std::env::var_os("CALLWGS_PROFILE").is_some() {
            for (i, name) in ["candidates", "assembly", "pair-HMM (cells)", "pair-HMM reads", "fetch (reads)", "prepare", "cluster total", "fast-path reads", "clusters without call", "clusters with call", "haplotype events (SW)", "genotyping"].iter().enumerate() {
                eprintln!("profile {name}: {:.1} s, n {}", NS[i].load(Ordering::Relaxed) as f64 / 1e9, N[i].load(Ordering::Relaxed));
            }
        }
    }
}

/// micro benchmark of the pair-HMM (call-wgs bench-hmm): cells per second
pub fn bench_hmm() {
    let mut x = 12345u64;
    let mut rnd = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let hap: Vec<u8> = (0..350).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
    let mut read: Vec<u8> = hap[100..250].to_vec();
    read[70] = b'A';
    let qual = vec![30u8; read.len()];
    let gq = gap_open_quals(&read);
    let rr = ReadRows::new(&read, &qual, &gq);
    let hm = HapMask::new(&hap);
    for (name, f) in [("f32", hmm_f32 as fn(&ReadRows, &HapMask) -> f64), ("f64", hmm_f64)] {
        let t = std::time::Instant::now();
        let mut s = 0.0;
        for _ in 0..2000 {
            s += f(&rr, &hm);
        }
        let dt = t.elapsed().as_secs_f64();
        eprintln!("{name}: {:.0} Mcells/s (sum {s:.3})", 2000.0 * 150.0 * 350.0 / dt / 1e6);
    }
    let t = std::time::Instant::now();
    let mut s = 0.0;
    for _ in 0..2000 {
        s += pair_hmm(&rr, &hm);
    }
    eprintln!("dispatch: {:.0} Mcells/s (sum {s:.3})", 2000.0 * 150.0 * 350.0 / t.elapsed().as_secs_f64() / 1e6);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_that_no_call_explains() {
        let rf = b"ACGTACGTACGTACGTACGT";
        let r = |seq: &[u8], cigar: Vec<(Op, u32)>| Read { name: vec![], flags: 0, tid: 0, start: 100, end: 120, mapq: 60, cigar, mate_tid: 0, mate_start: 0, tlen: 0, seq: seq.to_vec(), qual: vec![30; seq.len()] };
        let snv = r(b"ACGTACGAACGTACGTACGT", vec![(Op::Match, 20)]);
        assert!(misfits(&snv, rf, 100, &[], 100, 120));
        assert!(!misfits(&snv, rf, 100, &[(107, 108)], 100, 120));
        assert!(!misfits(&snv, rf, 100, &[], 108, 120));
        let mut low = snv.clone();
        low.qual[7] = 11;
        assert!(!misfits(&low, rf, 100, &[], 100, 120));
        let del = r(b"ACGTACGTGTACGTACGT", vec![(Op::Match, 8), (Op::Del, 2), (Op::Match, 10)]);
        assert!(misfits(&del, rf, 100, &[], 100, 120));
        assert!(!misfits(&del, rf, 100, &[(107, 111)], 100, 120));
        let clip = r(b"ACGTACGTTTTTT", vec![(Op::Match, 8), (Op::SoftClip, 5)]);
        assert!(misfits(&clip, rf, 100, &[], 100, 120));
        assert!(!misfits(&r(&rf[..], vec![(Op::Match, 20)]), rf, 100, &[], 100, 120));
    }

    #[test]
    fn one_haplotype_per_sequence() {
        // TCACAG to TCCAAG: two SNVs, or a deletion and an insertion
        let a = |pos: u64, r: &str, alt: &str| Allele { pos, r#ref: r.into(), alt: alt.into() };
        let cl = [a(1, "CA", "C"), a(4, "A", "AA"), a(2, "A", "C"), a(3, "C", "A")];
        let rf = b"TCACAG";
        let same = vec![vec![], vec![0, 1], vec![2, 3], vec![2]];
        let seq = |h: &Vec<usize>| haplotype(rf, 0, 0, 6, &h.iter().map(|&i| &cl[i]).collect::<Vec<_>>());
        let (mut haps, mut seqs) = (same.clone(), same.iter().map(seq).collect::<Vec<_>>());
        assert_eq!(seqs[1], seqs[2]);
        one_per_sequence(&mut haps, &mut seqs, &cl);
        assert_eq!(haps, vec![vec![], vec![2, 3], vec![2]]);
        assert_eq!(seqs, haps.iter().map(seq).collect::<Vec<_>>());
    }

    #[test]
    fn events_apart_get_a_record_each() {
        let rf = b"GGCAAAACCTGACTTAGG";
        let a = |pos: u64, r: &str, alt: &str| Allele { pos: 100 + pos, r#ref: r.into(), alt: alt.into() };
        let (one, two, both, snv) = (a(2, "C", "CA"), a(2, "C", "CAA"), a(13, "TTA", "T"), a(9, "T", "G"));
        // insertions of different length at one place, the SNV on one allele, the deletion on both
        let (s1, s2) = ([&one, &snv, &both], [&two, &both]);
        let v = split_parts(&s1, &s2, rf, 100, true);
        assert_eq!(v, vec![(one.clone(), Some(b"CAA".to_vec()), (1, 2)), (snv.clone(), None, (0, 1)), (both.clone(), None, (1, 1))]);
        // as before: one record over everything
        let v = split_parts(&s1, &s2, rf, 100, false);
        assert_eq!(v, vec![(a(2, "CAAAACCTGACTTA", "CAAAAACCGGACT"), Some(b"CAAAAAACCTGACT".to_vec()), (1, 2))]);
        // events that overlap stay together
        let long = a(8, "CTGA", "C");
        let v = split_parts(&[&one, &long], &[&two, &snv], rf, 100, true);
        assert_eq!(v, vec![(one, Some(b"CAA".to_vec()), (1, 2)), (a(8, "CTGA", "C"), Some(b"CGGA".to_vec()), (1, 2))]);
    }
}
