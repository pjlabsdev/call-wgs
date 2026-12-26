//! `call-wgs sv`: deletions, insertions, tandem duplications and inversions from 50 bases up, from
//! short paired reads.
//!
//! Reads that end in a soft clip at the same place, or carry a long gap, mark a breakpoint. From
//! there the reads are extended base by base into a contig (greedy overlap extension, each base
//! voted by the reads that agree with the contig so far) until it meets the reference again. Where
//! it does, and in which direction, gives the kind of the variant and its exact sequence. Every read
//! around it is then placed without gaps on the reference haplotype and on the haplotype with the
//! variant; the fragments that fit one clearly better give the genotype.
use crate::fasta::Fasta;
use crate::reads::{Op, Read, Reader};
use std::collections::HashMap;
use std::io;

/// smallest variant written; the small-variant caller covers what is below
pub const MIN_LEN: usize = 50;
const MIN_CLIP: u32 = 10;
/// contigs are extended at most this far beyond the breakpoint
const MAX_EXT: usize = 1500;
const K: usize = 21;
/// reference searched for the far end of a contig, on both sides of the breakpoint
const NEAR: usize = 20_000;
/// matching bases beyond the far breakpoint at which a contig is complete
const FAR: usize = 80;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Del,
    Ins,
    Dup,
    Inv,
}

#[derive(Clone, Debug)]
pub struct Sv {
    pub chrom: String,
    /// 0-based first base after the anchor base, and end of the reference part concerned
    pub start: u64,
    pub end: u64,
    pub kind: Kind,
    pub len: usize,
    /// sequence between the two breakpoints that is not in the reference at this place
    pub ins: Vec<u8>,
    pub gt: (u8, u8),
    pub gq: u32,
    pub qual: f64,
    pub alt: u32,
    pub refc: u32,
    pub feat: Vec<f32>,
    pub filter: &'static str,
    /// probability that the variant is real (learned)
    pub prob: f32,
    /// probability that the written genotype is right; none for events no model learned
    pub gt_prob: Option<f32>,
    /// both ends of an insertion are known, its middle and length are not: bases of `ins` before the
    /// gap; 0: complete
    pub open: usize,
}

pub fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => *x,
        })
        .collect()
}

fn kmer(s: &[u8]) -> Option<u64> {
    let mut k = 0u64;
    for b in s {
        k = k << 2
            | match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
    }
    Some(k)
}

/// k-mer index over one or more sequences: chained hash table in three flat arrays, because one is
/// built per breakpoint and an allocation per k-mer took most of the time
struct Index {
    head: Vec<u32>,
    /// k-mer, sequence, position, next entry with the same hash
    entry: Vec<(u64, u32, u32, u32)>,
    shift: u32,
}

impl Index {
    fn new<'a>(seqs: impl Iterator<Item = &'a [u8]>, total: usize) -> Index {
        let bits = (total.max(256) as u64).next_power_of_two().trailing_zeros();
        let mut ix = Index { head: vec![u32::MAX; 1 << bits], entry: Vec::with_capacity(total), shift: 64 - bits };
        for (n, s) in seqs.enumerate() {
            let (mut k, mut good) = (0u64, 0usize);
            for (i, b) in s.iter().enumerate() {
                let c = match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => {
                        good = 0;
                        continue;
                    }
                };
                k = (k << 2 | c) & ((1 << (2 * K)) - 1);
                good += 1;
                if good >= K {
                    let h = ix.slot(k);
                    ix.entry.push((k, n as u32, (i + 1 - K) as u32, ix.head[h]));
                    ix.head[h] = ix.entry.len() as u32 - 1;
                }
            }
        }
        ix
    }
    fn slot(&self, k: u64) -> usize {
        (k.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> self.shift) as usize
    }
    /// sequence and position of every occurrence
    fn get(&self, k: u64) -> impl Iterator<Item = (u32, u32)> + '_ {
        let mut at = self.head[self.slot(k)];
        std::iter::from_fn(move || {
            while at != u32::MAX {
                let e = &self.entry[at as usize];
                at = e.3;
                if e.0 == k {
                    return Some((e.1, e.2));
                }
            }
            None
        })
    }
}

fn kmers(s: &[u8]) -> Index {
    Index::new(std::iter::once(s), s.len())
}

/// multiplicative hash of a k-mer
#[derive(Default, Clone, Copy)]
pub struct Fx;
pub struct FxH(u64);
impl std::hash::BuildHasher for Fx {
    type Hasher = FxH;
    fn build_hasher(&self) -> FxH {
        FxH(0)
    }
}
impl std::hash::Hasher for FxH {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, b: &[u8]) {
        for x in b {
            self.write_u64(*x as u64);
        }
    }
    fn write_u64(&mut self, x: u64) {
        let h = (self.0.rotate_left(5) ^ x).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h ^ (h >> 29);
    }
}

/// insert size of the library: median and spread (1.4826 * MAD), from proper pairs
#[derive(Clone, Copy, Debug)]
pub struct Library {
    pub median: f64,
    pub sd: f64,
}

pub fn library(reads: &[Read]) -> Option<Library> {
    let mut v: Vec<i64> = reads.iter().filter(|r| r.flags & 0xF0E == 0x2 && r.tlen > 0 && r.tlen < 5000 && r.mapq >= 30).map(|r| r.tlen).collect();
    if v.len() < 200 {
        return None;
    }
    v.sort_unstable();
    let med = v[v.len() / 2];
    let mut d: Vec<i64> = v.iter().map(|x| (x - med).abs()).collect();
    d.sort_unstable();
    Some(Library { median: med as f64, sd: (d[d.len() / 2] as f64 * 1.4826).max(10.0) })
}

/// a read of the pool in the orientation of the reference strand
struct Seq<'a> {
    bases: std::borrow::Cow<'a, [u8]>,
    qual: std::borrow::Cow<'a, [u8]>,
}

/// a place where reads stop to agree with the reference
#[derive(Clone, Debug)]
struct Hot {
    pos: u64,
    /// true: the reads agree left of `pos` and are clipped to the right
    right: bool,
    n: u32,
    /// gaps of 20 bases or more in the alignments here
    gaps: u32,
}

fn hotspots(reads: &[Read], s: u64, e: u64) -> Vec<Hot> {
    // position, side, from a gap
    let mut ev: Vec<(bool, u64, bool)> = vec![];
    for r in reads {
        if r.flags & 0xF04 != 0 || r.cigar.is_empty() || r.qual.is_empty() {
            continue;
        }
        let n = r.seq.len();
        let good = |a: usize, b: usize| r.qual[a..b].iter().map(|q| *q as u32).sum::<u32>() >= 15 * (b - a) as u32;
        if let (Op::SoftClip, l) = r.cigar[0] {
            if l >= MIN_CLIP && good(0, l as usize) {
                ev.push((false, r.start, false));
            }
        }
        if let (Op::SoftClip, l) = r.cigar[r.cigar.len() - 1] {
            if l >= MIN_CLIP && r.cigar.len() > 1 && good(n - l as usize, n) {
                ev.push((true, r.end, false));
            }
        }
        let mut p = r.start;
        for (op, l) in &r.cigar {
            match op {
                Op::Match | Op::Skip => p += *l as u64,
                Op::Del => {
                    if *l >= 20 {
                        ev.push((true, p, true));
                        ev.push((false, p + *l as u64, true));
                    }
                    p += *l as u64;
                }
                Op::Ins if *l >= 20 => {
                    ev.push((true, p, true));
                    ev.push((false, p, true));
                }
                _ => {}
            }
        }
    }
    ev.sort_unstable();
    let mut out: Vec<Hot> = vec![];
    let mut i = 0;
    while i < ev.len() {
        // evidence of one side within 5 bases of each other; its most frequent position
        let mut j = i + 1;
        while j < ev.len() && ev[j].0 == ev[i].0 && ev[j].1 - ev[j - 1].1 <= 5 && ev[j].1 - ev[i].1 <= 30 {
            j += 1;
        }
        let (mut best, mut bn) = (ev[i].1, 0);
        let mut a = i;
        while a < j {
            let mut b = a;
            while b < j && ev[b].1 == ev[a].1 {
                b += 1;
            }
            if b - a > bn {
                (best, bn) = (ev[a].1, b - a);
            }
            a = b;
        }
        if j - i >= 2 && best >= s && best < e {
            out.push(Hot { pos: best, right: ev[i].0, n: (j - i) as u32, gaps: ev[i..j].iter().filter(|x| x.2).count() as u32 });
        }
        i = j;
    }
    out
}

/// Extends `seed` to the right. The reads that carry the last bases of the contig vote for the
/// next one, each with the length over which it agrees; a read that disagrees twice drops out.
/// Returns the contig and the number of reads behind each added base.
fn extend(seed: &[u8], pool: &[Seq], index: &Index, max: usize, stop: &mut dyn FnMut(&[u8]) -> bool) -> (Vec<u8>, Vec<u16>) {
    let mut c = seed.to_vec();
    let mut depth = vec![];
    // read, position of its next base, bases agreeing so far, mismatches
    let mut act: Vec<(u32, u32, u32, u32)> = vec![];
    // read and diagonal already looked at
    let mut seen: std::collections::HashSet<u64, Fx> = Default::default();
    while depth.len() < max {
        if c.len() >= K {
            if let Some(k) = kmer(&c[c.len() - K..]) {
                for (r, p) in index.get(k) {
                    let next = p + K as u32;
                    if !seen.insert((r as u64) << 32 | next.wrapping_sub(c.len() as u32) as u64) {
                        continue;
                    }
                    // agreement backwards from the k-mer
                    let rd = &pool[r as usize];
                    let back = (p as usize).min(c.len() - K);
                    let mut mm = 0;
                    for x in 1..=back {
                        let (a, b) = (rd.bases[p as usize - x], c[c.len() - K - x]);
                        if a != b && rd.qual[p as usize - x] >= 15 {
                            mm += 1;
                        }
                    }
                    if mm as usize * 40 <= back + 40 {
                        act.push((r, next, (K + back) as u32, mm));
                    }
                }
            }
        }
        let mut w = [0f32; 4];
        let mut n = [0u16; 4];
        act.retain(|a| (a.1 as usize) < pool[a.0 as usize].bases.len());
        // the reads with the longest agreement decide: a shorter overlap inside a repeat may come
        // from another copy
        let longest = act.iter().map(|a| a.2).max().unwrap_or(0);
        for a in &act {
            let rd = &pool[a.0 as usize];
            let (b, q) = (rd.bases[a.1 as usize], rd.qual[a.1 as usize]);
            let Some(i) = b"ACGT".iter().position(|x| *x == b) else { continue };
            if q >= 10 {
                n[i] += 1;
                let rel = a.2 as f32 / longest as f32;
                w[i] += rel * rel * q.min(40) as f32;
            }
        }
        let b = (0..4).max_by(|x, y| w[*x].total_cmp(&w[*y])).unwrap();
        if n[b] < 2 {
            break;
        }
        let base = b"ACGT"[b];
        c.push(base);
        depth.push(n[b]);
        act.retain_mut(|a| {
            let rd = &pool[a.0 as usize];
            if rd.bases[a.1 as usize] != base && rd.qual[a.1 as usize] >= 15 {
                a.3 += 1;
            }
            a.1 += 1;
            a.2 += 1;
            a.3 <= 1 + a.2 / 60
        });
        if stop(&c) {
            break;
        }
    }
    (c, depth)
}

/// lowest penalty (sum of the base qualities at mismatches, capped at 30 each) of a read placed
/// without gaps on `hap`, over the diagonals its k-mers name; None if nothing fits
fn place(rd: &Seq, hap: &[u8], idx: &Index) -> Option<(u32, i64)> {
    let n = rd.bases.len();
    let mut tried: Vec<i64> = vec![];
    let mut best: Option<(u32, i64)> = None;
    let mut i = 0;
    while i + K <= n {
        if let Some(k) = kmer(&rd.bases[i..i + K]) {
            for (_, p) in idx.get(k) {
                let d = p as i64 - i as i64;
                if tried.contains(&d) || tried.len() > 60 {
                    continue;
                }
                tried.push(d);
                let lim = best.map_or(u32::MAX, |b| b.0);
                let mut pen = 0u32;
                for x in 0..n {
                    let h = d + x as i64;
                    // bases beyond the haplotype count as half a mismatch
                    if h < 0 || h >= hap.len() as i64 {
                        pen += 8;
                    } else if hap[h as usize] != rd.bases[x] {
                        pen += rd.qual[x].min(30) as u32;
                    }
                    if pen >= lim {
                        break;
                    }
                }
                if pen < lim {
                    best = Some((pen, d));
                }
            }
        }
        i += 7;
    }
    best
}

/// what a contig says: reference up to `a`, then `ins`, then the reference from `b` on
#[derive(Clone, Debug)]
struct Join {
    a: u64,
    b: u64,
    ins: Vec<u8>,
    /// bases that fit both sides of the join
    hom: usize,
    /// matched bases at the far side, lowest number of reads on the contig
    far: usize,
    depth: u16,
}

/// Looks for the end of the contig in `rf`; the first `at` bases of the contig are the reference
/// before the breakpoint. Of several places the one nearest to `a` counts, without `a` there must
/// be one only. `b` of the result is the position in `rf` where the far side starts.
fn far_end(c: &[u8], at: usize, a: Option<u64>, rf: &[u8], idx: &Index) -> Option<Join> {
    // the last 32 bases must match without a mismatch, at one place; of several the nearest to `a`
    const M: usize = 32;
    if c.len() < at + M {
        return None;
    }
    let t = &c[c.len() - M..];
    let v = idx.get(kmer(&t[..K])?);
    let n = rf.len();
    let mut best: Option<(u64, usize)> = None;
    for (_, p) in v {
        let p = p as usize;
        if p + M > n || rf[p..p + M] != *t {
            continue;
        }
        // matched end in reference coordinates (exclusive), of the strand searched
        let end = p + M;
        let d = match a {
            Some(a) => (end as u64).abs_diff(a),
            None if best.is_some() => return None,
            None => 0,
        };
        if best.is_none_or(|b| d < b.0) {
            best = Some((d, end));
        }
    }
    let (_, end) = best?;
    // walk back along the reference as far as the contig agrees, one mismatch in 20 allowed
    // beyond a mismatch 8 matches are needed: two or three come by chance
    let (mut i, mut p) = (c.len(), end);
    let (mut far, mut mm, mut last, mut run) = (0usize, 0usize, 0usize, 8usize);
    while i > 0 && p > 0 {
        i -= 1;
        p -= 1;
        if c[i] == rf[p] {
            far += 1;
            run += 1;
            if far.is_multiple_of(20) {
                mm = mm.saturating_sub(1);
            }
            if run >= 8 {
                last = c.len() - i;
            }
        } else {
            mm += 1;
            run = 0;
            if mm > 1 {
                break;
            }
        }
    }
    // `last` bases of the contig lie on the far side
    let start_c = c.len() - last;
    let start_r = end - last;
    let hom = at.saturating_sub(start_c);
    // the shared bases stay on the left side
    let (cs, rs) = (start_c + hom, start_r + hom);
    Some(Join { a: a.unwrap_or(0), b: rs as u64, ins: c[at..cs.max(at)].to_vec(), hom, far: last - hom, depth: 0 })
}

/// CALLWGS_SV_BOTH=0: an insertion counts only when one contig reaches from side to side. HG002 chr20
/// and chr21, insertions of 600 bases or more outside repeats: 3 of 39 found, with both sides 28
static BOTH: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SV_BOTH").is_ok_and(|v| v != "0"));

/// bases of one kind in a row that end a contig: the tail of a mobile element, which is as long as
/// the longest run in a read and never ends for reads that lie inside it
const RUN: usize = 30;

/// The two contigs that grow into an insertion from its left and its right side, as one sequence.
/// They are laid over each other where they overlap or where both end in a run of one base; the
/// second value is the number of bases before the gap when they do neither.
fn meet(l: &[u8], r: &[u8]) -> (Vec<u8>, usize) {
    const MIN: usize = 25;
    let run = |v: &mut dyn Iterator<Item = &u8>| {
        let mut first = None;
        v.take_while(|b| *first.get_or_insert(**b) == **b).count()
    };
    let mut best: Option<(usize, usize)> = None;
    for o in 0..(l.len() + 1).saturating_sub(MIN) {
        let n = (l.len() - o).min(r.len());
        if n < MIN || best.is_some_and(|b| b.1 >= n) {
            break;
        }
        let (a, b) = (&l[o..o + n], &r[..n]);
        // a run of one base or a short repeat fits itself anywhere
        let simple = (1..=6).any(|p| (p..n).filter(|i| a[*i] == a[*i - p]).count() * 10 >= (n - p) * 7);
        if !simple && a.iter().zip(b).filter(|(x, y)| x != y).count() * 25 <= n {
            best = Some((o, n));
        }
    }
    if let Some((o, _)) = best {
        return ([&l[..o], r].concat(), 0);
    }
    let (a, b) = (run(&mut l.iter().rev()), run(&mut r.iter()));
    if a.min(b) >= 12 && l.last() == r.first() {
        return ([&l[..l.len() - a.min(b)], r].concat(), 0);
    }
    // one side is nothing but the run: the other one went through it into a copy elsewhere
    let long = |v: &[u8], base: u8| {
        let (mut at, mut n, mut best) = (0, 0, (0, 0));
        for (i, b) in v.iter().enumerate() {
            (at, n) = if *b != base { (i + 1, 0) } else { (at, n + 1) };
            if n > best.1 {
                best = (at, n);
            }
        }
        best
    };
    if b >= RUN && l.len() > RUN {
        let (at, n) = long(l, r[0]);
        if n >= 15 {
            return ([&l[..at], r].concat(), 0);
        }
    }
    if a >= RUN && r.len() > RUN {
        let (at, n) = long(r, l[l.len() - 1]);
        if n >= 15 {
            return ([l, &r[at + n..]].concat(), 0);
        }
    }
    ([l, r].concat(), l.len())
}

/// a variant before genotyping
#[derive(Clone, Debug)]
struct Cand {
    kind: Kind,
    start: u64,
    end: u64,
    ins: Vec<u8>,
    hom: usize,
    far: usize,
    depth: u16,
    n: u32,
    gaps: u32,
    sides: u8,
    /// reads that reach over the whole variant
    span: u32,
    /// the middle of the insertion is not known: bases of `ins` before the gap, 0: complete
    open: usize,
}

/// joined contig to variant; everything is moved to its leftmost place
fn variant(j: &Join, rf: &[u8], off: u64) -> Option<(Kind, u64, u64, Vec<u8>)> {
    let at = |p: u64| rf[(p - off) as usize];
    if j.b >= j.a {
        // deletion, with inserted bases, or insertion
        let (mut s, mut e, mut ins) = (j.a, j.b, j.ins.clone());
        // common bases of inserted and deleted sequence are no change
        while !ins.is_empty() && s < e && ins[0] == at(s) {
            ins.remove(0);
            s += 1;
        }
        while !ins.is_empty() && s < e && *ins.last().unwrap() == at(e - 1) {
            ins.pop();
            e -= 1;
        }
        if ins.is_empty() {
            while s > off + 1 && at(s - 1) == at(e - 1) && e > s {
                s -= 1;
                e -= 1;
            }
        } else if s == e {
            while s > off + 1 && at(s - 1) == *ins.last().unwrap() {
                ins.rotate_right(1);
                s -= 1;
                e -= 1;
            }
        }
        let kind = if (e - s) as usize >= ins.len() { Kind::Del } else { Kind::Ins };
        return Some((kind, s, e, ins));
    }
    // the reference b..a appears twice, with `ins` between the copies
    let mut seq = j.ins.clone();
    seq.extend_from_slice(&rf[(j.b - off) as usize..(j.a - off) as usize]);
    let mut s = j.a;
    while s > off + 1 && at(s - 1) == *seq.last().unwrap() {
        seq.rotate_right(1);
        s -= 1;
    }
    Some((if j.ins.len() * 5 < seq.len() { Kind::Dup } else { Kind::Ins }, s, s, seq))
}

/// CALLWGS_SV_SPLIT=0: a replaced stretch counts only with its change of length
static SPLIT: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SV_SPLIT").map_or(true, |v| v != "0"));

/// MIN_LEN bases or more replaced by MIN_LEN or more that do not resemble them, a small inversion for
/// example: written as a deletion and an insertion at one place, as the truth sets do
fn replaced(k: Kind, s: u64, e: u64, ins: &[u8], old: &[u8]) -> bool {
    *SPLIT && matches!(k, Kind::Del | Kind::Ins) && {
        // both long enough, or a change of length too small to be one variant
        let (o, n) = ((e.max(s) - s) as usize, ins.len());
        o.min(n) >= MIN_LEN || o.max(n) >= MIN_LEN && o.min(n) >= 20 && o.abs_diff(n) < MIN_LEN
    } && ins.len() <= 2000 && old.len() <= 2000 && {
        // edit distance: differences between similar sequences are single small variants
        let mut row: Vec<u32> = (0..=ins.len() as u32).collect();
        for (i, a) in old.iter().enumerate() {
            let mut diag = row[0];
            row[0] = i as u32 + 1;
            for (j, b) in ins.iter().enumerate() {
                let x = (diag + (a != b) as u32).min(row[j] + 1).min(row[j + 1] + 1);
                diag = std::mem::replace(&mut row[j + 1], x);
            }
        }
        let (d, a, b) = (row[ins.len()] as usize, old.len(), ins.len());
        (d - a.abs_diff(b)) * 4 >= a.min(b)
    }
}

fn size(k: Kind, s: u64, e: u64, ins: &[u8]) -> usize {
    match k {
        Kind::Del => ((e - s) as usize).saturating_sub(ins.len()),
        Kind::Inv => (e - s) as usize,
        Kind::Dup if e > s => (e - s) as usize + ins.len(),
        _ => ins.len().saturating_sub((e - s) as usize),
    }
}

/// CALLWGS_SV_WIDE=0: only events whose two ends lie within NEAR of each other on one strand
static WIDE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SV_WIDE").map_or(true, |v| v != "0"));

/// a stretch of the reference, on one strand, searched for the far end of contigs
struct Place<'a> {
    seq: std::borrow::Cow<'a, [u8]>,
    lo: usize,
    hi: usize,
    forward: bool,
    index: std::cell::OnceCell<Index>,
}

impl<'a> Place<'a> {
    fn new(seq: &'a [u8], lo: usize, hi: usize, forward: bool) -> Place<'a> {
        Place { seq: if forward { (&seq[lo..hi]).into() } else { rc(&seq[lo..hi]).into() }, lo, hi, forward, index: Default::default() }
    }
    /// position in the genome of a position between two bases of the stretch
    fn genome(&self, x: usize) -> u64 {
        (if self.forward { self.lo + x } else { self.hi - x }) as u64
    }
    fn here(&self, p: u64) -> usize {
        if self.forward { p as usize - self.lo } else { self.hi - p as usize }
    }
}

/// stretches on the same contig where three or more mates lie, at most two
fn clusters(v: &[&Read]) -> Vec<(u64, u64)> {
    let mut p: Vec<u64> = v.iter().filter(|r| r.mate_tid == r.tid).map(|r| r.mate_start as u64).collect();
    p.sort_unstable();
    let mut out: Vec<(u64, u64, usize)> = vec![];
    for x in p {
        match out.last_mut() {
            Some(l) if x - l.1 < 1000 => {
                l.1 = x;
                l.2 += 1;
            }
            _ => out.push((x, x, 1)),
        }
    }
    out.retain(|x| x.2 >= 3);
    out.sort_by_key(|x| std::cmp::Reverse(x.2));
    out.truncate(2);
    out.into_iter().map(|x| (x.0, x.1)).collect()
}

/// CALLWGS_SV_SPAN=0: no search for single reads that reach over a whole variant
static SPAN: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SV_SPAN").map_or(true, |v| v != "0"));

/// Variants that lie inside single reads. In short tandem repeats the aligner scatters such a read
/// over many small gaps or clips it, and a contig cannot be extended through the copies; but both
/// ends of the read fit the reference in one place each, and the distance of the two places is
/// the change of length.
fn spanning(reads: &[Read], seq: &[u8], s: u64, e: u64) -> Vec<Cand> {
    // anchors: k-mers that occur once within SIDE bases around the tile
    const A: usize = 14;
    const TILE: u64 = 1000;
    const SIDE: usize = 1000;
    let code = |s: &[u8]| s.iter().try_fold(0u32, |a, b| Some(a << 2 | match b { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => return None }));
    let mut found: HashMap<(Kind, u64, u64, Vec<u8>), (u32, usize, usize), Fx> = HashMap::default();
    let (mut tile, mut idx, mut lo) = (u64::MAX, vec![], 0usize);
    for r in reads {
        if r.flags & 0xF04 != 0 || r.qual.is_empty() || r.end < s || r.start >= e {
            continue;
        }
        let odd: u32 = r.cigar.iter().map(|(op, l)| match op { Op::SoftClip if *l >= MIN_CLIP => *l, Op::Ins | Op::Del => *l, _ => 0 }).sum();
        if odd < 20 {
            continue;
        }
        let n = r.seq.len();
        if n < 80 {
            continue;
        }
        if r.start / TILE != tile {
            tile = r.start / TILE;
            lo = ((tile * TILE) as usize).saturating_sub(SIDE);
            let hi = ((tile * TILE + TILE) as usize + SIDE + 200).min(seq.len());
            idx = seq[lo..hi].windows(A).enumerate().filter_map(|(i, w)| Some((code(w)?, (lo + i) as u32))).collect();
            idx.sort_unstable();
        }
        let once = |k: u32| {
            let i = idx.partition_point(|x: &(u32, u32)| x.0 < k);
            (idx.get(i)?.0 == k && idx.get(i + 1).is_none_or(|x| x.0 != k)).then(|| idx[i].1 as i64)
        };
        // the outermost anchors must reach the end of the read without a gap
        let agree = |d: i64, back: bool| -> usize {
            let (mut last, mut run, mut mm) = (0, 8, 0);
            for i in 0..n {
                let q = if back { n - 1 - i } else { i };
                let p = d + q as i64;
                if p < 0 || p as usize >= seq.len() {
                    break;
                }
                if r.seq[q] == seq[p as usize] {
                    run += 1;
                    if run >= 8 {
                        last = i + 1;
                    }
                } else {
                    run = 0;
                    mm += 1;
                    if mm > 1 + last / 40 {
                        break;
                    }
                }
            }
            last
        };
        let half = n - A;
        let Some((dl, la)) = (0..=half).step_by(2).take(30).find_map(|i| Some(once(code(&r.seq[i..i + A])?)? - i as i64).map(|d| (d, agree(d, false))).filter(|x| x.1 >= i + A)) else { continue };
        let Some((dr, lr)) = (0..=half).step_by(2).take(30).find_map(|i| Some(once(code(&r.seq[n - A - i..n - i])?)? - (n - A - i) as i64).map(|d| (d, agree(d, true))).filter(|x| x.1 >= i + A)) else { continue };
        if dl.abs_diff(dr) < MIN_LEN as u64 / 2 && la + lr + MIN_LEN > n || la < 16 || lr < 16 {
            continue;
        }
        let a = dl + la as i64;
        let cs = (n - lr).max(la).max((a - dr).max(0) as usize);
        let b = dr + cs as i64;
        if cs + 8 > n || a < lo as i64 + 1 || b as usize >= seq.len() || r.seq[la..cs].contains(&b'N') {
            continue;
        }
        let from = (a as usize).saturating_sub(2000);
        let j = Join { a: a as u64, b: b as u64, ins: r.seq[la..cs].to_vec(), hom: (la + lr).saturating_sub(n), far: la.min(n - cs), depth: 0 };
        let Some((kind, x, y, ins)) = variant(&j, &seq[from..(b as usize + 1).max(a as usize + 1)], from as u64) else { continue };
        if x < s || x >= e || size(kind, x, y, &ins) < MIN_LEN && !(y > x && replaced(kind, x, y, &ins, &seq[x as usize..y as usize])) {
            continue;
        }
        let v = found.entry((kind, x, y, ins)).or_default();
        *v = (v.0 + 1, v.1.max(j.hom), v.2.max(j.far));
    }
    let mut out: Vec<Cand> = found.into_iter().filter(|(_, v)| v.0 >= 2).map(|((kind, start, end, ins), v)| Cand { kind, start, end, ins, hom: v.1, far: v.2, depth: v.0 as u16, n: 0, gaps: 0, sides: 0, span: v.0, open: 0 }).collect();
    out.sort_by(|a, b| (a.start, a.end, &a.ins).cmp(&(b.start, b.end, &b.ins)));
    out
}

/// hands on the reads of a place elsewhere in the genome: contig number, start, end
type Remote<'a> = dyn FnMut(i32, u64, u64, &mut dyn FnMut(Read)) + 'a;

/// variants of one chunk and the number of places looked at; `seq`: the whole contig
pub fn chunk(reads: &[Read], seq: &[u8], chrom: &str, s: u64, e: u64, lib: &Library, remote: &mut Remote) -> (Vec<Sv>, usize) {
    let hot = hotspots(reads, s, e);
    let mut cands: Vec<Cand> = vec![];
    let maxlen = reads.iter().map(|r| r.end - r.start).max().unwrap_or(0).max(200);
    let near = |a: u64, b: u64| {
        let lo = reads.partition_point(|r| r.start + maxlen < a);
        let hi = reads.partition_point(|r| r.start < b);
        &reads[lo..hi.max(lo)]
    };
    let debug = std::env::var("CALLWGS_SV_AT").ok().and_then(|v| v.parse::<u64>().ok());
    let log = std::env::var_os("CALLWGS_SV_LOG").is_some();
    // pairs that reach over a breakpoint to another place in the genome: the mates belong to the
    // inserted sequence, wherever the aligner put them. Pairs on one strand point to an inversion
    let span = (lib.median + 3.0 * lib.sd) as u64;
    let across = |h: &Hot| -> Vec<&Read> {
        let v: Vec<&Read> = near(h.pos.saturating_sub(span), h.pos + span)
            .iter()
            .filter(|r| r.flags & 0xF0D == 1 && r.mapq >= 20 && r.mate_start >= 0 && (r.mate_tid != r.tid || r.mate_start.abs_diff(r.start as i64) > NEAR as u64 || *WIDE && (r.flags & 0x10 == 0) == (r.flags & 0x20 == 0)))
            .filter(|r| if r.flags & 0x10 == 0 { r.start + 20 < h.pos } else { r.end > h.pos + 20 })
            .collect();
        if v.len() >= 3 && v.len() <= 200 { v } else { vec![] }
    };
    let mut wanted: Vec<(i32, i64)> = hot.iter().flat_map(|h| across(h).into_iter().map(|r| (r.mate_tid, r.mate_start))).collect();
    wanted.sort_unstable();
    wanted.dedup();
    let mut mates: HashMap<(Vec<u8>, bool), Read, Fx> = HashMap::default();
    let mut i = 0;
    while i < wanted.len() {
        let mut j = i + 1;
        while j < wanted.len() && wanted[j].0 == wanted[i].0 && wanted[j].1 - wanted[j - 1].1 < 1000 {
            j += 1;
        }
        remote(wanted[i].0, wanted[i].1 as u64, wanted[j - 1].1 as u64 + 1, &mut |r| {
            if r.flags & 0xF00 == 0 && wanted[i..j].binary_search(&(r.tid, r.start as i64)).is_ok() {
                mates.insert((r.name.clone(), r.flags & 0x40 != 0), r);
            }
        });
        i = j;
    }
    // contigs that did not come out on the other side of an insertion: place, side, inserted bases
    let mut half: Vec<(&Hot, Vec<u8>, u16)> = vec![];
    for h in &hot {
        // satellites: too many reads end here
        let around = near(h.pos.saturating_sub(span), h.pos + span);
        if around.len() > 1500 {
            continue;
        }
        let mut pool = pool(around, h.pos);
        for a in across(h) {
            let Some(m) = mates.get(&(a.name.clone(), a.flags & 0x40 == 0)) else { continue };
            if m.seq.len() < 50 || m.qual.is_empty() {
                continue;
            }
            // the mate of a forward read continues on the reverse strand
            let flip = (a.flags & 0x10 == 0) != (m.flags & 0x10 != 0);
            pool.push(if flip { Seq { bases: rc(&m.seq).into(), qual: m.qual.iter().rev().copied().collect::<Vec<_>>().into() } } else { Seq { bases: (&m.seq[..]).into(), qual: (&m.qual[..]).into() } });
        }
        let left = h.right;
        // a contig that grows to the left is the other strand growing to the right
        let pool: Vec<Seq> = if left { pool } else { pool.into_iter().map(|q| Seq { bases: rc(&q.bases).into(), qual: q.qual.iter().rev().copied().collect::<Vec<_>>().into() }).collect() };
        let index = Index::new(pool.iter().map(|q| &q.bases[..]), pool.iter().map(|q| q.bases.len()).sum());
        let lo = (h.pos as usize).saturating_sub(NEAR);
        let hi = (h.pos as usize + NEAR).min(seq.len());
        let fwd = &seq[lo..hi];
        // places searched for the far end: the neighbourhood, then where the pairs point to, each on
        // both strands; indexed only when a contig gets that far
        let mut places = vec![Place::new(seq, lo, hi, left)];
        if places[0].here(h.pos) < 60 {
            continue;
        }
        if *WIDE {
            for (m0, m1) in clusters(&across(h)) {
                let (a, b) = ((m0 as usize).saturating_sub(1500), (m1 as usize + 1500).min(seq.len()));
                places.push(Place::new(seq, a, b, left));
                places.push(Place::new(seq, a, b, !left));
            }
            places.push(Place::new(seq, lo, hi, !left));
        }
        let mut join: Option<(Join, usize)> = None;
        let (mut c, mut depth) = (vec![], vec![]);
        for (seed, base) in seeds(around, h) {
            let mut next = seed.len() + 24;
            // contig length at the last join
            let mut at = 0;
            (c, depth) = extend(&seed, &pool, &index, MAX_EXT, &mut |c| {
                if c.len() < next {
                    return false;
                }
                next = c.len() + 8;
                // a short match may be another copy of a repeat: go on until it is long, and drop
                // it when the contig leaves the reference again
                let found = places.iter().enumerate().find_map(|(n, p)| {
                    let j = far_end(c, base, (n == 0).then(|| p.here(h.pos) as u64), &p.seq, p.index.get_or_init(|| kmers(&p.seq)))?;
                    (n == 0 || j.far >= FAR).then_some((j, n))
                });
                match found {
                    Some(j) => {
                        let done = j.0.far >= FAR;
                        (join, at) = (Some(j), c.len());
                        done
                    }
                    None => {
                        if c.len() > at + 24 {
                            join = None;
                        }
                        false
                    }
                }
            });
            if join.is_some() {
                break;
            }
        }
        if debug.is_some_and(|d| d.abs_diff(h.pos) < 300) {
            eprintln!("{h:?} pool {} contig {} {} join {:?}", pool.len(), c.len(), String::from_utf8_lossy(&c), join);
        }
        if log {
            eprintln!("HOT\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}", h.pos, h.right as u8, h.n, around.len(), c.len(), join.is_some() as u8, join.as_ref().map(|(j, n)| (places[*n].genome(j.b as usize) as i64 - h.pos as i64, j.ins.len(), j.hom, j.far)));
        }
        // a copy of a mobile element nearby can look like the far side of a deletion
        if *BOTH && hot.iter().any(|o| o.right != h.right && o.pos.abs_diff(h.pos) <= 50) && join.as_ref().is_none_or(|(j, n)| *n > 0 || places[0].genome(j.b as usize).abs_diff(h.pos) > 100) {
            let mut best: Option<(Vec<u8>, u16)> = None;
            for (seed, base) in seeds(around, h) {
                let (mut next, mut home) = (seed.len() + 24, None);
                let (mut c, d) = extend(&seed, &pool, &index, MAX_EXT, &mut |c| {
                    if c.len() >= next {
                        next = c.len() + 8;
                        home = far_end(c, base, Some(places[0].here(h.pos) as u64), &places[0].seq, places[0].index.get_or_init(|| kmers(&places[0].seq))).filter(|j| j.far >= FAR && places[0].genome(j.b as usize).abs_diff(h.pos) <= 100 && j.ins.len() >= MIN_LEN);
                    }
                    home.is_some() || c.len() >= base + RUN && c[c.len() - RUN..].iter().all(|b| *b == c[c.len() - 1])
                });
                if let Some(j) = home {
                    (join, depth, best) = (Some((j, 0)), d, None);
                    break;
                }
                let v = c.split_off(base);
                if best.as_ref().is_none_or(|b| b.0.len() < v.len()) {
                    best = Some((v, d.iter().copied().min().unwrap_or(0)));
                }
            }
            half.extend(best.map(|(v, d)| (h, if left { v } else { rc(&v) }, d)));
        }
        let Some((mut j, n)) = join else { continue };
        j.depth = depth.iter().copied().min().unwrap_or(0);
        let there = places[n].genome(j.b as usize);
        if !left {
            j.ins = rc(&j.ins);
        }
        let found = if places[n].forward != left {
            // the far side is on the other strand
            let (a, b) = if left { (h.pos, there) } else { (there, h.pos) };
            (a + MIN_LEN as u64 <= b).then(|| (Kind::Inv, a, b, vec![]))
        } else {
            (j.a, j.b) = if left { (h.pos, there) } else { (there, h.pos) };
            if j.a > j.b + 5000 {
                Some((Kind::Dup, j.b, j.a, j.ins.clone()))
            } else if n == 0 {
                variant(&j, fwd, lo as u64)
            } else {
                (j.b > j.a).then(|| (Kind::Del, j.a, j.b, j.ins.clone()))
            }
        };
        let Some((kind, a, b, ins)) = found else { continue };
        if size(kind, a, b, &ins) < MIN_LEN && !(b > a && replaced(kind, a, b, &ins, &seq[a as usize..b as usize])) {
            continue;
        }
        // the two sides of an inversion are placed a few bases apart when its ends resemble each other
        let near_by = |c: &Cand| if kind == Kind::Inv { c.start.abs_diff(a) <= 50 && c.end.abs_diff(b) <= 50 } else { c.start == a && c.end == b && c.ins == ins };
        match cands.iter_mut().find(|c| c.kind == kind && near_by(c)) {
            Some(c) => {
                c.sides |= 1 << left as u8;
                c.n += h.n;
                c.gaps += h.gaps;
                c.depth = c.depth.max(j.depth);
                c.far = c.far.max(j.far);
            }
            None => cands.push(Cand { kind, start: a, end: b, ins, hom: j.hom, far: j.far, depth: j.depth, n: h.n, gaps: h.gaps, sides: 1 << left as u8, span: 0, open: 0 }),
        }
    }
    for (h, l, d) in half.iter().filter(|x| x.0.right) {
        let Some((g, r, e)) = half.iter().filter(|x| !x.0.right && x.0.pos.abs_diff(h.pos) <= 50).max_by_key(|x| (x.0.n, x.1.len())) else { continue };
        let (ins, open) = meet(l, r);
        if ins.len() < MIN_LEN || open > 0 && l.len().min(r.len()) < 30 {
            continue;
        }
        let (lo, hi) = ((h.pos as usize).saturating_sub(NEAR), (h.pos as usize + NEAR).min(seq.len()));
        let j = Join { a: h.pos, b: g.pos, ins, hom: 0, far: r.len(), depth: *d.min(e) };
        let v = if open > 0 {
            // nothing to move: the bases before the gap stay where they are
            let copy = &seq[g.pos.min(h.pos) as usize..h.pos as usize];
            Some((Kind::Ins, h.pos, g.pos.max(h.pos), [&j.ins, copy].concat()))
        } else {
            variant(&j, &seq[lo..hi], lo as u64)
        };
        let Some((kind, a, b, ins)) = v else { continue };
        if std::env::var_os("CALLWGS_SV_LOG").is_some() {
            eprintln!("BOTH\t{}\t{}\t{}\t{}\t{}\t{open}\t{}", h.pos, g.pos, l.len(), r.len(), ins.len(), String::from_utf8_lossy(&ins));
        }
        if size(kind, a, b, &ins) >= MIN_LEN && !cands.iter().any(|c| c.kind == kind && c.start == a && c.end == b && c.ins == ins) {
            cands.push(Cand { kind, start: a, end: b, ins, hom: (h.pos.saturating_sub(g.pos)) as usize, far: j.far.min(l.len()), depth: j.depth, n: h.n + g.n, gaps: h.gaps + g.gaps, sides: 3, span: 0, open });
        }
    }
    if *SPAN {
        for c in spanning(reads, seq, s, e) {
            match cands.iter_mut().find(|x| x.kind == c.kind && x.start == c.start && x.end == c.end && x.ins == c.ins) {
                Some(x) => x.span = c.span,
                None => cands.push(c),
            }
        }
    }
    let tid = reads.first().map_or(0, |r| r.tid);
    let mut out: Vec<Sv> = cands.iter().filter_map(|c| genotype(c, &near, &mut |a, b, f| remote(tid, a, b, f), seq, chrom, lib)).collect();
    if *SPLIT {
        for i in 0..out.len() {
            let v = &out[i];
            if v.open > 0 || !matches!(v.kind, Kind::Del | Kind::Ins) || v.end <= v.start || !replaced(v.kind, v.start, v.end, &v.ins, &seq[v.start as usize..v.end as usize]) {
                continue;
            }
            let (mut del, mut ins) = (v.clone(), v.clone());
            (del.kind, del.len, del.ins) = (Kind::Del, (v.end - v.start) as usize, vec![]);
            (ins.kind, ins.len, ins.end) = (Kind::Ins, v.ins.len(), v.start);
            for x in [&mut del, &mut ins] {
                x.feat[0] = (x.len as f32).ln();
                x.feat[1] = x.kind as u8 as f32;
            }
            // the shorter part may be no structural variant of its own
            if ins.len >= MIN_LEN && del.len >= MIN_LEN {
                out.push(ins);
                out[i] = del;
            } else {
                out[i] = if ins.len >= MIN_LEN { ins } else { del };
            }
        }
    }
    out.sort_by_key(|v| (v.start, v.end));
    (out, hot.len())
}

/// reads of the neighbourhood, and unmapped mates in the orientation their partner implies
fn pool<'a>(rs: &'a [Read], _at: u64) -> Vec<Seq<'a>> {
    rs.iter()
        .filter(|r| r.flags & 0xF00 == 0 && r.seq.len() >= 50 && !r.qual.is_empty())
        .filter_map(|r| {
            if r.flags & 4 == 0 {
                return Some(Seq { bases: (&r.seq[..]).into(), qual: (&r.qual[..]).into() });
            }
            if r.flags & 8 != 0 {
                return None;
            }
            // unmapped, stored as sequenced: the mate on the forward strand means this one is reverse
            let flip = (r.flags & 0x20 == 0) != (r.flags & 0x10 != 0);
            Some(if flip { Seq { bases: rc(&r.seq).into(), qual: r.qual.iter().rev().copied().collect::<Vec<_>>().into() } } else { Seq { bases: (&r.seq[..]).into(), qual: (&r.qual[..]).into() } })
        })
        .collect()
}

/// Starts of contigs: up to 40 bases before the breakpoint and 12 beyond it, taken from the reads
/// clipped (or with a gap) there, in the direction of growth, the most frequent first. Returns the
/// sequence and the number of bases before the breakpoint.
fn seeds(rs: &[Read], h: &Hot) -> Vec<(Vec<u8>, usize)> {
    const T: usize = 12;
    // bases beyond the breakpoint: reads, quality of the best one, its sequence
    let mut found: Vec<([u8; T], u32, u32, Vec<u8>)> = vec![];
    for r in rs {
        if r.flags & 0xF04 != 0 || r.qual.is_empty() {
            continue;
        }
        // query position of the first base beyond the breakpoint, in read coordinates
        let (mut q, mut p) = (0usize, r.start);
        let n = r.cigar.len();
        for (i, (op, l)) in r.cigar.iter().enumerate() {
            let l = *l as usize;
            let hit = match op {
                Op::SoftClip if i + 1 == n && n > 1 && h.right && p == h.pos => Some(q),
                Op::SoftClip if i == 0 && !h.right && r.start == h.pos => Some(q + l),
                Op::Ins if l >= 20 && p == h.pos => Some(if h.right { q } else { q + l }),
                Op::Del if l >= 20 && ((h.right && p == h.pos) || (!h.right && p + l as u64 == h.pos)) => Some(q),
                _ => None,
            };
            let len = r.seq.len();
            // before, beyond
            let part = hit.and_then(|x| if h.right { (x >= 20 && x + T <= len).then(|| (x.max(40) - 40, x + T)) } else { (x >= T && x + 20 <= len).then(|| (x - T, (x + 40).min(len))) });
            if let Some((a, b)) = part {
                let s = if h.right { r.seq[a..b].to_vec() } else { rc(&r.seq[a..b]) };
                let q = r.qual[a..b].iter().map(|q| *q as u32).sum::<u32>() / (b - a) as u32 * 100 + (b - a) as u32;
                let t: [u8; T] = s[s.len() - T..].try_into().unwrap();
                match found.iter_mut().find(|f| f.0 == t) {
                    Some(f) => {
                        f.1 += 1;
                        if q > f.2 {
                            (f.2, f.3) = (q, s);
                        }
                    }
                    None => found.push((t, 1, q, s)),
                }
            }
            match op {
                Op::Match => {
                    q += l;
                    p += l as u64;
                }
                Op::Ins | Op::SoftClip => q += l,
                Op::Del | Op::Skip => p += l as u64,
                _ => {}
            }
        }
    }
    found.sort_by(|a, b| (b.1, b.2, &b.3).cmp(&(a.1, a.2, &a.3)));
    found.into_iter().take(3).map(|f| (f.3, T)).map(|(s, t)| { let n = s.len() - t; (s, n) }).collect()
}

const FLANK: usize = 350;

fn genotype<'a>(c: &Cand, near: &dyn Fn(u64, u64) -> &'a [Read], remote: &mut dyn FnMut(u64, u64, &mut dyn FnMut(Read)), seq: &[u8], chrom: &str, lib: &Library) -> Option<Sv> {
    let (s, e) = (c.start as usize, c.end as usize);
    if s < FLANK + 1 || e + FLANK > seq.len() {
        return None;
    }
    // haplotypes with the variant and the places of the breakpoints on them
    let wide = c.kind == Kind::Inv || c.kind == Kind::Dup && e > s;
    let join = |a: &[u8], ins: &[u8], b: &[u8]| [a, ins, b].concat();
    let alts: Vec<(Vec<u8>, usize)> = match c.kind {
        Kind::Inv => {
            let l = FLANK.min(e - s);
            vec![(join(&seq[s - FLANK..s], &[], &rc(&seq[e - l..e])), FLANK), (join(&rc(&seq[s..s + l]), &[], &seq[e..e + FLANK]), l)]
        }
        Kind::Dup if wide => vec![(join(&seq[e - FLANK..e], &c.ins, &seq[s..s + FLANK]), FLANK + c.ins.len())],
        _ => vec![(join(&seq[s - FLANK..s], &c.ins, &seq[e..e + FLANK]), FLANK + c.ins.len())],
    };
    // the reference: one stretch, or its two ends
    let refs: Vec<&[u8]> = if e - s <= 2 * FLANK { vec![&seq[s - FLANK..e + FLANK]] } else { vec![&seq[s - FLANK..s + FLANK], &seq[e - FLANK..e + FLANK]] };
    let ai: Vec<_> = alts.iter().map(|r| kmers(&r.0)).collect();
    let ri: Vec<_> = refs.iter().map(|r| kmers(r)).collect();
    // the two ends may lie in different chunks
    let mut distant: Vec<Read> = vec![];
    if e - s > NEAR {
        for p in [c.start, c.end] {
            remote(p - 200, p + 200, &mut |r| distant.push(r));
        }
        let mut seen = std::collections::HashSet::new();
        distant.retain(|r| seen.insert((r.name.clone(), r.flags, r.start)));
    }
    let mut rs: Vec<&Read> = if e - s > NEAR { distant.iter().collect() } else { near(c.start.saturating_sub(200), c.start + 200).iter().collect() };
    if e - s > 200 && e - s <= NEAR {
        rs.extend(near(c.end - 200, c.end + 200).iter().filter(|r| r.start >= c.start + 200));
    }
    if rs.len() > 3000 {
        return None;
    }
    // per fragment: evidence for the variant minus evidence for the reference (phred)
    let mut frag: HashMap<&[u8], (i32, u8), Fx> = HashMap::default();
    let (mut mq, mut nmq) = (0u32, 0u32);
    let mut depth_in = 0u64;
    for r in rs {
        if r.flags & 0x4 == 0 && r.flags & 0xF00 == 0 {
            mq += r.mapq as u32;
            nmq += 1;
        }
        for q in pool(std::slice::from_ref(r), c.start) {
            let pa = alts.iter().zip(&ai).enumerate().filter_map(|(n, (h, i))| place(&q, &h.0, i).map(|(p, d)| (p, d, n))).min();
            let pr = refs.iter().zip(&ri).enumerate().filter_map(|(n, (h, i))| place(&q, h, i).map(|(p, d)| (p, d, n))).min();
            // only a read across a breakpoint of the haplotype it fits says anything: reads of other
            // copies of a repeat lie inside the deleted or inserted sequence
            let n = q.bases.len() as i64;
            let over = |d: i64, j: usize| d + 10 <= j as i64 && d + n >= j as i64 + 10;
            let on = match (pa, pr) {
                (Some(a), r) if r.is_none_or(|r| a.0 < r.0) => over(a.1, if c.kind == Kind::Inv { alts[a.2].1 } else { FLANK }) || over(a.1, alts[a.2].1),
                (_, Some(r)) if refs.len() == 1 => over(r.1, FLANK) || over(r.1, FLANK + e - s),
                (_, Some(r)) => over(r.1, FLANK),
                _ => false,
            };
            if !on {
                continue;
            }
            let best = pa.map_or(u32::MAX, |x| x.0).min(pr.map_or(u32::MAX, |x| x.0));
            // fits neither
            if best as usize > 3 * q.bases.len() / 2 {
                continue;
            }
            let cap = |x: Option<u32>| x.map_or(120, |x| x.min(120)) as i32;
            let d = cap(pr.map(|x| x.0)) - cap(pa.map(|x| x.0));
            let v = frag.entry(&r.name[..]).or_insert((0, r.mapq));
            v.0 = (v.0 + d).clamp(-120, 120);
            v.1 = v.1.max(r.mapq);
        }
    }
    let (mut na, mut nr, mut l) = (0u32, 0u32, [0f64; 3]);
    let mut strong = 0u32;
    for (d, _) in frag.values() {
        if d.abs() < 25 {
            continue;
        }
        if *d > 0 {
            na += 1;
        } else {
            nr += 1;
        }
        strong += (*d >= 90) as u32;
        // error rate 1 % for a fragment with clear evidence
        let p = |alt: f64| if *d > 0 { alt } else { 1.0 - alt };
        l[0] += p(0.01).log10();
        l[1] += p(if c.kind == Kind::Del { 0.5 } else { 0.45 }).log10();
        l[2] += p(0.985).log10();
    }
    if na < 2 {
        return None;
    }
    // depth of the deleted or duplicated stretch against its surroundings
    let len = size(c.kind, c.start, c.end, &c.ins);
    let mut ratio = 1.0f64;
    if e > s + 100 {
        let base = |v: &mut dyn Iterator<Item = &Read>, a: u64, b: u64| v.filter(|r| r.flags & 0xF04 == 0).map(|r| r.end.min(b).saturating_sub(r.start.max(a))).sum::<u64>() as f64 / (b - a).max(1) as f64;
        let (inside, out);
        if e - s > NEAR {
            let mut cov = |a: u64, b: u64| {
                let mut v = vec![];
                remote(a, b, &mut |r| v.push(r));
                base(&mut v.iter(), a, b)
            };
            inside = (0..8).map(|i| c.start + (c.end - c.start) * (2 * i + 1) / 16).map(|p| cov(p, p + 1000)).sum::<f64>() / 8.0;
            out = (cov(c.start.saturating_sub(5000), c.start) + cov(c.end, c.end + 5000)) / 2.0;
        } else {
            let cov = |a: u64, b: u64| base(&mut near(a, b).iter(), a, b);
            inside = cov(c.start, c.end);
            out = (cov(c.start.saturating_sub(1000), c.start) + cov(c.end, c.end + 1000)) / 2.0;
        }
        depth_in = inside as u64;
        ratio = inside / out.max(1.0);
    }
    let best = (0..3).max_by(|a, b| l[*a].total_cmp(&l[*b])).unwrap();
    let gt = match best {
        2 => (1, 1),
        _ => (0, 1),
    };
    let qual = 10.0 * (l[1].max(l[2]) - l[0]);
    let gq = (10.0 * (l[1] - l[2]).abs()).min(99.0) as u32;
    // longest stretch of the changed sequence that is a repeat of itself with the surroundings
    let body: Vec<u8> = if c.kind == Kind::Del { seq[s..e.min(s + 2000)].to_vec() } else { c.ins.iter().copied().take(2000).collect() };
    let gc = body.iter().filter(|b| matches!(b, b'G' | b'C')).count() as f32 / body.len().max(1) as f32;
    // share of k-mers of the changed sequence that the flanks also have: tandem repeats
    let flank = kmers(&seq[s - FLANK..s]);
    let tail = kmers(&seq[e..e + FLANK]);
    let share = body.windows(K).filter_map(kmer).filter(|k| flank.get(*k).next().is_some() || tail.get(*k).next().is_some()).count() as f32 / body.len().max(1) as f32;
    let mut feat = vec![
        (len as f32).ln(),
        c.kind as u8 as f32,
        na as f32,
        nr as f32,
        na as f32 / (na + nr) as f32,
        strong as f32,
        c.n as f32,
        c.gaps as f32,
        c.sides.count_ones() as f32,
        c.hom as f32,
        c.far as f32,
        c.depth as f32,
        mq as f32 / nmq.max(1) as f32,
        nmq as f32,
        ratio as f32,
        depth_in as f32,
        gc,
        share,
        qual as f32,
        gq as f32,
        c.ins.len() as f32,
        (lib.median) as f32,
        c.span as f32,
    ];
    if *BOTH {
        feat.push((c.open > 0) as u8 as f32);
    }
    Some(Sv { chrom: chrom.to_string(), start: c.start, end: c.end, kind: c.kind, len, ins: c.ins.clone(), gt, gq, qual, alt: na, refc: nr, feat, filter: "PASS", prob: 1.0, gt_prob: None, open: c.open })
}

/// places in the feature vector
const F_FRACTION: usize = 4;
const F_SIDES: usize = 8;
const F_MAPQ: usize = 12;
const F_DEPTH: usize = 14;

fn sign(k: Kind) -> bool {
    k == Kind::Del
}

/// Six more features of every candidate, from the ones around it (500 bases): how many add or remove
/// sequence like it, how many of these have its length (30 % tolerance), how many do the opposite,
/// its fragments against the best of the first and of the second group, and its length. In tandem
/// repeats many descriptions of one event appear, and most of the false calls were among them.
fn context(v: &mut [Sv]) {
    let f: Vec<[f32; 6]> = (0..v.len())
        .map(|i| {
            let x = &v[i];
            let (mut n, mut same, mut opposite, mut best, mut best_same) = (0u32, 0u32, 0u32, 1u32, 1u32);
            for y in v[..i].iter().rev().take_while(|y| x.start - y.start <= 500).chain(v[i + 1..].iter().take_while(|y| y.start - x.start <= 500)) {
                if sign(y.kind) != sign(x.kind) {
                    opposite += 1;
                    continue;
                }
                n += 1;
                best = best.max(y.alt);
                if x.len.min(y.len) * 10 >= x.len.max(y.len) * 7 {
                    same += 1;
                    best_same = best_same.max(y.alt);
                }
            }
            [n as f32, same as f32, opposite as f32, x.alt as f32 / best as f32, x.alt as f32 / best_same as f32, x.len as f32]
        })
        .collect();
    for (x, f) in v.iter_mut().zip(f) {
        // the number of spanning reads stays last
        let n = x.feat.len() - 1 - *BOTH as usize;
        x.feat.splice(n..n, f);
    }
}

/// CALLWGS_SV_SURE=0.965: a call that passes is marked UNSURE when the variant or its genotype is less
/// probable than this, and always when no model learned its kind (inversions, duplications and
/// deletions judged by rules: the truth sets hold too few). HG002 chr15, 16, 21, 22: 1 of 269 calls at
/// 0.965 or more are false, 127 of 1,014 altogether. 0: no marks
static SURE: std::sync::LazyLock<f32> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SV_SURE").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

/// CALLWGS_SV_SHARE_P=P: a heterozygous call is unsure as well when so few fragments carry the variant
/// would come with this probability or less if each allele gave half of them. Reads from a copy
/// elsewhere in the genome look like that, in the parents too. Whole genome of HG002, 30x: 9 of 23
/// false calls without UNSURE, 178 of 3,040 real ones. 0: off
static SHARE_P: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_SV_SHARE_P").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0));

impl Sv {
    /// far fewer fragments than half carry a heterozygous variant
    fn few(&self, p: f64) -> bool {
        self.gt == (0, 1) && self.alt < self.refc && crate::caller::half_or_less(self.alt, self.alt + self.refc) < p
    }
    pub fn unsure(&self) -> bool {
        *SURE > 0.0 && self.filter == "PASS" && (self.gt_prob.is_none_or(|g| self.prob.min(g) < *SURE) || self.few(*SHARE_P) || match crate::caller::copies_at(&self.chrom, self.start) { 0 => true, 1 => self.gt != (1, 1), _ => false })
    }
}

/// reads over every 1,000 bases of a region; NaN where the reference is mostly N
struct Wide {
    from: u64,
    depth: Vec<f32>,
}

const STEP: u64 = 1000;

impl Wide {
    /// Median depth of `s..e` against the median of the rest of the region; none when less than half
    /// of `s..e` or fewer than 100 bins next to it can be judged. The feature F_DEPTH takes eight
    /// places of the event and the 5,000 bases at its ends: one satellite among the eight, or an end
    /// in a gap, and a duplication of 135,000,000 bases seemed to have the depth of three copies
    /// (HG002 chr5, median over the whole stretch 1.00).
    fn ratio(&self, s: u64, e: u64) -> Option<f64> {
        let bin = |p: u64| (p.saturating_sub(self.from).div_ceil(STEP) as usize).min(self.depth.len());
        let (a, b) = (bin(s), (e.saturating_sub(self.from) / STEP) as usize);
        let b = b.clamp(a, self.depth.len());
        let median = |v: &mut Vec<f32>| {
            v.retain(|x| !x.is_nan());
            let m = v.len() / 2;
            (!v.is_empty()).then(|| *v.select_nth_unstable_by(m, f32::total_cmp).1 as f64)
        };
        let mut inside = self.depth[a..b].to_vec();
        let mut out: Vec<f32> = self.depth[..a].iter().chain(&self.depth[b..]).copied().collect();
        let (i, o) = (median(&mut inside)?, median(&mut out)?);
        ((inside.len() as u64 * STEP * 2) >= e - s && out.len() >= 100 && o > 0.0).then_some(i / o)
    }
}

/// Probability of every variant, and of several descriptions of one event the most probable:
/// repeats give the same insertion or deletion at several places. A second one stays when both are
/// heterozygous and of different length (two haplotypes).
fn judge(v: &mut Vec<Sv>, model: Option<&crate::gbdt::Model>, gt: Option<&crate::gbdt::Model>, min: f32, wide: Option<&Wide>) {
    for x in v.iter_mut() {
        let own = (1.0 - 10f64.powf(-x.qual.max(0.0) / 10.0)) as f32;
        // The truth sets hold no inversions and hardly any large events, so nothing is learned for
        // them; they pass by fixed rules. An inserted copy of a distant sequence looks like one side
        // of a large duplication or inversion.
        let rule = match x.kind {
            Kind::Inv => Some(if x.feat[F_SIDES] < 2.0 { "OneSide" } else if x.alt < 5 || x.feat[F_FRACTION] < 0.2 || x.feat[F_MAPQ] < 30.0 { "LowQual" } else { "PASS" }),
            Kind::Dup if x.end > x.start => Some(if x.feat[F_DEPTH] < 1.25 { "Depth" } else if x.alt < 5 || x.feat[F_MAPQ] < 30.0 { "LowQual" } else { "PASS" }),
            Kind::Del if x.len > 50_000 => Some(if x.feat[F_DEPTH] > 0.75 { "Depth" } else if x.alt < 5 || x.feat[F_MAPQ] < 30.0 { "LowQual" } else { "PASS" }),
            _ => None,
        };
        if let (Some(r), true) = (rule, model.is_some()) {
            x.prob = own;
            // the depth of the whole stretch, not only of eight places in it
            let whole = wide.filter(|_| r == "PASS" && x.kind != Kind::Inv).and_then(|w| w.ratio(x.start, x.end));
            let r = if whole.is_some_and(|d| if x.kind == Kind::Dup { d < 1.25 } else { d > 0.75 }) { "Depth" } else { r };
            // the fragments must speak for the event as a whole, not only the fixed numbers
            x.filter = if r == "PASS" && own < min { "LowQual" } else { r };
            continue;
        }
        x.prob = model.map_or(own, |m| m.prob(&x.feat));
        // the genotype is turned where the model finds it wrong
        if let Some(p) = gt.map(|m| m.prob(&x.feat)) {
            if p < 0.5 {
                x.gt = if x.gt == (0, 1) { (1, 1) } else { (0, 1) };
            }
            x.gt_prob = Some(p.max(1.0 - p));
        }
        x.filter = if x.prob < min { "LowQual" } else { "PASS" };
    }
    let mut order: Vec<usize> = (0..v.len()).collect();
    order.sort_by(|a, b| (v[*b].filter == "PASS").cmp(&(v[*a].filter == "PASS")).then(v[*b].prob.total_cmp(&v[*a].prob)).then(a.cmp(b)));
    let mut keep = vec![false; v.len()];
    for i in order {
        let x = &v[i];
        let mut same = 0;
        let mut other = false;
        for d in [-1i64, 1] {
            let mut j = i as i64 + d;
            while j >= 0 && (j as usize) < v.len() && v[j as usize].start.abs_diff(x.start) <= 500 {
                let y = &v[j as usize];
                if keep[j as usize] && sign(y.kind) == sign(x.kind) && (y.kind == Kind::Inv) == (x.kind == Kind::Inv) && x.len.min(y.len) * 10 >= x.len.max(y.len) * 7 {
                    same += 1;
                    other = x.gt == (0, 1) && y.gt == (0, 1) && x.len.abs_diff(y.len) * 20 > x.len.max(y.len);
                }
                j += d;
            }
        }
        keep[i] = same == 0 || same == 1 && other;
    }
    let mut it = keep.iter();
    v.retain(|_| *it.next().unwrap());
    // in the satellites of the centromeres every few hundred bases differ from the reference: more
    // than a dozen calls within 50,000 bases are copies of the repeat, not single events
    let crowd: usize = crate::cfg::var("CALLWGS_SV_CROWD").ok().and_then(|c| c.parse().ok()).unwrap_or(0);
    let at: Vec<u64> = v.iter().filter(|x| x.filter == "PASS").map(|x| x.start).collect();
    for x in v.iter_mut().filter(|x| crowd > 0 && model.is_some() && x.filter == "PASS") {
        let n = at.partition_point(|p| *p <= x.start + 50_000) - at.partition_point(|p| p + 50_000 < x.start);
        if n > crowd {
            x.filter = "Crowded";
        }
    }
}

pub struct Opts<'a> {
    pub bam: &'a str,
    pub reference: &'a str,
    pub regions: &'a [(String, u64, u64)],
}

/// what a run saw
#[derive(Clone, Debug)]
pub struct Seen {
    pub library: Library,
    pub reads: u64,
    pub breakpoints: u64,
    pub candidates: u64,
    /// lowest probability that passes
    pub min: f32,
    bases: u64,
    covered: u64,
}

impl Seen {
    /// mean depth of the regions (no duplicates, mapping quality 30 or more, bases that are not N)
    pub fn depth(&self) -> Option<f64> {
        (self.bases > 0).then(|| (self.covered as f64 / self.bases as f64 * 10.0).round() / 10.0)
    }
}

/// At each end of an inversion the reads of both sides go on with sequence from elsewhere, just as at
/// an insertion with an unknown middle. An event whose both ends were found explains them.
fn ends_of_others(v: &mut Vec<Sv>) {
    let mut at: Vec<u64> = v.iter().filter(|x| x.open == 0 && x.end - x.start > 100 && x.feat[F_SIDES] == 2.0 && x.alt >= 5).flat_map(|x| [x.start, x.end]).collect();
    at.sort_unstable();
    v.retain(|x| x.open == 0 || at.get(at.partition_point(|p| p + 50 < x.start)).is_none_or(|p| *p > x.start + 50));
}

/// all chunks in parallel, results in genome order
pub fn run(o: &Opts, fa: &Fasta) -> io::Result<(Vec<Sv>, Seen)> {
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    const CHUNK: u64 = 500_000;
    const PAD: u64 = 25_000;
    let names: Vec<String> = crate::reads::contigs(o.bam)?.into_iter().map(|c| c.0).collect();
    // measuring on an extract: the mates that lie outside it
    let extra = std::env::var("CALLWGS_SV_MATE_BAM").ok();
    // CALLWGS_SV_MODEL, CALLWGS_SV_GT_MODEL: 1 = built in, 0 = none, or a file
    let load = |k: &str, own: &str| -> io::Result<Option<crate::gbdt::Model>> {
        let text = match std::env::var(k).as_deref() {
            Ok("0") => return Ok(None),
            Ok("1") | Err(_) => own.to_string(),
            Ok(p) => std::fs::read_to_string(p)?,
        };
        crate::gbdt::Model::from_text(&text).map(Some).map_err(io::Error::other)
    };
    let model = load("CALLWGS_SV_MODEL", if *BOTH { include_str!("../models/sv_real_v3.txt") } else { include_str!("../models/sv_real_v2.txt") })?;
    let gt_model = load("CALLWGS_SV_GT_MODEL", if *BOTH { include_str!("../models/sv_gt_v3.txt") } else { include_str!("../models/sv_gt_v2.txt") })?;
    let min: f32 = crate::cfg::var("CALLWGS_SV_MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(0.6);
    // fragment length from the middle part of the first region that has enough pairs
    let mut lib: Option<Library> = None;
    let mut rd = Reader::open(o.bam, Some(o.reference))?;
    'found: for (chrom, rs, re) in o.regions {
        let mut s = *rs + (*re - *rs) / 5;
        while s < *re {
            let mut v = vec![];
            rd.fetch(chrom, s, (s + 200_000).min(*re), &mut |r| v.push(r))?;
            lib = library(&v);
            if lib.is_some() {
                break 'found;
            }
            s += 1_000_000;
        }
    }
    drop(rd);
    let lib = lib.unwrap_or(Library { median: 400.0, sd: 100.0 });
    let total: u64 = o.regions.iter().map(|r| r.2 - r.1).sum();
    let count: [AtomicU64; 6] = Default::default();
    let last = std::sync::Mutex::new(std::time::Instant::now());
    let since = crate::runlog::secs();
    let mut all = vec![];
    let whole = crate::cfg::var("CALLWGS_SV_WHOLE").is_ok_and(|v| v != "0");
    for (chrom, rs, re) in o.regions {
        let seq = fa.contig(chrom)?;
        let mut chunks = vec![];
        let mut s = *rs;
        while s < *re {
            chunks.push((s, (s + CHUNK).min(*re)));
            s += CHUNK;
        }
        let r: Vec<io::Result<(Vec<Sv>, Vec<f32>)>> = chunks
            .par_iter()
            .with_max_len(1)
            .map_init(
                || (Reader::open(o.bam, Some(o.reference)), extra.as_ref().map(|p| Reader::open(p, Some(o.reference)))),
                |(rd, ex), &(s, e)| {
                    let rd = rd.as_mut().map_err(|e| io::Error::new(e.kind(), e.to_string()))?;
                    let mut v = vec![];
                    let mut cov = crate::stats::chunk(&seq, s, e, &[]);
                    let mut bins = vec![0f32; (e - s).div_ceil(STEP) as usize];
                    rd.fetch(chrom, s.saturating_sub(PAD), (e + PAD).min(seq.len() as u64), &mut |r| {
                        crate::stats::read(&mut cov, &r, s, e);
                        let (a, b) = (r.start.max(s), r.end.min(e));
                        if r.flags & 0xF04 == 0 && a < b {
                            for i in (a - s) / STEP..=(b - 1 - s) / STEP {
                                bins[i as usize] += (b.min(s + (i + 1) * STEP) - a.max(s + i * STEP)) as f32;
                            }
                        }
                        v.push(r)
                    })?;
                    for (i, n) in bins.iter_mut().enumerate() {
                        let a = s as usize + i * STEP as usize;
                        let known = seq[a..(a + STEP as usize).min(e as usize)].iter().filter(|b| !b.eq_ignore_ascii_case(&b'N')).count();
                        *n = if known as u64 * 2 > STEP { *n / known as f32 } else { f32::NAN };
                    }
                    let mut failed = None;
                    let mut remote = |tid: i32, a: u64, b: u64, f: &mut dyn FnMut(Read)| {
                        let Some(c) = names.get(tid as usize) else { return };
                        if let Err(e) = rd.fetch(c, a, b, f) {
                            failed = Some(e);
                        }
                        if let Some(Ok(x)) = ex {
                            if let Err(e) = x.fetch(c, a, b, f) {
                                failed = Some(e);
                            }
                        }
                    };
                    let (v, hot) = chunk(&v, &seq, chrom, s, e, &lib, &mut remote);
                    for (c, n) in count.iter().zip([cov.reads, hot as u64, v.len() as u64, cov.cov_bases, cov.cov_sum, e - s]) {
                        c.fetch_add(n, Relaxed);
                    }
                    if let Ok(mut l) = last.try_lock().map_err(|_| ()).and_then(|l| if l.elapsed().as_secs_f64() >= 2.0 { Ok(l) } else { Err(()) }) {
                        *l = std::time::Instant::now();
                        crate::runlog::progress("sv", count[5].load(Relaxed), total, since);
                    }
                    failed.map_or(Ok((v, bins)), Err)
                },
            )
            .collect();
        let mut c: Vec<Sv> = vec![];
        let mut wide = Wide { from: *rs, depth: vec![] };
        for x in r {
            let (v, bins) = x?;
            c.extend(v);
            wide.depth.extend(bins);
        }
        c.sort_by(|a, b| (a.start, a.end, &a.ins).cmp(&(b.start, b.end, &b.ins)));
        c.dedup_by(|a, b| {
            let same = a.start == b.start && a.end == b.end && a.ins == b.ins && a.kind == b.kind;
            if same && *BOTH && a.feat[F_SIDES] + b.feat[F_SIDES] == 2.0 && a.end - a.start > NEAR as u64 {
                // each end was found in its own chunk
                b.feat[F_SIDES] = 2.0;
            }
            same
        });
        ends_of_others(&mut c);
        context(&mut c);
        if std::env::var_os("CALLWGS_SV_ALL").is_none() {
            judge(&mut c, model.as_ref(), gt_model.as_ref(), min, whole.then_some(&wide));
        }
        all.extend(c);
        crate::reads::forget_references();
    }
    let n = count.map(|c| c.into_inner());
    Ok((all, Seen { library: lib, reads: n[0], breakpoints: n[1], candidates: n[2], min, bases: n[3], covered: n[4] }))
}

/// filter, reason (run log)
pub const FILTERS: [(&str, &str); 4] = [
    ("LowQual", "the learned model gives them less than the threshold, or too few fragments"),
    ("OneSide", "only one of the two breakpoints of an inversion was found"),
    ("Depth", "large deletion or duplication without the read depth that belongs to it"),
    ("Crowded", "in a stretch with very many calls, as in the satellites of the centromeres"),
];
pub const SCHEMA: &str = "genome.sv.v1";
/// lower bounds of the length classes
const SIZES: [usize; 7] = [50, 100, 300, 1000, 5000, 20_000, 100_000];
/// events listed one by one in the result
const LISTED: usize = 50;

fn name(k: Kind) -> &'static str {
    match k {
        Kind::Del => "deletion",
        Kind::Ins => "insertion",
        Kind::Dup => "duplication",
        Kind::Inv => "inversion",
    }
}

/// The `n` longest events, the sure ones first: half of the places for each group, and those one
/// group leaves for the other. By length alone the table of a report holds the unsure ones only.
pub fn longest<'a, T>(v: &[&'a T], n: usize, unsure: impl Fn(&T) -> bool, len: impl Fn(&T) -> u64) -> Vec<&'a T> {
    let (mut u, mut s): (Vec<&T>, Vec<&T>) = v.iter().copied().partition(|x| unsure(x));
    for g in [&mut u, &mut s] {
        g.sort_by_key(|x| std::cmp::Reverse(len(x)));
    }
    s.truncate(n - u.len().min(n / 2));
    u.truncate(n - s.len());
    s.extend(u);
    s
}

/// numbers of a run for PREFIX.json; variants count when FILTER is PASS
pub fn counts(v: &[Sv], regions: &[(String, u64, u64)]) -> serde_json::Value {
    use serde_json::json;
    let pass: Vec<&Sv> = v.iter().filter(|x| x.filter == "PASS").collect();
    let mut o = json!({"records": v.len(), "pass": pass.len(), "filtered": v.len() - pass.len()});
    for k in [Kind::Del, Kind::Ins, Kind::Dup, Kind::Inv] {
        let of: Vec<&&Sv> = pass.iter().filter(|x| x.kind == k).collect();
        let hom = of.iter().filter(|x| x.gt == (1, 1)).count();
        let sizes: Vec<usize> = (0..SIZES.len()).map(|i| of.iter().filter(|x| x.len >= SIZES[i] && SIZES.get(i + 1).is_none_or(|n| x.len < *n)).count()).collect();
        o[name(k)] = json!({"n": of.len(), "unsure": of.iter().filter(|x| x.unsure()).count(), "open": of.iter().filter(|x| x.open > 0).count(), "het": of.len() - hom, "hom": hom, "sizes": sizes});
    }
    o["size_from"] = json!(SIZES);
    let mut order: Vec<&String> = regions.iter().map(|r| &r.0).collect();
    order.dedup();
    o["contigs"] = order
        .into_iter()
        .map(|c| {
            let n = |k: Kind| pass.iter().filter(|x| x.chrom == *c && x.kind == k).count();
            json!({"contig": c, "deletion": n(Kind::Del), "insertion": n(Kind::Ins), "duplication": n(Kind::Dup), "inversion": n(Kind::Inv)})
        })
        .collect();
    o["longest"] = longest(&pass, LISTED, |v| v.unsure(), |v| v.len as u64)
        .iter()
        .map(|x| json!({"contig": x.chrom, "start": x.start + 1, "end": x.end.max(x.start + 1), "kind": name(x.kind), "length": (x.open == 0).then_some(x.len), "open": x.open > 0, "gt": format!("{}/{}", x.gt.0, x.gt.1), "alt": x.alt, "ref": x.refc, "unsure": x.unsure(), "p": x.gt_prob.map(|_| (x.prob as f64 * 1000.0).round() / 1000.0)}))
        .collect();
    o
}

pub fn write_vcf(f: &mut dyn io::Write, sample: &str, contigs: &[(String, u64)], reference: &str, v: &[Sv], fa: &Fasta) -> io::Result<()> {
    writeln!(f, "##fileformat=VCFv4.2\n##source=call-wgs {}\n##reference={reference}", env!("CARGO_PKG_VERSION"))?;
    for (c, l) in contigs {
        writeln!(f, "##contig=<ID={c},length={l}>")?;
    }
    for l in [
        "##ALT=<ID=INV,Description=\"Inversion\">",
        "##ALT=<ID=INS,Description=\"Insertion whose middle and length are not known\">",
        "##ALT=<ID=DUP,Description=\"Tandem duplication of 5000 bases or more\">",
        "##ALT=<ID=DEL,Description=\"Deletion of more than 100000 bases\">",
        "##FILTER=<ID=LowQual,Description=\"Probability of being real below the threshold of the learned model\">",
        "##FILTER=<ID=OneSide,Description=\"Only one of the two breakpoints of an inversion was found\">",
        "##FILTER=<ID=Crowded,Description=\"In a stretch with very many calls, as in the satellites of the centromeres\">",
        "##FILTER=<ID=Depth,Description=\"Large deletion or duplication without the read depth that belongs to it\">",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">",
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length difference of ALT and REF\">",
        "##INFO=<ID=LEFTSEQ,Number=1,Type=String,Description=\"First bases of an insertion whose middle and length are not known, as assembled\">",
        "##INFO=<ID=RIGHTSEQ,Number=1,Type=String,Description=\"Last bases of an insertion whose middle and length are not known, as assembled\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">",
        "##INFO=<ID=PG,Number=1,Type=Float,Description=\"Probability that the genotype is right\">",
        "##INFO=<ID=UNSURE,Number=0,Type=Flag,Description=\"Passed, but the variant or its genotype is not certain, or its kind was never checked against a truth set\">",
        "##INFO=<ID=FT,Number=.,Type=Float,Description=\"Features of the learned filter\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Fragments that fit REF or ALT clearly better\">",
    ] {
        writeln!(f, "{l}")?;
    }
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")?;
    let mut cur: (String, Vec<u8>) = (String::new(), vec![]);
    for (i, x) in v.iter().enumerate() {
        if cur.0 != x.chrom {
            cur = (x.chrom.clone(), fa.contig(&x.chrom)?);
        }
        let (s, e) = (x.start as usize, x.end as usize);
        let symbolic = x.kind == Kind::Inv || x.kind == Kind::Dup && e > s || e - s > 100_000 || x.open > 0;
        let r = String::from_utf8_lossy(&cur.1[s - 1..if symbolic { s } else { e }]).into_owned();
        let a = if symbolic {
            format!("<{}>", if x.kind == Kind::Del { "DEL" } else if x.kind == Kind::Dup { "DUP" } else { "INV" })
        } else {
            format!("{}{}", cur.1[s - 1] as char, String::from_utf8_lossy(&x.ins))
        };
        let (t, l) = match x.kind {
            Kind::Del => ("DEL", -(x.len as i64)),
            Kind::Ins => ("INS", x.len as i64),
            Kind::Dup => ("DUP", x.len as i64),
            Kind::Inv => ("INV", 0),
        };
        // an insertion without its middle: the two known ends, no length
        let (a, len) = if x.open > 0 {
            let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
            ("<INS>".to_string(), format!("LEFTSEQ={};RIGHTSEQ={}", s(&x.ins[..x.open]), s(&x.ins[x.open..])))
        } else {
            (a, format!("SVLEN={l}"))
        };
        writeln!(
            f,
            "{}\t{}\tcallwgs_{t}_{i}\t{r}\t{a}\t{:.1}\t{}\tSVTYPE={t};{len};END={}{}{}\tGT:GQ:AD\t{}/{}:{}:{},{}",
            x.chrom,
            s,
            -10.0 * (1.0 - x.prob as f64).max(1e-6).log10(),
            x.filter,
            e,
            if *SURE > 0.0 { format!("{}{}", x.gt_prob.map_or(String::new(), |g| format!(";PG={g:.3}")), if x.unsure() { ";UNSURE" } else { "" }) } else { String::new() },
            if std::env::var_os("CALLWGS_FEATURES").is_some() { format!(";FT={}", x.feat.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join(",")) } else { String::new() },
            x.gt.0,
            x.gt.1,
            x.gq,
            x.refc,
            x.alt
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// reads that the aligner clipped although both ends fit
    fn reads(hap: &[u8], from: std::ops::Range<usize>, clip: u32) -> Vec<Read> {
        from.map(|a| Read { name: vec![a as u8], flags: 0, tid: 0, start: a as u64, end: a as u64 + 150 - clip as u64, mapq: 60, cigar: vec![(Op::Match, 150 - clip), (Op::SoftClip, clip)], mate_tid: 0, mate_start: 0, tlen: 0, seq: hap[a..a + 150].to_vec(), qual: vec![35; 150] }).collect()
    }

    /// one satellite in a long stretch does not make a duplication; gaps of the reference do not count
    #[test]
    fn depth_of_the_whole_stretch() {
        let mut w = Wide { from: 0, depth: vec![30.0; 1000] };
        w.depth[300..310].fill(900.0);
        w.depth[500..550].fill(f32::NAN);
        w.depth[700..800].fill(45.0);
        assert_eq!(w.ratio(200_500, 600_500), Some(1.0));
        assert_eq!(w.ratio(700_000, 800_000), Some(1.5));
        assert_eq!((w.ratio(500_000, 550_000), w.ratio(5_000, 990_000), w.ratio(990_000, 1_200_000)), (None, None, None));
    }

    #[test]
    fn few_fragments_for_a_heterozygous_call() {
        let x = |gt, alt, refc| Sv { chrom: "chr1".into(), start: 1000, end: 1400, kind: Kind::Del, len: 400, ins: vec![], gt, gq: 50, qual: 60.0, alt, refc, feat: vec![], filter: "PASS", gt_prob: Some(0.99), prob: 0.97, open: 0 }.few(0.005);
        assert_eq!((x((0, 1), 7, 26), x((0, 1), 12, 26), x((0, 1), 26, 7), x((1, 1), 7, 26)), (true, false, false, false));
    }

    /// half of the places for the sure ones, however short, and the rest filled up
    #[test]
    fn longest_sure_first() {
        let v = [10u64, 900, 20, 800, 700, 30];
        let l = |n| longest(&v.iter().collect::<Vec<_>>(), n, |x| *x > 100, |x| *x).into_iter().copied().collect::<Vec<_>>();
        assert_eq!((l(4), l(20)), (vec![30, 20, 900, 800], vec![30, 20, 10, 900, 800, 700]));
    }

    /// 60 more bases of a short repeat, inside every read
    #[test]
    fn finds_a_longer_repeat_inside_reads() {
        let (a, b) = (dna(2000, 1), dna(2000, 2));
        let unit = b"CATG";
        let seq = [&a[..], &unit.repeat(3), &b].concat();
        let hap = [&a[..], &unit.repeat(18), &b].concat();
        let v = spanning(&reads(&hap, 1955..1965, 60), &seq, 0, seq.len() as u64);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].start, v[0].end, v[0].ins.len(), v[0].span), (v[0].end, v[0].start, 60, 10), "{v:?}");
        assert!(v[0].start.abs_diff(2000) <= 4);
    }

    /// open insertions at the ends of an inversion are its ends; one side alone explains nothing
    #[test]
    fn ends_of_an_inversion_are_no_insertions() {
        let x = |start, end, kind, open, sides| Sv { chrom: "chr1".into(), start, end, kind, len: 400, ins: vec![], gt: (0, 1), gq: 50, qual: 60.0, alt: 12, refc: 14, feat: vec![sides; 23], filter: "PASS", gt_prob: Some(0.99), prob: 0.97, open };
        let mut v = vec![x(1000, 1000, Kind::Ins, 9, 2.0), x(1010, 9000, Kind::Inv, 0, 2.0), x(5000, 5000, Kind::Ins, 9, 2.0), x(5000, 7000, Kind::Del, 0, 1.0), x(8990, 8990, Kind::Ins, 9, 2.0)];
        ends_of_others(&mut v);
        assert_eq!(v.iter().map(|x| (x.start, x.open)).collect::<Vec<_>>(), [(1010, 0), (5000, 9), (5000, 0)]);
    }

    /// contigs from both sides of an insertion: overlap, the tail of a mobile element, or a gap
    #[test]
    fn two_ends_of_an_insertion() {
        let x = dna(600, 5);
        assert_eq!(meet(&x[..340], &x[300..]), (x.clone(), 0));
        assert_eq!(meet(&x[..200], &x[300..]), ([&x[..200], &x[300..]].concat(), 200));
        let tail = [&x[..], &[b'A'; 30]].concat();
        assert_eq!(meet(&tail, &[&[b'A'; 18][..], b"CGT"].concat()), ([&tail[..], b"CGT"].concat(), 0));
        // the left contig went through the tail into another copy
        let on = [&x[..], &[b'A'; 22], &dna(100, 6)].concat();
        assert_eq!(meet(&on, &[b'A'; 30]), (tail, 0));
    }

    /// 2,000 bases inserted behind a copy of 12 bases: no contig reaches the other side, both ends are
    /// written with a gap; 300 inserted bases come out complete
    #[test]
    fn long_insertion_from_both_sides() {
        let (a, b) = (dna(4000, 1), dna(4000, 2));
        let seq = [&a[..], &b].concat();
        for n in [2000, 300] {
            let hap = [&a[..], &dna(n, 7), &a[3988..], &b].concat();
            let mut r: Vec<Read> = vec![];
            for (i, s) in (3500..4000 + n + 500).step_by(8).filter(|s| *s < 4400 || s + 550 > 4000 + n).enumerate() {
                // the mates of reads outside reach only so far into the insertion
                // left of the insertion, right of it, or not mapped
                let (mut start, mut cigar, mut flags) = (s as u64, vec![(Op::Match, 150)], 0);
                if s + 150 > 4000 && s + 20 <= 4000 {
                    cigar = vec![(Op::Match, 4000 - s as u32), (Op::SoftClip, s as u32 - 3850)];
                } else if s + 20 > 4000 && s + 130 < 4000 + n {
                    (start, cigar, flags) = (if s < 4000 + n / 2 { 3800 } else { 4100 }, vec![], 0x4 | 0x1 | 0x10 | if s < 4000 + n / 2 { 0 } else { 0x20 | 0x10 });
                } else if s >= 4000 && s < 4000 + n {
                    let clip = (4000 + n - s) as u32;
                    (start, cigar) = (3988, vec![(Op::SoftClip, clip), (Op::Match, 150 - clip)]);
                } else if s >= 4000 + n {
                    start = s as u64 - n as u64 - 12;
                }
                let bases = &hap[s..s + 150];
                // stored as sequenced: the mate on the forward strand means that this read is reverse
                let flip = flags & 4 != 0 && (flags & 0x20 == 0) != (flags & 0x10 != 0);
                r.push(Read { name: vec![i as u8, (i >> 8) as u8], flags, tid: 0, start, end: start + cigar.iter().filter(|c| c.0 == Op::Match).map(|c| c.1 as u64).sum::<u64>(), mapq: 60, cigar, mate_tid: 0, mate_start: 0, tlen: 0, seq: if flip { rc(bases) } else { bases.to_vec() }, qual: vec![35; 150] });
            }
            r.sort_by_key(|x| x.start);
            let (v, _) = chunk(&r, &seq, "chr1", 0, seq.len() as u64, &Library { median: 400.0, sd: 50.0 }, &mut |_, _, _, _| ());
            assert_eq!(v.len(), 1, "{n}: {v:?}");
            assert_eq!((v[0].kind, v[0].gt, v[0].open > 0), (Kind::Ins, (1, 1), n == 2000), "{n}: {v:?}");
            if n == 300 {
                assert_eq!(v[0].len, 312);
            }
        }
    }

    #[test]
    fn replaced_only_when_different() {
        let (a, b) = (dna(80, 3), dna(70, 4));
        assert!(replaced(Kind::Del, 0, 80, &b, &a));
        let mut c = a.clone();
        c[40] = if c[40] == b'A' { b'C' } else { b'A' };
        assert!(!replaced(Kind::Del, 0, 80, &c, &a));
        assert!(!replaced(Kind::Del, 0, 80, &b[..10], &a));
    }
}
