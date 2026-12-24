//! Key numbers of a run, counted while the records are written: `PREFIX.json`, schema
//! `genome.call.v1`. Variants count when FILTER is PASS; what a filter rejected is counted by its
//! name. Read depth per contig comes from the reads the caller fetched anyway (no duplicates,
//! mapping quality 30 or more, so that chrY of a female sample stays near 0), and the sex
//! chromosomes are read from it outside the pseudoautosomal regions.
use crate::caller::Call;
use serde_json::{Value, json};
use std::collections::BTreeMap;

pub const SCHEMA: &str = "genome.call.v1";
/// indel lengths are counted from -MAX_LEN to MAX_LEN, longer ones in the outermost bins
const MAX_LEN: i64 = 50;
const AF_BINS: usize = 20;

#[derive(Default, Clone)]
pub struct Contig {
    /// bases called, and those that are not N in the reference
    pub bases: u64,
    pub callable: u64,
    /// bases outside the pseudoautosomal regions (chrX, chrY) and aligned read bases on them
    pub cov_bases: u64,
    pub cov_sum: u64,
    pub reads: u64,
    pub snv: u64,
    pub indel: u64,
    pub het: u64,
    pub hom: u64,
    /// bases with too few reads to rule out a variant
    pub low: u64,
}

#[derive(Default)]
pub struct Stats {
    pub order: Vec<String>,
    pub contigs: BTreeMap<String, Contig>,
    pub records: u64,
    pub pass: u64,
    filters: BTreeMap<String, u64>,
    snv: Kind,
    ins: Kind,
    del: Kind,
    /// every site with a length change: insertions, deletions and those mixed in `other`
    indel: Kind,
    /// two alleles that differ in kind, and substitutions of several bases
    other: Kind,
    multiallelic: u64,
    /// passed, but marked UNSURE: SNVs, everything else
    unsure: (u64, u64),
    ts: u64,
    tv: u64,
    lengths: BTreeMap<i64, u64>,
    af: [u64; AF_BINS],
    gq: [u64; 10],
}

#[derive(Default, Clone, Copy)]
struct Kind {
    n: u64,
    het: u64,
    hom: u64,
}

impl Kind {
    fn add(&mut self, het: bool) {
        self.n += 1;
        if het {
            self.het += 1;
        } else {
            self.hom += 1;
        }
    }
    fn json(&self) -> Value {
        json!({"n": self.n, "het": self.het, "hom": self.hom})
    }
}

fn transition(a: u8, b: u8) -> bool {
    matches!((a, b), (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C'))
}

pub fn ratio(a: u64, b: u64) -> Option<f64> {
    (b > 0).then(|| (a as f64 / b as f64 * 1000.0).round() / 1000.0)
}

impl Stats {
    pub fn new(regions: &[(String, u64, u64)]) -> Stats {
        let mut s = Stats::default();
        for r in regions {
            if !s.order.contains(&r.0) {
                s.order.push(r.0.clone());
            }
            s.contigs.entry(r.0.clone()).or_default().bases += r.2 - r.1;
        }
        s
    }

    pub fn coverage(&mut self, chrom: &str, c: &Contig) {
        let t = self.contigs.entry(chrom.to_string()).or_default();
        t.callable += c.callable;
        t.cov_bases += c.cov_bases;
        t.cov_sum += c.cov_sum;
        t.reads += c.reads;
        t.low += c.low;
    }

    /// `low_depth` of PREFIX.json; `limit` 0: not looked at
    pub fn low_depth(&self, limit: u32, file: &str) -> Value {
        if limit == 0 {
            return Value::Null;
        }
        let (low, all) = self.contigs.values().fold((0, 0), |a, c| (a.0 + c.low, a.1 + c.callable));
        json!({"below": limit, "bases": low, "percent": (all > 0).then(|| (low as f64 * 1e4 / all as f64).round() / 100.0), "bed": file})
    }

    pub fn record(&mut self, c: &Call) {
        self.records += 1;
        if c.filter != "PASS" {
            for f in c.filter.split(';') {
                *self.filters.entry(f.to_string()).or_default() += 1;
            }
            return;
        }
        self.pass += 1;
        let r = &c.allele.r#ref;
        let mut alts: Vec<&Vec<u8>> = vec![];
        for g in [c.gt.0, c.gt.1] {
            let a = match g {
                1 => Some(&c.allele.alt),
                2 => c.alt2.as_ref(),
                _ => None,
            };
            // "*": the other allele deletes this place; it is counted at its own record
            if let Some(a) = a.filter(|a| a.as_slice() != b"*") {
                if !alts.contains(&a) {
                    alts.push(a);
                }
            }
        }
        if alts.is_empty() {
            return;
        }
        let het = c.gt.0 != c.gt.1;
        if alts.len() > 1 {
            self.multiallelic += 1;
        }
        if c.unsure() {
            if alts.iter().all(|a| a.len() == 1 && r.len() == 1) {
                self.unsure.0 += 1;
            } else {
                self.unsure.1 += 1;
            }
        }
        let ct = self.contigs.entry(c.chrom.clone()).or_default();
        if het {
            ct.het += 1;
        } else {
            ct.hom += 1;
        }
        self.gq[(c.gq as usize / 10).min(9)] += 1;
        let diff = |a: &Vec<u8>| a.len() as i64 - r.len() as i64;
        for a in &alts {
            if diff(a) != 0 {
                *self.lengths.entry(diff(a).clamp(-MAX_LEN, MAX_LEN)).or_default() += 1;
            } else if a.len() == 1 {
                if transition(r[0], a[0]) {
                    self.ts += 1;
                } else {
                    self.tv += 1;
                }
            }
        }
        if alts.iter().all(|a| a.len() == 1 && r.len() == 1) {
            ct.snv += 1;
            self.snv.add(het);
            let n = c.ad.0 + c.ad.1;
            if het && alts.len() == 1 && n > 0 {
                self.af[((c.ad.1 as usize * AF_BINS) / n as usize).min(AF_BINS - 1)] += 1;
            }
            return;
        }
        if alts.iter().any(|a| diff(a) != 0) {
            ct.indel += 1;
            self.indel.add(het);
        }
        if alts.iter().all(|a| diff(a) > 0) {
            self.ins.add(het);
        } else if alts.iter().all(|a| diff(a) < 0) {
            self.del.add(het);
        } else {
            self.other.add(het);
        }
    }

    pub fn depth(&self, name: &str) -> Option<f64> {
        let c = self.contigs.get(name)?;
        (c.cov_bases > 0).then_some(c.cov_sum as f64 / c.cov_bases as f64)
    }

    /// mean depth over the autosomes called
    pub fn autosomal_depth(&self) -> Option<f64> {
        let (mut s, mut b) = (0u64, 0u64);
        for (n, c) in &self.contigs {
            if n.strip_prefix("chr").unwrap_or(n).parse::<u32>().is_ok() {
                s += c.cov_sum;
                b += c.cov_bases;
            }
        }
        (b > 0).then_some(s as f64 / b as f64)
    }

    /// Sex chromosomes from the depth of X and Y relative to the autosomes. Needs at least 5 Mb of
    /// each, else "not_determined": a run on single regions says nothing about them.
    pub fn sex(&self) -> Value {
        let get = |n: &str| ["chr", ""].iter().find_map(|p| self.contigs.get(&format!("{p}{n}"))).filter(|c| c.cov_bases >= 5_000_000).map(|c| c.cov_sum as f64 / c.cov_bases as f64);
        let auto: u64 = self.contigs.iter().filter(|(n, _)| n.strip_prefix("chr").unwrap_or(n).parse::<u32>().is_ok()).map(|(_, c)| c.cov_bases).sum();
        let (Some(a), Some(x), Some(y)) = (self.autosomal_depth().filter(|a| *a > 0.0 && auto >= 5_000_000), get("X"), get("Y")) else {
            return json!({"call": "not_determined", "reason": "regions_too_small", "x_ratio": null, "y_ratio": null});
        };
        let (xr, yr) = (x / a, y / a);
        let r = |v: f64| (v * 1000.0).round() / 1000.0;
        let call = if xr > 0.8 && xr < 1.2 && yr < 0.1 {
            "XX"
        } else if xr > 0.4 && xr < 0.6 && yr > 0.3 && yr < 0.6 {
            "XY"
        } else {
            "unclear"
        };
        json!({"call": call, "reason": "depth_ratio", "x_ratio": r(xr), "y_ratio": r(yr)})
    }

    pub fn json(&self) -> Value {
        let r1 = |v: f64| (v * 10.0).round() / 10.0;
        let by: Vec<Value> = self
            .order
            .iter()
            .map(|n| {
                let c = &self.contigs[n];
                json!({"contig": n, "bases": c.bases, "callable": c.callable, "depth": self.depth(n).map(r1), "reads": c.reads, "snv": c.snv, "indel": c.indel, "het": c.het, "hom": c.hom})
            })
            .collect();
        json!({
            "records": self.records,
            "pass": self.pass,
            "filtered": self.records - self.pass,
            "filters": self.filters,
            "snv": self.snv.json(),
            "indel": self.indel.json(),
            "insertion": self.ins.json(),
            "deletion": self.del.json(),
            "other": self.other.json(),
            "multiallelic": self.multiallelic,
            "unsure": {"snv": self.unsure.0, "indel": self.unsure.1},
            "ts": self.ts, "tv": self.tv, "ts_tv": ratio(self.ts, self.tv),
            "het_hom": ratio(self.snv.het, self.snv.hom),
            "indel_het_hom": ratio(self.indel.het, self.indel.hom),
            "depth": self.autosomal_depth().map(r1),
            "sex": self.sex(),
            "contigs": by,
            "indel_lengths": self.lengths.iter().map(|(l, n)| json!([l, n])).collect::<Vec<_>>(),
            "het_snv_allele_fraction": {"bin": 1.0 / AF_BINS as f64, "counts": self.af},
            "genotype_quality": {"bin": 10, "counts": self.gq},
        })
    }
}

/// genome build of the reference by the length of chromosome 1
pub fn build(len: Option<u64>) -> &'static str {
    match len {
        Some(248_956_422) => "GRCh38",
        Some(249_250_621) => "GRCh37",
        Some(248_387_328) => "T2T-CHM13v2.0",
        _ => "unknown",
    }
}

/// pseudoautosomal regions (0-based, half-open) of chrX and chrY
pub fn par(build: &str, contig: &str) -> &'static [(u64, u64)] {
    match (build, contig.strip_prefix("chr").unwrap_or(contig)) {
        ("GRCh38", "X") => &[(10_000, 2_781_479), (155_701_382, 156_030_895)],
        ("GRCh38", "Y") => &[(10_000, 2_781_479), (56_887_902, 57_217_415)],
        ("GRCh37", "X") => &[(60_000, 2_699_520), (154_931_043, 155_260_560)],
        ("GRCh37", "Y") => &[(10_000, 2_649_520), (59_034_049, 59_363_566)],
        _ => &[],
    }
}

/// reference bases and read depth of one chunk `s..e`; a chunk that touches a pseudoautosomal
/// region gives no depth
pub fn chunk(seq: &[u8], s: u64, e: u64, par: &[(u64, u64)]) -> Contig {
    let callable = seq[s as usize..e as usize].iter().filter(|b| **b != b'N').count() as u64;
    let mut c = Contig { callable, ..Contig::default() };
    if !par.iter().any(|p| s < p.1 && p.0 < e) {
        c.cov_bases = callable;
    }
    c
}

/// counts one read of the chunk, before any thinning
pub fn read(c: &mut Contig, r: &crate::reads::Read, s: u64, e: u64) {
    c.reads += (r.start >= s && r.start < e && r.flags & 0x904 == 0) as u64;
    // secondary, supplementary, unmapped, failed and duplicate records do not count
    if c.cov_bases > 0 && r.flags & 0xF04 == 0 && r.mapq >= 30 {
        c.cov_sum += r.end.min(e).saturating_sub(r.start.max(s));
    }
}

/// Reads over each base of one chunk `s..e`, as the caller may use them (mapping quality `mapq` or
/// more, no duplicates), and from them the places with too few reads to rule out a variant.
/// Without this list a gap in the data looks like "no variant here": in chr14 of HG006 (30x) 64 %
/// of the missed SNVs lie on the 4 % of the bases with fewer than 10 reads.
pub struct Low {
    s: u64,
    step: Vec<i32>,
    mapq: u8,
}

impl Low {
    pub fn new(s: u64, e: u64, mapq: u8) -> Low {
        Low { s, step: vec![0; (e - s) as usize + 1], mapq }
    }
    pub fn read(&mut self, r: &crate::reads::Read) {
        let e = self.s + self.step.len() as u64 - 1;
        let (a, b) = (r.start.max(self.s), r.end.min(e));
        if r.flags & 0xF04 == 0 && r.mapq >= self.mapq && a < b {
            self.step[(a - self.s) as usize] += 1;
            self.step[(b - self.s) as usize] -= 1;
        }
    }
    /// stretches with fewer reads than `limit` says for the base, without N: start, end, fewest reads
    pub fn stretches(&self, seq: &[u8], limit: &impl Fn(u64) -> u32) -> Vec<(u64, u64, u32)> {
        let mut v: Vec<(u64, u64, u32)> = vec![];
        let mut n = 0i32;
        for (i, d) in self.step[..self.step.len() - 1].iter().enumerate() {
            n += d;
            let (p, k) = (self.s + i as u64, n as u32);
            if k >= limit(p) || seq[p as usize].eq_ignore_ascii_case(&b'N') {
                continue;
            }
            match v.last_mut() {
                Some(l) if l.1 == p => (l.1, l.2) = (p + 1, l.2.min(k)),
                _ => v.push((p, p + 1, k)),
            }
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::caller::Allele;

    #[test]
    fn stretches_with_few_reads() {
        let read = |start, end, flags, mapq| crate::reads::Read { name: vec![], flags, tid: 0, start, end, mapq, cigar: vec![], mate_tid: 0, mate_start: 0, tlen: 0, seq: vec![], qual: vec![] };
        let mut l = Low::new(10, 30, 5);
        // over the left border, inside, over the right border; a duplicate and an unclear read do not count
        for r in [read(0, 15, 0, 60), read(12, 20, 0, 60), read(25, 40, 0, 5), read(10, 30, 0x400, 60), read(10, 30, 0, 4)] {
            l.read(&r);
        }
        let mut seq = vec![b'A'; 50];
        seq[22] = b'N';
        assert_eq!(l.stretches(&seq, &|_| 1), [(20, 22, 0), (23, 25, 0)]);
        assert_eq!(l.stretches(&seq, &|_| 2), [(10, 12, 1), (15, 22, 0), (23, 30, 0)]);
        assert_eq!(l.stretches(&seq, &|p| (p < 12) as u32 * 2), [(10, 12, 1)]);
    }

    fn call(r: &str, a: &str, a2: Option<&str>, gt: (u8, u8), filter: &str) -> Call {
        Call { chrom: "chr1".into(), allele: Allele { pos: 9, r#ref: r.into(), alt: a.into() }, alt2: a2.map(|x| x.into()), filter: filter.into(), fs: 0.0, sor: 0.0, qual: 50.0, gt, gq: 45, ad: (10, 10), dp: 20, conf: None, doubt: "", feat: vec![] }
    }

    #[test]
    fn counts_by_kind() {
        let mut s = Stats::new(&[("chr1".into(), 0, 1000)]);
        for c in [
            call("A", "G", None, (0, 1), "PASS"),
            call("A", "C", None, (1, 1), "PASS"),
            call("A", "C", None, (0, 1), "ML"),
            call("AT", "A", None, (0, 1), "PASS"),
            call("A", "AT", Some("ATT"), (1, 2), "PASS"),
            call("AT", "A", Some("ATT"), (1, 2), "PASS"),
            call("C", "T", Some("*"), (1, 2), "PASS"),
        ] {
            s.record(&c);
        }
        for (r, a, conf, filter) in [("A", "G", (0.9999, 0.98), "PASS"), ("A", "AT", (0.7, 0.9999), "PASS"), ("A", "G", (0.9999, 0.9999), "PASS"), ("A", "G", (0.2, 0.9999), "ML")] {
            let mut t = Stats::new(&[("chr1".into(), 0, 1000)]);
            t.record(&Call { conf: Some(conf), ..call(r, a, None, (0, 1), filter) });
            let want = (filter == "PASS" && conf.0.min(conf.1) < 0.995) as u64;
            assert_eq!(t.json()["unsure"], json!({"snv": if a.len() == 1 { want } else { 0 }, "indel": if a.len() == 1 { 0 } else { want }}));
        }
        let j = s.json();
        assert_eq!((j["records"].as_u64(), j["pass"].as_u64(), j["filters"]["ML"].as_u64()), (Some(7), Some(6), Some(1)));
        assert_eq!(j["snv"], json!({"n": 3, "het": 2, "hom": 1}));
        assert_eq!((j["ts"].as_u64(), j["tv"].as_u64()), (Some(2), Some(1)));
        assert_eq!((j["insertion"]["n"].as_u64(), j["deletion"]["n"].as_u64(), j["other"]["n"].as_u64()), (Some(1), Some(1), Some(1)));
        assert_eq!(j["multiallelic"], 2);
        assert_eq!(j["indel"]["n"], 3);
        assert_eq!(j["het_snv_allele_fraction"]["counts"][10], 2);
        assert_eq!(j["sex"]["call"], "not_determined");
    }

    #[test]
    fn sex_from_depth() {
        let mut s = Stats::new(&[("chr1".into(), 0, 1), ("chrX".into(), 0, 1), ("chrY".into(), 0, 1)]);
        let c = |d: u64| Contig { cov_bases: 10_000_000, cov_sum: d * 10_000_000, ..Contig::default() };
        s.coverage("chr1", &c(30));
        s.coverage("chrX", &c(15));
        s.coverage("chrY", &c(14));
        assert_eq!(s.sex()["call"], "XY");
        s.contigs.insert("chrX".into(), c(30));
        s.contigs.insert("chrY".into(), c(1));
        assert_eq!(s.sex()["call"], "XX");
    }
}
