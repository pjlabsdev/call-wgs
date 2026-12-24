//! Alignment input: indexed BAM or CRAM, read per region through the index (no whole-file pass).
//! Every record is handed on as a `Read` with the fields the analyses need. Research use only.
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use std::io;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Match,     // M, =, X: consumes reference and read
    Ins,       // I
    Del,       // D
    Skip,      // N
    SoftClip,  // S
    HardClip,  // H
    Pad,       // P
}

#[derive(Clone, Debug)]
pub struct Read {
    pub name: Vec<u8>,
    pub flags: u16,
    pub tid: i32,
    pub start: u64, // 0-based alignment start
    pub end: u64,   // 0-based exclusive alignment end
    pub mapq: u8,
    pub cigar: Vec<(Op, u32)>,
    pub mate_tid: i32,
    pub mate_start: i64, // 0-based, -1 if none
    pub tlen: i64,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}


fn err<E: std::fmt::Display>(e: E) -> io::Error {
    io::Error::other(e.to_string())
}

fn convert(r: &RecordBuf, tid_of: &dyn Fn(Option<usize>) -> i32) -> Option<Read> {
    let start = r.alignment_start().map(|p| p.get() as u64 - 1);
    let cigar: Vec<(Op, u32)> = r
        .cigar()
        .as_ref()
        .iter()
        .map(|o| {
            let k = match o.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => Op::Match,
                Kind::Insertion => Op::Ins,
                Kind::Deletion => Op::Del,
                Kind::Skip => Op::Skip,
                Kind::SoftClip => Op::SoftClip,
                Kind::HardClip => Op::HardClip,
                Kind::Pad => Op::Pad,
            };
            (k, o.len() as u32)
        })
        .collect();
    let start = start?;
    let span: u64 = cigar.iter().filter(|(k, _)| matches!(k, Op::Match | Op::Del | Op::Skip)).map(|&(_, l)| l as u64).sum();
    Some(Read {
        name: r.name().map(|n| n.to_vec()).unwrap_or_default(),
        flags: u16::from(r.flags()),
        tid: tid_of(r.reference_sequence_id()),
        start,
        end: start + span,
        mapq: r.mapping_quality().map(|m| m.get()).unwrap_or(255),
        cigar,
        mate_tid: tid_of(r.mate_reference_sequence_id()),
        mate_start: r.mate_alignment_start().map(|p| p.get() as i64 - 1).unwrap_or(-1),
        tlen: r.template_length() as i64,
        seq: r.sequence().as_ref().to_vec(),
        qual: r.quality_scores().as_ref().to_vec(),
    })
}

/// Contig names and lengths from the header of an alignment file.
pub fn contigs(path: &str) -> io::Result<Vec<(String, u64)>> {
    let mut out = vec![];
    with_reader(path, None, &mut |hdr, _| {
        out = hdr.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get() as u64)).collect();
        Ok(false)
    })?;
    Ok(out)
}

/// Raw header text (for @RG and @PG).
pub fn header_text(path: &str) -> io::Result<String> {
    let mut text = String::new();
    with_reader(path, None, &mut |hdr, _| {
        let mut w = noodles::sam::io::Writer::new(Vec::new());
        w.write_header(hdr)?;
        text = String::from_utf8_lossy(&w.into_inner()).into_owned();
        Ok(false)
    })?;
    Ok(text)
}

pub enum Rd {
    Bam(noodles::bam::io::Reader<noodles::bgzf::io::Reader<std::fs::File>>, noodles::bam::Index),
    Cram(noodles::cram::io::Reader<std::fs::File>, noodles::cram::crai::Index),
}

/// is there an index next to the file, under any of the usual names?
pub fn has_index(path: &str) -> bool {
    let cut = path.rsplit_once('.').map(|x| x.0).unwrap_or(path);
    [format!("{path}.bai"), format!("{cut}.bai"), format!("{path}.csi"), format!("{path}.crai")].iter().any(|p| std::path::Path::new(p).is_file())
}

/// Reference sequences for CRAM, shared by all worker threads: one copy of each contig in work.
/// One repository per thread held every contig once per thread.
static REPO: std::sync::OnceLock<noodles::fasta::Repository> = std::sync::OnceLock::new();

/// drop the reference sequences of finished contigs (they are read again if needed)
pub fn forget_references() {
    if let Some(r) = REPO.get() {
        r.clear();
    }
}

fn open(path: &str, reference: Option<&str>) -> io::Result<(Rd, noodles::sam::Header)> {
    if path.to_ascii_lowercase().ends_with(".cram") {
        use noodles::{cram, fasta};
        let repo = match (reference, REPO.get()) {
            (Some(_), Some(r)) => r.clone(),
            (Some(src), None) => {
                let r = fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(
                    fasta::io::indexed_reader::Builder::default().build_from_path(src).map_err(err)?,
                ));
                REPO.get_or_init(|| r).clone()
            }
            (None, _) => fasta::Repository::default(),
        };
        let mut rd = cram::io::reader::Builder::default().set_reference_sequence_repository(repo).build_from_path(path)?;
        let header = rd.read_header()?;
        let index = cram::fs::read_associated_index(path)?;
        Ok((Rd::Cram(rd, index), header))
    } else {
        use noodles::bam;
        let mut rd = bam::io::reader::Builder.build_from_path(path)?;
        let header = rd.read_header()?;
        let index = bam::fs::read_associated_index(path)
            .or_else(|_| {
                let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
                bam::bai::fs::read(&alt).map(bam::Index::Bai)
            })
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("index .bam.bai/.bai/.csi needed next to {path}: {e}")))?;
        Ok((Rd::Bam(rd, index), header))
    }
}

fn with_reader(path: &str, reference: Option<&str>, f: &mut dyn FnMut(&noodles::sam::Header, &mut Rd) -> io::Result<bool>) -> io::Result<()> {
    let (mut rd, header) = open(path, reference)?;
    f(&header, &mut rd)?;
    Ok(())
}

static DOWNSAMPLE: std::sync::LazyLock<u64> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_DOWNSAMPLE").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// CALLWGS_DOWNSAMPLE=N: reads of one window, thinned while they arrive. Whenever they reach twice N
/// bases per reference base, half of the pairs go, chosen by their name, so mates stay together and
/// the shares of the alleles stay as they are. chrM of a 30x genome lies under 10,000 reads or more.
pub struct Thin {
    span: u64,
    bases: u64,
    bits: u32,
}

impl Thin {
    pub fn new(span: u64) -> Thin {
        Thin { span: span.max(1), bases: 0, bits: 0 }
    }
    fn keeps(&self, r: &Read) -> bool {
        // FNV-1a, then mixed: the low bits decide
        let h = r.name.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ *b as u64).wrapping_mul(0x100_0000_01b3));
        let h = (h ^ (h >> 31)).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32;
        h & ((1u64 << self.bits) - 1) == 0
    }
    pub fn push(&mut self, v: &mut Vec<Read>, r: Read) {
        if self.bits > 0 && !self.keeps(&r) {
            return;
        }
        self.bases += r.seq.len() as u64;
        v.push(r);
        while *DOWNSAMPLE > 0 && self.bits < 20 && self.bases > 2 * *DOWNSAMPLE * self.span {
            self.bits += 1;
            v.retain(|r| self.keeps(r));
            self.bases = v.iter().map(|r| r.seq.len() as u64).sum();
        }
    }
}

/// An open alignment file with its index, for many region queries (one per worker thread).
pub struct Reader {
    rd: Rd,
    header: noodles::sam::Header,
    // CALLWGS_GCIO_BAM=1: BAM records straight from gc-io (own BGZF inflate, no RecordBuf)
    gc: Option<gc_io::bam::IndexedReader<std::io::BufReader<std::fs::File>>>,
    path: String,
    reference: Option<String>,
    size: Option<u64>,
}

/// CALLWGS_READ_RETRY=N: after a read error, open the file again and go on at the same record, up to
/// N times. An external disk that drops out for some seconds ended a run of an hour.
static READ_RETRY: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_READ_RETRY").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// seconds to wait before the next try
const WAITS: [u64; 5] = [1, 2, 5, 10, 30];

/// Call `op(again, n)` until it works. `again`: open the file anew first; `n` counts the records
/// already handed on, which `op` must skip. An error of the system (disk) is tried `tries` times with
/// longer and longer waits. So is any other error while the file is `gone` (missing, or of another
/// size than at the start): a disk that drops out may show the end of the file instead of an error.
/// Damaged content is read twice more, after 5 and 10 s.
fn persist(place: &str, tries: usize, gone: &dyn Fn() -> bool, wait: &dyn Fn(u64), op: &mut dyn FnMut(bool, &mut u64) -> io::Result<()>) -> io::Result<u64> {
    let mut n = 0;
    let mut k = 0;
    loop {
        let Err(e) = op(k > 0, &mut n) else { return Ok(n) };
        let disk = e.raw_os_error().is_some() || gone();
        if k >= if disk { tries } else { tries.min(2) } {
            return Err(e);
        }
        let s = if disk { WAITS[k.min(WAITS.len() - 1)] } else { [5, 10][k.min(1)] };
        k += 1;
        crate::runlog::decision("read", place, "file opened again after a read error, going on at the same record", &e.to_string(), serde_json::json!({"try": k, "wait_s": s, "records": n}));
        wait(s);
    }
}

static GCIO_BAM: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::cfg::var("CALLWGS_GCIO_BAM").is_ok_and(|v| v == "1"));

fn convert_gc(b: &gc_io::bam::Record) -> Read {
    let cigar: Vec<(Op, u32)> = b
        .cigar()
        .map(|c| {
            let k = match c & 0xf {
                1 => Op::Ins,
                2 => Op::Del,
                3 => Op::Skip,
                4 => Op::SoftClip,
                5 => Op::HardClip,
                6 => Op::Pad,
                _ => Op::Match,
            };
            (k, c >> 4)
        })
        .collect();
    let start = b.pos() as u64;
    let span: u64 = cigar.iter().filter(|(k, _)| matches!(k, Op::Match | Op::Del | Op::Skip)).map(|&(_, l)| l as u64).sum();
    let q = b.qual();
    let name = b.read_name();
    Read {
        name: if name == b"*" { vec![] } else { name.to_vec() },
        flags: b.flag(),
        tid: b.ref_id(),
        start,
        end: start + span,
        mapq: b.mapq(),
        cigar,
        mate_tid: b.mate_ref_id(),
        mate_start: b.mate_pos(),
        tlen: b.tlen() as i64,
        seq: b.seq(),
        qual: if q.first() == Some(&0xff) { vec![] } else { q.to_vec() },
    }
}

fn size_of(path: &str) -> Option<u64> {
    std::fs::metadata(path).ok().map(|m| m.len())
}

impl Reader {
    pub fn open(path: &str, reference: Option<&str>) -> io::Result<Reader> {
        let (rd, header) = open(path, reference)?;
        let gc = if *GCIO_BAM && !path.to_ascii_lowercase().ends_with(".cram") { Some(gc_io::bam::IndexedReader::open(path)?) } else { None };
        Ok(Reader { rd, header, gc, path: path.to_string(), reference: reference.map(str::to_string), size: size_of(path) })
    }

    /// Hand every record overlapping `chrom:start-end` (0-based, half-open) to `f`.
    pub fn fetch(&mut self, chrom: &str, start: u64, end: u64, f: &mut dyn FnMut(Read)) -> io::Result<u64> {
        let (path, size) = (self.path.clone(), self.size);
        persist(&format!("{chrom}:{}-{end}", start + 1), *READ_RETRY, &|| size_of(&path) != size, &|s| std::thread::sleep(std::time::Duration::from_secs(s)), &mut |again, done| {
            if again {
                // the size stays that of the first time
                *self = Reader { size, ..Reader::open(&path, self.reference.as_deref())? };
            }
            let mut skip = *done;
            self.fetch_once(chrom, start, end, &mut |r| {
                if skip > 0 {
                    skip -= 1;
                } else {
                    *done += 1;
                    f(r);
                }
            })
            .map(|_| ())
        })
    }

    fn fetch_once(&mut self, chrom: &str, start: u64, end: u64, f: &mut dyn FnMut(Read)) -> io::Result<u64> {
        let tid_of = |id: Option<usize>| id.map(|i| i as i32).unwrap_or(-1);
        let region: noodles::core::Region = format!("{chrom}:{}-{}", start + 1, end.max(start + 1)).parse().map_err(err)?;
        let header = &self.header;
        let mut n = 0u64;
        if let Some(g) = &mut self.gc {
            let Some(tid) = g.header.ref_id(chrom) else { return Ok(0) };
            g.query(tid, start as i64, end.max(start + 1) as i64, |b| {
                if b.pos() >= 0 {
                    n += 1;
                    f(convert_gc(&b));
                }
                Ok(())
            })?;
            return Ok(n);
        }
        match &mut self.rd {
            Rd::Bam(rd, index) => {
                for r in rd.query(header, index, &region)?.records() {
                    let r = r?;
                    let buf = RecordBuf::try_from_alignment_record(header, &r)?;
                    if let Some(read) = convert(&buf, &tid_of) {
                        n += 1;
                        f(read);
                    }
                }
            }
            Rd::Cram(rd, index) => {
                for r in rd.query(header, index, &region)?.records() {
                    let r = r?;
                    let buf = RecordBuf::try_from_alignment_record(header, &r)?;
                    if let Some(read) = convert(&buf, &tid_of) {
                        n += 1;
                        f(read);
                    }
                }
            }
        }
        Ok(n)
    }
}

/// Mean depth of a sample (mapping quality 5 or more, no duplicates): the median over windows of
/// 1,000 bases at fixed places of the autosomes, whatever regions are called. Windows without reads
/// are left out (N, or a file cut to some chromosomes; then more windows on those it has).
/// X and Y the same way, at 60 places each between 3 and 150 (25) million bases, where neither has a
/// pseudoautosomal region, and with the empty windows; none when X has no reads at all.
#[derive(Clone, Copy, Debug, Default)]
pub struct Depth {
    pub auto: Option<f64>,
    /// standard deviation between the places of the autosomes, from the middle half of them
    pub spread: f64,
    pub x: Option<f64>,
    pub y: Option<f64>,
}

pub fn sample_depth(path: &str, reference: &str, contigs: &[(String, u64)]) -> io::Result<Depth> {
    use rayon::prelude::*;
    const WINDOWS: u64 = 200;
    const SPAN: u64 = 1000;
    let auto: Vec<(String, u64)> = contigs.iter().filter(|c| c.0.strip_prefix("chr").unwrap_or(&c.0).parse::<u32>().is_ok() && c.1 > SPAN).cloned().collect();
    let at = |places: &[(String, u64)]| -> io::Result<Vec<(String, f64)>> {
        places
            .par_chunks(25)
            .map(|p| {
                let mut r = Reader::open(path, Some(reference))?;
                p.iter()
                    .map(|(c, a)| {
                        let (a, b) = (*a, a + SPAN);
                        let mut n = 0;
                        r.fetch(c, a, b, &mut |x| {
                            if x.flags & 0xF04 == 0 && x.mapq >= 5 {
                                n += x.end.min(b).saturating_sub(x.start.max(a));
                            }
                        })?;
                        Ok((c.clone(), n as f64 / SPAN as f64))
                    })
                    .collect::<io::Result<Vec<_>>>()
            })
            .collect::<io::Result<Vec<_>>>()
            .map(|v| v.concat())
    };
    let median = |v: Vec<(String, f64)>| {
        let mut d: Vec<f64> = v.into_iter().map(|x| x.1).collect();
        d.sort_by(f64::total_cmp);
        d.get(d.len() / 2).copied()
    };
    let measure = |set: &[(String, u64)]| -> io::Result<Vec<(String, f64)>> {
        let total: u64 = set.iter().map(|c| c.1).sum();
        let places: Vec<(String, u64)> = (0..WINDOWS)
            .filter_map(|i| {
                let mut x = (2 * i + 1) * total / (2 * WINDOWS);
                for (n, l) in set {
                    if x < *l {
                        return Some((n.clone(), x.min(l - SPAN)));
                    }
                    x -= l;
                }
                None
            })
            .collect();
        Ok(at(&places)?.into_iter().filter(|x| x.1 > 0.0).collect())
    };
    let mut v = if auto.is_empty() { vec![] } else { measure(&auto)? };
    if !v.is_empty() && v.len() < WINDOWS as usize / 2 {
        let some: Vec<_> = auto.into_iter().filter(|c| v.iter().any(|x| x.0 == c.0)).collect();
        v = measure(&some)?;
    }
    let sex = |name: &str, to: u64| -> io::Result<Vec<(String, f64)>> {
        let Some(c) = contigs.iter().find(|c| c.0.strip_prefix("chr").unwrap_or(&c.0) == name && c.1 > to) else { return Ok(vec![]) };
        at(&(0..60).map(|i| (c.0.clone(), 3_000_000 + i * (to - 3_000_000) / 60)).collect::<Vec<_>>())
    };
    let (x, y) = (sex("X", 150_000_000)?, sex("Y", 25_000_000)?);
    let known = x.iter().any(|w| w.1 > 0.0);
    let mut d: Vec<f64> = v.iter().map(|x| x.1).collect();
    d.sort_by(f64::total_cmp);
    let spread = if d.is_empty() { 0.0 } else { (d[d.len() * 3 / 4] - d[d.len() / 4]) / 1.349 };
    Ok(Depth { auto: median(v), spread, x: median(x).filter(|_| known), y: median(y).filter(|_| known) })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thinning_keeps_pairs_together() {
        let read = |i: usize, flags: u16| Read { name: format!("r{i}").into_bytes(), flags, tid: 0, start: i as u64 % 1000, end: i as u64 % 1000 + 100, mapq: 60, cigar: vec![(Op::Match, 100)], mate_tid: 0, mate_start: 0, tlen: 300, seq: vec![b'A'; 100], qual: vec![30; 100] };
        // 20,000 pairs on 1000 bases: 4000x
        let mut t = Thin::new(1000);
        let mut v = vec![];
        for i in 0..20_000 {
            t.push(&mut v, read(i, 0x41));
            t.push(&mut v, read(i, 0x81));
        }
        let depth = v.len() / 10;
        assert!((150..=400).contains(&depth), "{depth}");
        let first: Vec<&Vec<u8>> = v.iter().filter(|r| r.flags & 0x40 != 0).map(|r| &r.name).collect();
        let second: Vec<&Vec<u8>> = v.iter().filter(|r| r.flags & 0x80 != 0).map(|r| &r.name).collect();
        assert_eq!(first, second);
        // an ordinary window stays whole
        let mut t = Thin::new(1000);
        let mut v = vec![];
        (0..300).for_each(|i| t.push(&mut v, read(i, 0x41)));
        assert_eq!(v.len(), 300);
    }

    /// the disk drops out twice, the second time while the file is opened again: every record once
    #[test]
    fn read_errors_go_on_at_the_same_record() {
        let disk = || Err(io::Error::from_raw_os_error(5));
        let run = |tries: usize, fails: &[u64], damaged: bool, gone: bool| {
            let (mut got, mut calls) = (vec![], 0);
            let waited = std::cell::RefCell::new(vec![]);
            let r = persist("chr1:1-100", tries, &|| gone, &|s| waited.borrow_mut().push(s), &mut |again, done| {
                calls += 1;
                assert_eq!(again, calls > 1);
                let stop = fails.get(calls - 1).copied().unwrap_or(u64::MAX);
                for i in *done..10 {
                    if i >= stop {
                        return if damaged { Err(io::Error::new(io::ErrorKind::InvalidData, "GCIO-B004: CRC32 wrong")) } else { disk() };
                    }
                    *done += 1;
                    got.push(i);
                }
                Ok(())
            });
            (r.map_err(|e| e.to_string().starts_with("GCIO")), got, waited.into_inner())
        };
        let all: Vec<u64> = (0..10).collect();
        assert_eq!(run(5, &[], false, false), (Ok(10), all.clone(), vec![]));
        assert_eq!(run(5, &[4, 0, 7], false, false), (Ok(10), all.clone(), vec![1, 2, 5]));
        assert_eq!(run(2, &[4, 0, 7], false, false), (Err(false), (0..7).collect(), vec![1, 2]));
        assert_eq!(run(0, &[4], false, false), (Err(false), (0..4).collect(), vec![]));
        // damaged content is read twice more, then reported
        assert_eq!(run(5, &[4, 4], true, false), (Ok(10), all.clone(), vec![5, 10]));
        assert_eq!(run(5, &[4, 4, 4], true, false), (Err(true), (0..4).collect(), vec![5, 10]));
        assert_eq!(run(0, &[4], true, false), (Err(true), (0..4).collect(), vec![]));
        // the same error while the file is missing or short: the disk is waited for
        assert_eq!(run(5, &[4, 4, 4], true, true), (Ok(10), all, vec![1, 2, 5]));
    }
}
