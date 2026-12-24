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

/// An open alignment file with its index, for many region queries (one per worker thread).
pub struct Reader {
    rd: Rd,
    header: noodles::sam::Header,
    // CALLWGS_GCIO_BAM=1: BAM records straight from gc-io (own BGZF inflate, no RecordBuf)
    gc: Option<gc_io::bam::IndexedReader<std::io::BufReader<std::fs::File>>>,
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

impl Reader {
    pub fn open(path: &str, reference: Option<&str>) -> io::Result<Reader> {
        let (rd, header) = open(path, reference)?;
        let gc = if *GCIO_BAM && !path.to_ascii_lowercase().ends_with(".cram") { Some(gc_io::bam::IndexedReader::open(path)?) } else { None };
        Ok(Reader { rd, header, gc })
    }

    /// Hand every record overlapping `chrom:start-end` (0-based, half-open) to `f`.
    pub fn fetch(&mut self, chrom: &str, start: u64, end: u64, f: &mut dyn FnMut(Read)) -> io::Result<u64> {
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
