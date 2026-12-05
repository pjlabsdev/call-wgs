//! Reference sequences from a FASTA file with its .fai index (samtools faidx layout). A whole
//! contig is read at once and kept in memory, upper case. Research use only.
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};

#[derive(Clone, Debug)]
pub struct FaiEntry {
    pub len: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_bytes: u64,
}

pub struct Fasta {
    path: String,
    pub order: Vec<String>,
    pub index: HashMap<String, FaiEntry>,
}

impl Fasta {
    pub fn open(path: &str) -> io::Result<Fasta> {
        let fai = format!("{path}.fai");
        let f = File::open(&fai).map_err(|e| io::Error::new(e.kind(), format!("{fai}: {e} (index the reference with `call-wgs faidx`)")))?;
        let mut order = vec![];
        let mut index = HashMap::new();
        for line in BufReader::new(f).lines() {
            let line = line?;
            let v: Vec<&str> = line.split('\t').collect();
            if v.len() < 5 {
                continue;
            }
            let num = |s: &str| s.parse::<u64>().map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("{fai}: {e}")));
            let e = FaiEntry { len: num(v[1])?, offset: num(v[2])?, line_bases: num(v[3])?, line_bytes: num(v[4])? };
            order.push(v[0].to_string());
            index.insert(v[0].to_string(), e);
        }
        Ok(Fasta { path: path.to_string(), order, index })
    }

    /// whole contig, upper case
    pub fn contig(&self, name: &str) -> io::Result<Vec<u8>> {
        let e = self.index.get(name).ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("contig {name} not in {}.fai", self.path)))?;
        let lines = e.len.div_ceil(e.line_bases.max(1));
        let bytes = e.len + lines * (e.line_bytes - e.line_bases);
        let mut f = File::open(&self.path)?;
        f.seek(SeekFrom::Start(e.offset))?;
        let mut raw = Vec::with_capacity(bytes as usize);
        f.take(bytes).read_to_end(&mut raw)?;
        let mut seq: Vec<u8> = raw.into_iter().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()).collect();
        seq.truncate(e.len as usize);
        if (seq.len() as u64) < e.len {
            return Err(io::Error::new(io::ErrorKind::UnexpectedEof, format!("{}: contig {name} shorter than its .fai entry", self.path)));
        }
        Ok(seq)
    }
}

/// Write `<path>.fai` for a plain FASTA file (equal line lengths within a contig, as samtools).
pub fn faidx(path: &str) -> io::Result<()> {
    use std::io::Write;
    let mut rd = BufReader::new(File::open(path)?);
    let mut out = vec![];
    let mut pos = 0u64;
    let mut line = Vec::new();
    let mut cur: Option<(String, u64, u64, u64, u64)> = None; // name, len, offset, line_bases, line_bytes
    loop {
        line.clear();
        let n = rd.read_until(b'\n', &mut line)? as u64;
        if n == 0 {
            break;
        }
        if line[0] == b'>' {
            if let Some(c) = cur.take() {
                out.push(c);
            }
            let name = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
            cur = Some((name, 0, pos + n, 0, 0));
        } else if let Some(c) = cur.as_mut() {
            let bases = line.iter().filter(|b| !b.is_ascii_whitespace()).count() as u64;
            if c.3 == 0 {
                c.3 = bases;
                c.4 = n;
            }
            c.1 += bases;
        }
        pos += n;
    }
    if let Some(c) = cur.take() {
        out.push(c);
    }
    let mut w = io::BufWriter::new(File::create(format!("{path}.fai"))?);
    for (name, len, off, lb, ly) in out {
        writeln!(w, "{name}\t{len}\t{off}\t{lb}\t{ly}")?;
    }
    Ok(())
}
