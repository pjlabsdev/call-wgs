//! Local de-novo assembly of a candidate window, after GATK HaplotypeCaller: a de Bruijn graph of
//! the reference window and the read k-mers (bases >= Q10), edges seen in fewer than 2 reads
//! removed, the best paths from the first to the last reference k-mer as haplotypes, each aligned
//! back to the reference (Smith-Waterman parameters of GATK) to give its variant events. It finds
//! complex alleles that the read aligner placed differently. Research use only.
use std::collections::{HashMap as StdMap, HashSet as StdSet};
use std::hash::{BuildHasherDefault, Hasher};

/// Multiply-rotate hasher for k-mer slices and node pairs: several times faster than SipHash and the
/// same in every run (the standard hasher is seeded at random, which made the order of graph edges,
/// and so the order of equally scored paths, differ from run to run).
#[derive(Default)]
pub struct FastHasher(u64);

impl Hasher for FastHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        let mut ch = bytes.chunks_exact(8);
        for c in &mut ch {
            self.add(u64::from_le_bytes(c.try_into().unwrap()));
        }
        let r = ch.remainder();
        if !r.is_empty() {
            let mut b = [0u8; 8];
            b[..r.len()].copy_from_slice(r);
            self.add(u64::from_le_bytes(b));
        }
    }
    fn write_u64(&mut self, x: u64) {
        self.add(x);
    }
    fn write_usize(&mut self, x: usize) {
        self.add(x as u64);
    }
}

impl FastHasher {
    #[inline]
    fn add(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
}

type HashMap<K, V> = StdMap<K, V, BuildHasherDefault<FastHasher>>;
type HashSet<K> = StdSet<K, BuildHasherDefault<FastHasher>>;

pub struct Settings {
    pub kmers: &'static [usize],
    pub min_base_q: u8,
    pub min_support: u32,
    pub max_haplotypes: usize,
}

pub const DEFAULT: Settings = Settings { kmers: &[25, 35, 45, 55], min_base_q: 10, min_support: 2, max_haplotypes: 32 };
pub const MORE_K: Settings = Settings { kmers: &[25, 35, 45, 55, 65, 75, 85], ..DEFAULT };

/// haplotype sequences of the window (the reference first), or only the reference when no k gives
/// an acyclic graph with unique reference k-mers
pub fn assemble<'a>(refw: &'a [u8], reads: &[(&'a [u8], &'a [u8])], st: &Settings) -> Vec<Vec<u8>> {
    for &k in st.kmers {
        if refw.len() < k + 2 {
            break;
        }
        if let Some(h) = assemble_k(refw, reads, k, st) {
            return h;
        }
    }
    vec![refw.to_vec()]
}

fn node<'a>(s: &'a [u8], id: &mut HashMap<&'a [u8], usize>, kmer: &mut Vec<&'a [u8]>) -> usize {
    *id.entry(s).or_insert_with(|| {
        kmer.push(s);
        kmer.len() - 1
    })
}

fn assemble_k<'a>(refw: &'a [u8], reads: &[(&'a [u8], &'a [u8])], k: usize, st: &Settings) -> Option<Vec<Vec<u8>>> {
    let mut id: HashMap<&'a [u8], usize> = HashMap::default();
    let mut kmer: Vec<&'a [u8]> = vec![];
    // reference path; its k-mers must be unique
    let mut ref_nodes = vec![];
    for i in 0..=refw.len() - k {
        let n = node(&refw[i..i + k], &mut id, &mut kmer);
        if ref_nodes.contains(&n) {
            return None;
        }
        ref_nodes.push(n);
    }
    let mut edges: HashMap<(usize, usize), u32> = HashMap::default();
    let ref_edges: HashSet<(usize, usize)> = ref_nodes.windows(2).map(|w| (w[0], w[1])).collect();
    for e in &ref_edges {
        edges.insert(*e, 0);
    }
    for (seq, qual) in reads {
        if seq.len() < k + 1 {
            continue;
        }
        let mut seen: HashSet<(usize, usize)> = HashSet::default();
        let (seq, qual): (&'a [u8], &'a [u8]) = (seq, qual);
        let mut prev: Option<usize> = None;
        let mut bad_until = 0usize; // first k-mer start that has no low-quality base or N
        for i in 0..seq.len() {
            if qual.get(i).is_some_and(|&q| q < st.min_base_q) || !matches!(seq[i], b'A' | b'C' | b'G' | b'T') {
                bad_until = i + 1;
            }
            if i + 1 < k {
                continue;
            }
            let s = i + 1 - k;
            if s < bad_until {
                prev = None;
                continue;
            }
            let n = node(&seq[s..=i], &mut id, &mut kmer);
            if let Some(p) = prev
                && seen.insert((p, n)) {
                    *edges.entry((p, n)).or_insert(0) += 1;
                }
            prev = Some(n);
        }
    }
    // prune weak non-reference edges
    edges.retain(|e, c| ref_edges.contains(e) || *c >= st.min_support);
    let nn = kmer.len();
    let mut out: Vec<Vec<(usize, u32)>> = vec![vec![]; nn];
    let mut inc: Vec<Vec<usize>> = vec![vec![]; nn];
    for (&(a, b), &c) in &edges {
        out[a].push((b, c));
        inc[b].push(a);
    }
    let (src, snk) = (ref_nodes[0], *ref_nodes.last().unwrap());
    // keep nodes reachable from the source and reaching the sink
    let reach = |start: usize, adj: &dyn Fn(usize) -> Vec<usize>| -> Vec<bool> {
        let mut seen = vec![false; nn];
        let mut st = vec![start];
        seen[start] = true;
        while let Some(x) = st.pop() {
            for y in adj(x) {
                if !seen[y] {
                    seen[y] = true;
                    st.push(y);
                }
            }
        }
        seen
    };
    let fwd = reach(src, &|x| out[x].iter().map(|e| e.0).collect());
    let bwd = reach(snk, &|x| inc[x].clone());
    let keep: Vec<bool> = (0..nn).map(|i| fwd[i] && bwd[i]).collect();
    for x in 0..nn {
        out[x].retain(|e| keep[e.0]);
        // edges in node order (nodes are numbered in the order their k-mers were met), so equally
        // scored paths come out in the same order in every run
        out[x].sort_unstable();
    }
    // cycles among the kept nodes: try a larger k
    let mut state = vec![0u8; nn];
    fn cyclic(x: usize, out: &[Vec<(usize, u32)>], keep: &[bool], state: &mut [u8]) -> bool {
        state[x] = 1;
        for &(y, _) in &out[x] {
            if !keep[y] {
                continue;
            }
            if state[y] == 1 || (state[y] == 0 && cyclic(y, out, keep, state)) {
                return true;
            }
        }
        state[x] = 2;
        false
    }
    if cyclic(src, &out, &keep, &mut state) {
        return None;
    }
    // best paths: score = sum of log(edge count / total outgoing count), reference edges count 1
    let w = |c: u32| (c.max(1)) as f64;
    let mut paths: Vec<(f64, Vec<usize>)> = vec![];
    let mut stack: Vec<(usize, Vec<usize>, f64)> = vec![(src, vec![src], 0.0)];
    let mut steps = 0usize;
    while let Some((x, path, score)) = stack.pop() {
        steps += 1;
        if steps > 200_000 {
            break;
        }
        if x == snk {
            paths.push((score, path));
            continue;
        }
        let tot: f64 = out[x].iter().map(|e| w(e.1)).sum();
        for &(y, c) in &out[x] {
            let mut p = path.clone();
            p.push(y);
            stack.push((y, p, score + (w(c) / tot).ln()));
        }
    }
    paths.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    let mut haps: Vec<Vec<u8>> = vec![refw.to_vec()];
    for (_, p) in paths {
        let mut s = kmer[p[0]].to_vec();
        for &n in &p[1..] {
            s.push(kmer[n][k - 1]);
        }
        if !haps.contains(&s) {
            haps.push(s);
        }
        if haps.len() > st.max_haplotypes {
            break;
        }
    }
    Some(haps)
}

/// events of a haplotype against the reference window: (offset in the window, REF, ALT) with an
/// anchor base for insertions and deletions; global alignment with affine gaps, GATK's
/// Smith-Waterman parameters (match 200, mismatch -150, gap open -260, extension -11)
pub fn events(refw: &[u8], hap: &[u8]) -> Vec<(usize, Vec<u8>, Vec<u8>)> {
    // CALLWGS_SW_BAND=B: the alignment first runs in a band of diagonals around the two ends
    // (B on either side); a traceback that touches the band's edge falls back to the full matrix,
    // so the result is that of the full alignment (byte-identical on chr20, see CHANGELOG)
    let b = *SW_BAND;
    if b > 0 {
        let (n, m) = (refw.len() as i64, hap.len() as i64);
        if let Some(ops) = sw_ops(refw, hap, (m - n).min(0) - b, (m - n).max(0) + b, Some(b)) {
            return ops_to_events(refw, hap, &ops);
        }
    }
    let ops = sw_ops(refw, hap, -(refw.len() as i64), hap.len() as i64, None).expect("full band");
    ops_to_events(refw, hap, &ops)
}

static SW_BAND: std::sync::LazyLock<i64> = std::sync::LazyLock::new(|| std::env::var("CALLWGS_SW_BAND").ok().and_then(|v| v.parse().ok()).unwrap_or(0));

/// global alignment operations (0 = M, 1 = D, 2 = I) within the diagonals dmin..=dmax (j - i);
/// with guard Some(B) (the band reaches B diagonals beyond both ends): None unless the result is
/// provably that of the full matrix
fn sw_ops(refw: &[u8], hap: &[u8], dmin: i64, dmax: i64, guard: Option<i64>) -> Option<Vec<u8>> {
    let (n, m) = (refw.len(), hap.len());
    const NEG: i32 = i32::MIN / 4;
    let (mat, mis, open, ext) = (200, -150, -260, -11);
    // states: 0 = M (match/mismatch), 1 = D (gap in the haplotype), 2 = I (gap in the reference)
    let w = m + 1;
    let idx = |i: usize, j: usize| i * w + j;
    let lo = |i: usize| (i as i64 + dmin).max(0) as usize;
    let hi = |i: usize| (i as i64 + dmax).min(m as i64) as usize;
    let best3 = |v: [i32; 3]| -> (i32, u8) {
        let mut b = 0;
        for s in 1..3 {
            if v[s] > v[b] {
                b = s;
            }
        }
        (v[b], b as u8)
    };
    // two score rows per state and one byte of back pointers per cell (2 bits per state): the same
    // recurrences and tie order as the full matrices, a fraction of the memory traffic
    let mut bp = vec![0u8; (n + 1) * w];
    let (mut p0, mut p1, mut p2) = (vec![NEG; w], vec![NEG; w], vec![NEG; w]);
    let (mut c0, mut c1, mut c2) = (vec![NEG; w], vec![NEG; w], vec![NEG; w]);
    for i in 0..=n {
        let (l, h) = (lo(i), hi(i));
        if l > 0 {
            // cells left of the band count as unreachable (the row buffers hold older rows)
            c0[l - 1] = NEG;
            c1[l - 1] = NEG;
            c2[l - 1] = NEG;
        }
        if i > 0 && h > hi(i - 1) {
            p0[h] = NEG;
            p1[h] = NEG;
            p2[h] = NEG;
        }
        for j in l..=h {
            let mut packed = 0u8;
            let (mut v0, mut v1, mut v2) = (NEG, NEG, NEG);
            if i == 0 && j == 0 {
                v0 = 0;
            } else {
                if i > 0 && j > 0 {
                    let sx = if refw[i - 1] == hap[j - 1] { mat } else { mis };
                    let (v, b) = best3([p0[j - 1], p1[j - 1], p2[j - 1]]);
                    v0 = v + sx;
                    packed |= b;
                }
                if i > 0 {
                    let (v, b) = best3([p0[j] + open, p1[j] + ext, p2[j] + open]);
                    v1 = v;
                    packed |= b << 2;
                }
                if j > 0 {
                    let (v, b) = best3([c0[j - 1] + open, c1[j - 1] + open, c2[j - 1] + ext]);
                    v2 = v;
                    packed |= b << 4;
                }
            }
            c0[j] = v0;
            c1[j] = v1;
            c2[j] = v2;
            bp[idx(i, j)] = packed;
        }
        if i == n {
            break;
        }
        std::mem::swap(&mut p0, &mut c0);
        std::mem::swap(&mut p1, &mut c1);
        std::mem::swap(&mut p2, &mut c2);
    }
    let (score, mut state) = best3([c0[m], c1[m], c2[m]]);
    // exactness of the band: every path that leaves it goes at least B+1 diagonals beyond both ends
    // and back, so it has at most min(n, m) - B - 1 matches and two gaps of B+1 bases or more in
    // all; when the band's best beats that bound, the full matrix has the same best path, with
    // the same choices at every cell (its values there equal the band's, out-of-band candidates
    // are worse)
    if let Some(b) = guard {
        let bound = mat as i64 * (n.min(m) as i64 - b - 1) + 2 * open as i64 + 2 * b * ext as i64;
        if (score as i64) <= bound {
            return None;
        }
    }
    let (mut i, mut j) = (n, m);
    let mut ops: Vec<u8> = vec![];
    while i > 0 || j > 0 {
        let prev = (bp[idx(i, j)] >> (2 * state)) & 3;
        ops.push(state);
        match state {
            0 => {
                i -= 1;
                j -= 1;
            }
            1 => i -= 1,
            _ => j -= 1,
        }
        state = prev;
    }
    ops.reverse();
    Some(ops)
}

fn ops_to_events(refw: &[u8], hap: &[u8], ops: &[u8]) -> Vec<(usize, Vec<u8>, Vec<u8>)> {
    let mut ev = vec![];
    let (mut ri, mut hj) = (0usize, 0usize);
    let mut k = 0;
    while k < ops.len() {
        match ops[k] {
            0 => {
                if refw[ri] != hap[hj] {
                    ev.push((ri, vec![refw[ri]], vec![hap[hj]]));
                }
                ri += 1;
                hj += 1;
                k += 1;
            }
            1 => {
                let mut l = 0;
                while k + l < ops.len() && ops[k + l] == 1 {
                    l += 1;
                }
                if ri > 0 {
                    ev.push((ri - 1, refw[ri - 1..ri + l].to_vec(), vec![refw[ri - 1]]));
                }
                ri += l;
                k += l;
            }
            _ => {
                let mut l = 0;
                while k + l < ops.len() && ops[k + l] == 2 {
                    l += 1;
                }
                if ri > 0 {
                    let mut alt = vec![refw[ri - 1]];
                    alt.extend(&hap[hj..hj + l]);
                    ev.push((ri - 1, vec![refw[ri - 1]], alt));
                }
                hj += l;
                k += l;
            }
        }
    }
    ev
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn banded_alignment_equals_full_or_falls_back() {
        // pseudo-random reference and haplotypes with SNVs and indels of 1..60 bases
        let mut x = 12345u64;
        let mut rnd = |k: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % k
        };
        let mut used = 0;
        for _ in 0..300 {
            let r: Vec<u8> = (0..300).map(|_| b"ACGT"[rnd(4) as usize]).collect();
            let mut h = r.clone();
            for _ in 0..rnd(4) {
                let p = rnd(h.len() as u64 - 70) as usize + 5;
                match rnd(3) {
                    0 => h[p] = b"ACGT"[rnd(4) as usize],
                    1 => {
                        let l = rnd(60) as usize + 1;
                        h.drain(p..p + l);
                    }
                    _ => {
                        let l = rnd(60) as usize + 1;
                        let ins: Vec<u8> = (0..l).map(|_| b"ACGT"[rnd(4) as usize]).collect();
                        h.splice(p..p, ins);
                    }
                }
            }
            let full = sw_ops(&r, &h, -(r.len() as i64), h.len() as i64, None).unwrap();
            let (n, m) = (r.len() as i64, h.len() as i64);
            for bw in [4, 8, 16, 32, 64] {
                if let Some(b) = sw_ops(&r, &h, (m - n).min(0) - bw, (m - n).max(0) + bw, Some(bw)) {
                    assert_eq!(b, full);
                    used += 1;
                }
            }
        }
        assert!(used > 1000, "{used}");
    }

    #[test]
    fn snv_and_deletion_events() {
        let r = b"ACGTACGTTAGCATCGATCGGATCCATGCAAGT";
        let mut h = r.to_vec();
        h[5] = b'T'; // C>T at offset 5
        h.drain(15..18); // delete 3 bases at offsets 15..18 (anchor 14)
        let e = events(r, &h);
        assert_eq!(e.len(), 2, "{e:?}");
        assert_eq!(e[0], (5, b"C".to_vec(), b"T".to_vec()));
        assert_eq!(e[1].0, 14);
        assert_eq!(e[1].1.len(), 4);
        assert_eq!(e[1].2.len(), 1);
    }

    #[test]
    fn assembles_a_read_supported_haplotype() {
        let r: Vec<u8> = b"TTGACCATGCAGTACGATCGATCGTAGCTAGCTAGGATCGATCGTTAGCATCGACTGACTAGCATCGATCAGCTAGGCATCGA".to_vec();
        let mut alt = r.clone();
        alt[40] = if r[40] == b'A' { b'C' } else { b'A' };
        let q = vec![30u8; alt.len()];
        let reads: Vec<(&[u8], &[u8])> = vec![(&alt[..], &q[..]), (&alt[..], &q[..]), (&alt[..], &q[..])];
        let h = assemble(&r, &reads, &DEFAULT);
        assert!(h.len() >= 2);
        assert!(h.iter().any(|x| x == &alt));
    }
}
