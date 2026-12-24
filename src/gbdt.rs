//! Gradient-boosted decision trees (logistic loss) for the learned call model: training in
//! call-wgs-validate, prediction in call-wgs. Histogram splits over per-feature quantile bins,
//! depth-limited trees, shrinkage. The model is plain text, one node per line, so it can be read
//! and checked by hand and compiled into the caller.

/// One tree node: an inner node splits on `x[feat] <= thr`, a leaf (feat == usize::MAX) holds a value.
#[derive(Clone, Debug, PartialEq)]
pub struct Node {
    pub feat: usize,
    pub thr: f32,
    pub left: usize,
    pub right: usize,
    pub value: f32,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    pub base: f32,
    pub trees: Vec<Vec<Node>>,
}

pub struct Settings {
    pub trees: usize,
    pub depth: usize,
    pub rate: f32,
    pub min_leaf: usize,
    pub lambda: f32,
    pub bins: usize,
}

pub const DEFAULT: Settings = Settings { trees: 300, depth: 5, rate: 0.08, min_leaf: 20, lambda: 1.0, bins: 64 };

impl Model {
    /// log-odds of the positive class
    pub fn margin(&self, x: &[f32]) -> f32 {
        let mut s = self.base;
        for t in &self.trees {
            let mut i = 0;
            loop {
                let n = &t[i];
                if n.feat == usize::MAX {
                    s += n.value;
                    break;
                }
                let v = x.get(n.feat).copied().unwrap_or(0.0);
                i = if v <= n.thr || v.is_nan() { n.left } else { n.right };
            }
        }
        s
    }

    pub fn prob(&self, x: &[f32]) -> f32 {
        1.0 / (1.0 + (-self.margin(x)).exp())
    }

    pub fn to_text(&self) -> String {
        let mut s = format!("gbdt 1\nbase {}\ntrees {}\n", self.base, self.trees.len());
        for t in &self.trees {
            s.push_str(&format!("tree {}\n", t.len()));
            for n in t {
                if n.feat == usize::MAX {
                    s.push_str(&format!("L {}\n", n.value));
                } else {
                    s.push_str(&format!("N {} {} {} {}\n", n.feat, n.thr, n.left, n.right));
                }
            }
        }
        s
    }

    pub fn from_text(s: &str) -> Result<Model, String> {
        let mut lines = s.lines();
        let mut next = || lines.next().ok_or_else(|| "Modell zu kurz".to_string());
        if next()? != "gbdt 1" {
            return Err("kein gbdt-1-Modell".into());
        }
        let base: f32 = next()?.strip_prefix("base ").ok_or("base fehlt")?.parse().map_err(|e| format!("{e}"))?;
        let nt: usize = next()?.strip_prefix("trees ").ok_or("trees fehlt")?.parse().map_err(|e| format!("{e}"))?;
        let mut trees = Vec::with_capacity(nt);
        for _ in 0..nt {
            let nn: usize = next()?.strip_prefix("tree ").ok_or("tree fehlt")?.parse().map_err(|e| format!("{e}"))?;
            let mut t = Vec::with_capacity(nn);
            for _ in 0..nn {
                let l = next()?;
                let f: Vec<&str> = l.split(' ').collect();
                let num = |i: usize| f.get(i).ok_or_else(|| format!("Zeile {l}")).cloned();
                match f[0] {
                    "L" => t.push(Node { feat: usize::MAX, thr: 0.0, left: 0, right: 0, value: num(1)?.parse().map_err(|e| format!("{e}"))? }),
                    "N" => t.push(Node {
                        feat: num(1)?.parse().map_err(|e| format!("{e}"))?,
                        thr: num(2)?.parse().map_err(|e| format!("{e}"))?,
                        left: num(3)?.parse().map_err(|e| format!("{e}"))?,
                        right: num(4)?.parse().map_err(|e| format!("{e}"))?,
                        value: 0.0,
                    }),
                    _ => return Err(format!("Zeile {l}")),
                }
            }
            trees.push(t);
        }
        Ok(Model { base, trees })
    }
}

/// one model whose margin is the mean of the margins of the given ones
pub fn mean(models: &[Model]) -> Model {
    let n = models.len() as f32;
    let mut out = Model { base: models.iter().map(|m| m.base).sum::<f32>() / n, trees: vec![] };
    for t in models.iter().flat_map(|m| &m.trees) {
        out.trees.push(t.iter().map(|x| Node { value: x.value / n, ..*x }).collect());
    }
    out
}

/// quantile bin edges per feature (at most `bins - 1` thresholds)
fn bin_edges(x: &[Vec<f32>], nf: usize, bins: usize) -> Vec<Vec<f32>> {
    (0..nf)
        .map(|f| {
            let mut v: Vec<f32> = x.iter().map(|r| r[f]).filter(|a| a.is_finite()).collect();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v.dedup();
            if v.len() <= bins {
                // thresholds halfway between neighbouring distinct values
                return v.windows(2).map(|w| (w[0] + w[1]) / 2.0).collect();
            }
            let mut e: Vec<f32> = (1..bins).map(|k| v[k * v.len() / bins]).collect();
            e.dedup();
            e
        })
        .collect()
}

pub fn train(x: &[Vec<f32>], y: &[f32], w: &[f32], st: &Settings) -> Model {
    let n = x.len();
    let nf = x.first().map(|r| r.len()).unwrap_or(0);
    let edges = bin_edges(x, nf, st.bins);
    // bin index of every value
    let bin: Vec<Vec<u8>> = x
        .iter()
        .map(|r| (0..nf).map(|f| edges[f].partition_point(|&t| t < r[f]) as u8).collect())
        .collect();
    let wsum: f32 = w.iter().sum();
    let pos: f32 = y.iter().zip(w).map(|(a, b)| a * b).sum();
    let p0 = (pos / wsum).clamp(1e-4, 1.0 - 1e-4);
    let base = (p0 / (1.0 - p0)).ln();
    let mut f = vec![base; n];
    let mut trees = vec![];
    for _ in 0..st.trees {
        let (g, h): (Vec<f32>, Vec<f32>) = (0..n)
            .map(|i| {
                let p = 1.0 / (1.0 + (-f[i]).exp());
                ((p - y[i]) * w[i], (p * (1.0 - p)).max(1e-6) * w[i])
            })
            .unzip();
        let mut nodes: Vec<Node> = vec![];
        let idx: Vec<usize> = (0..n).collect();
        grow(&mut nodes, idx, 0, &bin, &edges, &g, &h, st, nf);
        // update margins
        for i in 0..n {
            let mut k = 0;
            loop {
                let nd = &nodes[k];
                if nd.feat == usize::MAX {
                    f[i] += nd.value;
                    break;
                }
                k = if x[i][nd.feat] <= nd.thr || x[i][nd.feat].is_nan() { nd.left } else { nd.right };
            }
        }
        trees.push(nodes);
    }
    Model { base, trees }
}

#[allow(clippy::too_many_arguments)]
fn grow(nodes: &mut Vec<Node>, idx: Vec<usize>, depth: usize, bin: &[Vec<u8>], edges: &[Vec<f32>], g: &[f32], h: &[f32], st: &Settings, nf: usize) -> usize {
    let me = nodes.len();
    let (gs, hs): (f32, f32) = idx.iter().fold((0.0, 0.0), |a, &i| (a.0 + g[i], a.1 + h[i]));
    let leaf = -gs / (hs + st.lambda) * st.rate;
    nodes.push(Node { feat: usize::MAX, thr: 0.0, left: 0, right: 0, value: leaf });
    if depth >= st.depth || idx.len() < 2 * st.min_leaf {
        return me;
    }
    let score = |g: f32, h: f32| g * g / (h + st.lambda);
    let parent = score(gs, hs);
    let mut best: Option<(f32, usize, usize)> = None; // gain, feature, bin (left = bins <= b)
    for fe in 0..nf {
        let nb = edges[fe].len() + 1;
        if nb < 2 {
            continue;
        }
        let mut hg = vec![0f32; nb];
        let mut hh = vec![0f32; nb];
        let mut hc = vec![0usize; nb];
        for &i in &idx {
            let b = bin[i][fe] as usize;
            hg[b] += g[i];
            hh[b] += h[i];
            hc[b] += 1;
        }
        let (mut lg, mut lh, mut lc) = (0f32, 0f32, 0usize);
        for b in 0..nb - 1 {
            lg += hg[b];
            lh += hh[b];
            lc += hc[b];
            let rc = idx.len() - lc;
            if lc < st.min_leaf || rc < st.min_leaf {
                continue;
            }
            let gain = score(lg, lh) + score(gs - lg, hs - lh) - parent;
            if gain > 1e-6 && best.is_none_or(|x| gain > x.0) {
                best = Some((gain, fe, b));
            }
        }
    }
    let Some((_, fe, b)) = best else { return me };
    let thr = edges[fe][b];
    let (l, r): (Vec<usize>, Vec<usize>) = idx.into_iter().partition(|&i| bin[i][fe] as usize <= b);
    let li = grow(nodes, l, depth + 1, bin, edges, g, h, st, nf);
    let ri = grow(nodes, r, depth + 1, bin, edges, g, h, st, nf);
    nodes[me] = Node { feat: fe, thr, left: li, right: ri, value: 0.0 };
    me
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn learns_a_threshold_and_round_trips_as_text() {
        let x: Vec<Vec<f32>> = (0..400).map(|i| vec![i as f32, (i % 7) as f32]).collect();
        let y: Vec<f32> = (0..400).map(|i| if i >= 200 { 1.0 } else { 0.0 }).collect();
        let w = vec![1.0; 400];
        let m = train(&x, &y, &w, &Settings { trees: 50, ..DEFAULT });
        assert!(m.prob(&[350.0, 0.0]) > 0.9);
        assert!(m.prob(&[50.0, 0.0]) < 0.1);
        let back = Model::from_text(&m.to_text()).unwrap();
        assert_eq!(back.margin(&[350.0, 1.0]), m.margin(&[350.0, 1.0]));
    }

    #[test]
    fn mean_of_models_has_the_mean_margin() {
        let x: Vec<Vec<f32>> = (0..400).map(|i| vec![i as f32]).collect();
        let fit = |c: usize| train(&x, &(0..400).map(|i| (i >= c) as u8 as f32).collect::<Vec<_>>(), &vec![1.0; 400], &Settings { trees: 20, ..DEFAULT });
        let (a, b) = (fit(100), fit(300));
        let m = mean(&[a.clone(), b.clone()]);
        assert_eq!(m.trees.len(), 40);
        for v in [50.0, 200.0, 350.0] {
            assert!((m.margin(&[v]) - (a.margin(&[v]) + b.margin(&[v])) / 2.0).abs() < 1e-4);
        }
    }
}
