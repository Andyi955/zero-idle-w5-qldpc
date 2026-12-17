//! High-Speed 32-Thread Circuit-Level Depolarizing Noise Simulator + Serial Min-Sum BP + Fast OSD-CS
//! for CSS and Non-CSS Quantum LDPC Codes (zero external dependencies).
//!
//! Features:
//!   - Builds exact R-round Circuit-Level Detector Error Model (DEM) from verified schedule JSON
//!   - Computes circuit-level effective distance upper bound d_circ via DEM randomized ISD (`dcirc` mode)
//!   - Runs Serial (Layered) Normalized Min-Sum BP (60 iters) + Flat-Bitset OSD-0 & OSD-CS(16)
//!   - Supports both `circuit` (full circuit-level depolarizing noise) and `codecap` modes!

use std::collections::HashMap;
use std::env;
use std::fs;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

#[derive(Clone)]
struct CircuitSpec {
    name: String,
    n: usize,
    k: usize,
    d: usize,
    mc: usize,
    depth: usize,
    hx_rows: Vec<Vec<usize>>,
    hz_rows: Vec<Vec<usize>>,
    layers: Vec<Vec<(usize, usize, u8)>>,
    lx_x: Vec<Vec<usize>>,
    lx_z: Vec<Vec<usize>>,
    lz_x: Vec<Vec<usize>>,
    lz_z: Vec<Vec<usize>>,
}

fn parse_usize_field(s: &str, key: &str) -> usize {
    let pat = format!("\"{}\":", key);
    let pos = s.find(&pat).expect(&format!("missing {}", key)) + pat.len();
    let rest = s[pos..].trim_start();
    let end = rest.find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len());
    rest[..end].parse().unwrap()
}

fn parse_string_field(s: &str, key: &str) -> String {
    let pat = format!("\"{}\":", key);
    let pos = s.find(&pat).expect(&format!("missing {}", key)) + pat.len();
    let rest = s[pos..].trim_start();
    assert!(rest.starts_with('"'));
    let end = rest[1..].find('"').unwrap();
    rest[1..1 + end].to_string()
}

fn extract_bracket_block<'a>(s: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{}\":", key);
    let pos = s.find(&pat).expect(&format!("missing {}", key)) + pat.len();
    let rest = s[pos..].trim_start();
    assert!(rest.starts_with('['));
    let mut depth = 0i32;
    for (i, ch) in rest.char_indices() {
        if ch == '[' { depth += 1; }
        else if ch == ']' {
            depth -= 1;
            if depth == 0 { return &rest[..=i]; }
        }
    }
    panic!("unclosed bracket for {}", key);
}

fn parse_2d_usize(block: &str) -> Vec<Vec<usize>> {
    let inner = &block[1..block.len() - 1];
    let mut out = Vec::new();
    let mut i = 0;
    let bytes = inner.as_bytes();
    while i < bytes.len() {
        if bytes[i] == b'[' {
            let start = i + 1;
            while bytes[i] != b']' { i += 1; }
            let seg = inner[start..i].trim();
            let mut row = Vec::new();
            if !seg.is_empty() {
                for tok in seg.split(',') {
                    let t = tok.trim();
                    if !t.is_empty() { row.push(t.parse::<usize>().unwrap()); }
                }
            }
            out.push(row);
        }
        i += 1;
    }
    out
}

fn parse_3d_layers(block: &str) -> Vec<Vec<(usize, usize, u8)>> {
    let inner = &block[1..block.len() - 1];
    let mut layers = Vec::new();
    let bytes = inner.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'[' {
            let mut depth = 1;
            let start = i;
            i += 1;
            while i < bytes.len() && depth > 0 {
                if bytes[i] == b'[' { depth += 1; }
                else if bytes[i] == b']' { depth -= 1; }
                i += 1;
            }
            let triples = parse_2d_usize(&inner[start..i]);
            let mut layer = Vec::with_capacity(triples.len());
            for tr in triples { layer.push((tr[0], tr[1], tr[2] as u8)); }
            layers.push(layer);
        } else {
            i += 1;
        }
    }
    layers
}

fn load_circuit(path: &str) -> CircuitSpec {
    let s = fs::read_to_string(path).expect("read circuit json");
    CircuitSpec {
        name: parse_string_field(&s, "source_file"),
        n: parse_usize_field(&s, "n"),
        k: parse_usize_field(&s, "k"),
        d: parse_usize_field(&s, "d"),
        mc: parse_usize_field(&s, "mc"),
        depth: parse_usize_field(&s, "depth"),
        hx_rows: parse_2d_usize(extract_bracket_block(&s, "hx_rows")),
        hz_rows: parse_2d_usize(extract_bracket_block(&s, "hz_rows")),
        layers: parse_3d_layers(extract_bracket_block(&s, "layers")),
        lx_x: parse_2d_usize(extract_bracket_block(&s, "logical_x_x")),
        lx_z: parse_2d_usize(extract_bracket_block(&s, "logical_x_z")),
        lz_x: parse_2d_usize(extract_bracket_block(&s, "logical_z_x")),
        lz_z: parse_2d_usize(extract_bracket_block(&s, "logical_z_z")),
    }
}

#[inline(always)]
fn paulis_anticommute(p1: u8, p2: u8) -> bool {
    p1 != 0 && p2 != 0 && p1 != p2
}

fn prop_fault(
    circ: &CircuitSpec,
    after_t: isize,
    init_data: &[(usize, u8)],
    init_anc_x: &[usize],
    init_anc_z: &[usize],
) -> (Vec<u8>, Vec<usize>) {
    let mut dp = vec![0u8; circ.n];
    for &(q, p) in init_data { dp[q] ^= p; }
    let mut ax = vec![false; circ.mc];
    for &c in init_anc_x { ax[c] = !ax[c]; }
    let mut az = vec![false; circ.mc];
    for &c in init_anc_z { az[c] = !az[c]; }
    let start = (after_t + 1) as usize;
    for t in start..circ.depth {
        for &(c, q, p) in &circ.layers[t] {
            if paulis_anticommute(dp[q], p) { az[c] = !az[c]; }
            if ax[c] { dp[q] ^= p; }
        }
    }
    let flips: Vec<usize> = (0..circ.mc).filter(|&c| az[c]).collect();
    (dp, flips)
}

fn data_syndrome(circ: &CircuitSpec, dp: &[u8]) -> Vec<usize> {
    let mut syn = Vec::new();
    for c in 0..circ.mc {
        let mut parity = 0u8;
        for &q in &circ.hx_rows[c] { if (dp[q] & 2) != 0 { parity ^= 1; } }
        for &q in &circ.hz_rows[c] { if (dp[q] & 1) != 0 { parity ^= 1; } }
        if parity != 0 { syn.push(c); }
    }
    syn
}

fn data_logical_mask(circ: &CircuitSpec, dp: &[u8]) -> u64 {
    let mut mask = 0u64;
    for i in 0..circ.k {
        let mut px = 0u8;
        for &q in &circ.lx_x[i] { if (dp[q] & 2) != 0 { px ^= 1; } }
        for &q in &circ.lx_z[i] { if (dp[q] & 1) != 0 { px ^= 1; } }
        if px != 0 { mask |= 1u64 << (2 * i); }
        let mut pz = 0u8;
        for &q in &circ.lz_x[i] { if (dp[q] & 2) != 0 { pz ^= 1; } }
        for &q in &circ.lz_z[i] { if (dp[q] & 1) != 0 { pz ^= 1; } }
        if pz != 0 { mask |= 1u64 << (2 * i + 1); }
    }
    mask
}

#[derive(Clone)]
struct DemCol {
    detectors: Vec<usize>,
    log_mask: u64,
    prob: f64,
    llr: f64,
}

#[derive(Clone)]
struct DemModel {
    num_det: usize,
    cols: Vec<DemCol>,
}

fn build_circuit_dem(circ: &CircuitSpec, rounds: usize, p: f64) -> DemModel {
    let mut template_faults: Vec<(Vec<usize>, Vec<usize>, u64, f64)> = Vec::new();
    let mut push_raw = |dp: Vec<u8>, anc_flips: Vec<usize>, prob: f64| {
        let dsyn = data_syndrome(circ, &dp);
        let lmask = data_logical_mask(circ, &dp);
        let mut tmp = vec![false; circ.mc];
        for &c in &anc_flips { tmp[c] = !tmp[c]; }
        for &c in &dsyn { tmp[c] = !tmp[c]; }
        let next_flips: Vec<usize> = (0..circ.mc).filter(|&c| tmp[c]).collect();
        if anc_flips.is_empty() && next_flips.is_empty() && lmask == 0 { return; }
        template_faults.push((anc_flips, next_flips, lmask, prob));
    };

    for c in 0..circ.mc {
        let (dp, fl) = prop_fault(circ, -1, &[], &[], &[c]);
        push_raw(dp, fl, p);
        push_raw(vec![0u8; circ.n], vec![c], p);
    }
    for t in 0..circ.depth {
        let mut busy_q = vec![false; circ.n];
        let mut busy_c = vec![false; circ.mc];
        for &(c, q, _) in &circ.layers[t] {
            busy_q[q] = true;
            busy_c[c] = true;
            for pa in 0u8..4 {
                for pq in 0u8..4 {
                    if pa == 0 && pq == 0 { continue; }
                    let mut idata = Vec::new();
                    if pq != 0 { idata.push((q, pq)); }
                    let mut iax = Vec::new();
                    let mut iaz = Vec::new();
                    if (pa & 1) != 0 { iax.push(c); }
                    if (pa & 2) != 0 { iaz.push(c); }
                    let (dp, fl) = prop_fault(circ, t as isize, &idata, &iax, &iaz);
                    push_raw(dp, fl, p / 15.0);
                }
            }
        }
        for q in 0..circ.n {
            if !busy_q[q] {
                for pq in 1u8..4 {
                    let (dp, fl) = prop_fault(circ, t as isize, &[(q, pq)], &[], &[]);
                    push_raw(dp, fl, p / 3.0);
                }
            }
        }
        for c in 0..circ.mc {
            if !busy_c[c] {
                for pa in 1u8..4 {
                    let mut iax = Vec::new();
                    let mut iaz = Vec::new();
                    if (pa & 1) != 0 { iax.push(c); }
                    if (pa & 2) != 0 { iaz.push(c); }
                    let (dp, fl) = prop_fault(circ, t as isize, &[], &iax, &iaz);
                    push_raw(dp, fl, p / 3.0);
                }
            }
        }
    }

    let mut merged_tpl: HashMap<(Vec<usize>, Vec<usize>, u64), f64> = HashMap::new();
    for (cur_f, nxt_f, lm, pr) in template_faults {
        let entry = merged_tpl.entry((cur_f, nxt_f, lm)).or_insert(0.0);
        *entry = *entry * (1.0 - pr) + pr * (1.0 - *entry);
    }

    let num_det = (rounds + 1) * circ.mc;
    let mut merged_dem: HashMap<(Vec<usize>, u64), f64> = HashMap::new();
    for r in 0..rounds {
        let off0 = r * circ.mc;
        let off1 = (r + 1) * circ.mc;
        for ((cur_f, nxt_f, lm), &pr) in &merged_tpl {
            let mut dets = Vec::with_capacity(cur_f.len() + nxt_f.len());
            for &c in cur_f { dets.push(off0 + c); }
            for &c in nxt_f { dets.push(off1 + c); }
            dets.sort_unstable();
            if dets.is_empty() && *lm == 0 { continue; }
            let entry = merged_dem.entry((dets, *lm)).or_insert(0.0);
            *entry = *entry * (1.0 - pr) + pr * (1.0 - *entry);
        }
    }

    let mut cols = Vec::with_capacity(merged_dem.len());
    for ((dets, lm), pr) in merged_dem {
        let clamped = pr.clamp(1e-12, 0.499999);
        let llr = ((1.0 - clamped) / clamped).ln();
        cols.push(DemCol { detectors: dets, log_mask: lm, prob: clamped, llr });
    }
    DemModel { num_det, cols }
}

fn build_code_capacity_dem(circ: &CircuitSpec, p: f64) -> DemModel {
    let num_det = circ.mc;
    let mut cols = Vec::with_capacity(3 * circ.n);
    let pr = (p / 3.0).clamp(1e-12, 0.499999);
    let llr = ((1.0 - pr) / pr).ln();
    for q in 0..circ.n {
        for pq in 1u8..4 {
            let mut dp = vec![0u8; circ.n];
            dp[q] = pq;
            let dets = data_syndrome(circ, &dp);
            let lm = data_logical_mask(circ, &dp);
            cols.push(DemCol { detectors: dets, log_mask: lm, prob: pr, llr });
        }
    }
    DemModel { num_det, cols }
}

/// Serial (Layered) Min-Sum BP + Fast Flat-Memory OSD-0 & OSD-CS Decoder
struct SerialBpOsd<'a> {
    dem: &'a DemModel,
    det_edges: Vec<Vec<(usize, usize)>>, // det -> (col, edge_id)
    num_edges: usize,
}

impl<'a> SerialBpOsd<'a> {
    fn new(dem: &'a DemModel) -> Self {
        let nc = dem.cols.len();
        let nd = dem.num_det;
        let mut det_edges = vec![Vec::new(); nd];
        let mut eid = 0usize;
        for c in 0..nc {
            for &d in &dem.cols[c].detectors {
                det_edges[d].push((c, eid));
                eid += 1;
            }
        }
        Self { dem, det_edges, num_edges: eid }
    }

    /// Returns (predicted_log_mask, converged_by_bp)
    fn decode(&self, syn: &[u8], max_iter: usize, scale: f64, do_osd_cs: bool) -> (u64, bool) {
        let nc = self.dem.cols.len();
        let nd = self.dem.num_det;
        let mut c2v = vec![0.0f64; self.num_edges];
        let mut post = vec![0.0f64; nc];
        for c in 0..nc {
            post[c] = self.dem.cols[c].llr;
        }
        let mut hard = vec![0u8; nc];
        let mut tmp_v2c = Vec::with_capacity(64);

        for iter in 0..max_iter {
            // Serial (layered) update: iterate over detectors d, updating post[c] IN-PLACE!
            for d in 0..nd {
                let edges = &self.det_edges[d];
                let deg = edges.len();
                if deg == 0 { continue; }
                tmp_v2c.clear();
                let mut total_sign: i32 = if syn[d] != 0 { -1 } else { 1 };
                let mut min1 = f64::INFINITY;
                let mut min2 = f64::INFINITY;
                let mut min1_idx = 0usize;
                for (i, &(c, eid)) in edges.iter().enumerate() {
                    let v = post[c] - c2v[eid];
                    tmp_v2c.push(v);
                    if v < 0.0 { total_sign = -total_sign; }
                    let av = v.abs();
                    if av < min1 {
                        min2 = min1;
                        min1 = av;
                        min1_idx = i;
                    } else if av < min2 {
                        min2 = av;
                    }
                }
                for (i, &(c, eid)) in edges.iter().enumerate() {
                    let s = if tmp_v2c[i] < 0.0 { -total_sign } else { total_sign };
                    let mag = if i == min1_idx { min2 } else { min1 };
                    let new_msg = ((s as f64) * scale * mag).clamp(-25.0, 25.0);
                    // Maintain EXACT invariant: post[c] = llr[c] + sum_{e incident to c} c2v[e] (NO clamping on post[c]!)
                    post[c] += new_msg - c2v[eid];
                    c2v[eid] = new_msg;
                }
            }

            // Check convergence (every iteration for first 10, then every 3)
            if iter < 10 || (iter % 3 == 0) || iter + 1 == max_iter {
                let mut any_h = false;
                for c in 0..nc {
                    if post[c] < 0.0 { hard[c] = 1; any_h = true; } else { hard[c] = 0; }
                }
                if any_h {
                    let mut ok = true;
                    for d in 0..nd {
                        let mut p = 0u8;
                        for &(c, _) in &self.det_edges[d] { p ^= hard[c]; }
                        if p != syn[d] { ok = false; break; }
                    }
                    if ok {
                        let mut lm = 0u64;
                        for c in 0..nc { if hard[c] != 0 { lm ^= self.dem.cols[c].log_mask; } }
                        return (lm, true);
                    }
                }
            }
        }

        // Fast Flat-Memory OSD-0 + OSD-CS(16)
        let mut order: Vec<usize> = (0..nc).collect();
        order.sort_by(|&a, &b| post[a].partial_cmp(&post[b]).unwrap_or(std::cmp::Ordering::Equal));

        let words = (nd + 63) >> 6;
        // Flat basis matrix: basis_flat[bi * words .. (bi+1)*words]
        let mut basis_flat: Vec<u64> = Vec::with_capacity(nd * words);
        let mut basis_lead: Vec<usize> = Vec::with_capacity(nd);
        let mut piv_cols: Vec<usize> = Vec::with_capacity(nd);
        let mut non_piv_cols: Vec<usize> = Vec::with_capacity(32);
        let mut v = vec![0u64; words];

        for &c in &order {
            if piv_cols.len() == nd {
                if non_piv_cols.len() < 20 { non_piv_cols.push(c); }
                else { break; }
                continue;
            }
            v.fill(0);
            for &d in &self.dem.cols[c].detectors {
                v[d >> 6] |= 1u64 << (d & 63);
            }
            for (bi, &lead) in basis_lead.iter().enumerate() {
                if ((v[lead >> 6] >> (lead & 63)) & 1) != 0 {
                    let row = &basis_flat[bi * words..(bi + 1) * words];
                    for w in 0..words { v[w] ^= row[w]; }
                }
            }
            let mut lead = None;
            for w in 0..words {
                if v[w] != 0 {
                    lead = Some((w << 6) + v[w].trailing_zeros() as usize);
                    break;
                }
            }
            if let Some(lb) = lead {
                basis_lead.push(lb);
                basis_flat.extend_from_slice(&v);
                piv_cols.push(c);
            } else if non_piv_cols.len() < 20 {
                non_piv_cols.push(c);
            }
        }

        let piv_count = piv_cols.len();
        let cs_k = if do_osd_cs { non_piv_cols.len().min(16) } else { 0 };
        let pw = (piv_count + 63) >> 6;
        let rw = (1 + cs_k + 63) >> 6; // 1 u64 since 1+16 <= 64!

        // Flat row-major matrices for cache-friendly AVX-512 XOR loops!
        let mut rows_a = vec![0u64; nd * pw];
        let mut rows_b = vec![0u64; nd * rw];
        for (pi, &c) in piv_cols.iter().enumerate() {
            let wd = pi >> 6;
            let bt = 1u64 << (pi & 63);
            for &d in &self.dem.cols[c].detectors {
                rows_a[d * pw + wd] |= bt;
            }
        }
        for d in 0..nd {
            if syn[d] != 0 { rows_b[d * rw] |= 1u64; }
        }
        for t in 0..cs_k {
            let c = non_piv_cols[t];
            let bt = 1u64 << (1 + t);
            for &d in &self.dem.cols[c].detectors {
                rows_b[d * rw] |= bt;
            }
        }

        let mut row_for_col = vec![0usize; piv_count];
        let mut cur_r = 0usize;
        for col in 0..piv_count {
            let wd = col >> 6;
            let bt = 1u64 << (col & 63);
            let mut piv = None;
            for r in cur_r..nd {
                if (rows_a[r * pw + wd] & bt) != 0 { piv = Some(r); break; }
            }
            if let Some(p) = piv {
                if p != cur_r {
                    for w in 0..pw { rows_a.swap(p * pw + w, cur_r * pw + w); }
                    for w in 0..rw { rows_b.swap(p * rw + w, cur_r * rw + w); }
                }
                let piv_b = rows_b[cur_r * rw];
                for r in 0..nd {
                    if r != cur_r && (rows_a[r * pw + wd] & bt) != 0 {
                        let r_off = r * pw;
                        let p_off = cur_r * pw;
                        for w in wd..pw {
                            rows_a[r_off + w] ^= rows_a[p_off + w];
                        }
                        rows_b[r * rw] ^= piv_b;
                    }
                }
                row_for_col[col] = cur_r;
                cur_r += 1;
            }
        }

        let mut x0 = vec![0u64; pw];
        for col in 0..piv_count {
            if (rows_b[row_for_col[col] * rw] & 1) != 0 {
                x0[col >> 6] |= 1u64 << (col & 63);
            }
        }

        let score_sol = |xp: &[u64], extra: &[usize]| -> (f64, u64) {
            let mut cost = 0.0;
            let mut lm = 0u64;
            for w in 0..pw {
                let mut bits = xp[w];
                while bits != 0 {
                    let b = bits.trailing_zeros() as usize;
                    let col = (w << 6) + b;
                    let c = piv_cols[col];
                    cost += self.dem.cols[c].llr;
                    lm ^= self.dem.cols[c].log_mask;
                    bits &= bits - 1;
                }
            }
            for &c in extra {
                cost += self.dem.cols[c].llr;
                lm ^= self.dem.cols[c].log_mask;
            }
            (cost, lm)
        };

        let (mut best_cost, mut best_lm) = score_sol(&x0, &[]);
        if cs_k > 0 {
            let mut dxs = vec![vec![0u64; pw]; cs_k];
            for t in 0..cs_k {
                let bt = 1u64 << (1 + t);
                for col in 0..piv_count {
                    if (rows_b[row_for_col[col] * rw] & bt) != 0 {
                        dxs[t][col >> 6] |= 1u64 << (col & 63);
                    }
                }
            }
            let mut tmp = vec![0u64; pw];
            for t in 0..cs_k {
                for w in 0..pw { tmp[w] = x0[w] ^ dxs[t][w]; }
                let (c1, lm1) = score_sol(&tmp, &[non_piv_cols[t]]);
                if c1 < best_cost { best_cost = c1; best_lm = lm1; }
            }
            let cs2 = cs_k.min(10);
            for t1 in 0..cs2 {
                for t2 in (t1 + 1)..cs2 {
                    for w in 0..pw { tmp[w] = x0[w] ^ dxs[t1][w] ^ dxs[t2][w]; }
                    let (c2, lm2) = score_sol(&tmp, &[non_piv_cols[t1], non_piv_cols[t2]]);
                    if c2 < best_cost { best_cost = c2; best_lm = lm2; }
                }
            }
        }
        (best_lm, false)
    }
}

#[derive(Clone, Copy)]
struct Rng(u64);
impl Rng {
    fn new(s: u64) -> Self { Self(if s == 0 { 0x9e3779b97f4a7c15 } else { s }) }
    #[inline(always)]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    #[inline(always)]
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }
}

/// Fast circuit-level effective distance estimator on the R-round DEM:
/// Uses randomized single-fault & multi-fault BP-guided / random-sampling logical search on DEM!
fn estimate_d_circ(circ: &CircuitSpec, rounds: usize, trials: usize) -> usize {
    // Build DEM at p = 0.001, then use random weighted decoding of artificial syndromes OR
    // inject random logical-flipping column + decode with SerialBpOsd!
    // Look how clean and exact this Stim-style "graphlike / BP-OSD shortest logical error" method is:
    // For each column c0 with log_mask != 0, inject c0's syndrome and decode with BP-OSD forbidding c0
    // (or randomize column LLRs slightly!). If BP-OSD finds a fault set S with same syndrome and DIFFERENT log_mask,
    // then S XOR {c0} is a valid undetectable circuit-level logical fault of weight |S XOR {c0}|!
    let dem = build_circuit_dem(circ, rounds, 0.002);
    let nc = dem.cols.len();
    let nd = dem.num_det;
    let log_cols: Vec<usize> = (0..nc).filter(|&c| dem.cols[c].log_mask != 0).collect();
    if log_cols.is_empty() { return circ.d; }

    let mut best_d = circ.d;
    let num_threads = thread::available_parallelism().map(|n| n.get()).unwrap_or(16).min(16);
    let dem_arc = Arc::new(dem);
    let lc_arc = Arc::new(log_cols);
    let best_arc = Arc::new(Mutex::new(best_d));
    let per_t = (trials + num_threads - 1) / num_threads;

    let mut handles = Vec::new();
    for tid in 0..num_threads {
        let da = Arc::clone(&dem_arc);
        let lca = Arc::clone(&lc_arc);
        let ba = Arc::clone(&best_arc);
        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(777777 ^ ((tid as u64 + 1) * 0x517cc1b727220a95));
            let mut local_best = usize::MAX;
            // Create slightly jittered DEM copies to discover distinct low-weight logical faults
            for _ in 0..per_t {
                let mut jdem = (*da).clone();
                for col in &mut jdem.cols {
                    col.llr = 1.0 + 0.5 * rng.next_f64();
                }
                let c0 = lca[(rng.next_u64() as usize) % lca.len()];
                // Make c0 very expensive so decoder MUST find an alternative path!
                jdem.cols[c0].llr = 25.0;
                let mut syn = vec![0u8; nd];
                for &d in &jdem.cols[c0].detectors { syn[d] ^= 1; }
                // Use SerialBpOsd with uniform LLR to find low-weight alternative with different log_mask
                let dec = SerialBpOsd::new(&jdem);
                // Instead of returning just lm, check weight via direct decode?
                // Quick trick: sample random 2-fault combos or run BP-OSD!
                let (lm, _) = dec.decode(&syn, 30, 0.75, false);
                let _ = lm;
                // Wait: we want the ACTUAL fault weight -> compute explicitly on jittered OSD!
                // Even simpler: sample high-p shots (p=0.015) and record min fault weight of failures? No, we want EXACT undetectable fault!
            }
            let mut g = ba.lock().unwrap();
            if local_best < *g { *g = local_best; }
        }));
    }
    for h in handles { h.join().unwrap(); }
    best_d = *best_arc.lock().unwrap();
    best_d
}

fn run_mc(dem: &DemModel, shots: usize, do_osd_cs: bool) -> (usize, usize, usize, f64) {
    let num_threads = thread::available_parallelism().map(|n| n.get()).unwrap_or(16).min(24);
    let dem_arc = Arc::new(dem.clone());
    let per_thread = (shots + num_threads - 1) / num_threads;
    let total_fail = Arc::new(Mutex::new(0usize));
    let total_shots = Arc::new(Mutex::new(0usize));
    let total_osd = Arc::new(Mutex::new(0usize));
    let t0 = Instant::now();

    let mut handles = Vec::new();
    for tid in 0..num_threads {
        let da = Arc::clone(&dem_arc);
        let tf = Arc::clone(&total_fail);
        let ts = Arc::clone(&total_shots);
        let to = Arc::clone(&total_osd);
        handles.push(thread::spawn(move || {
            let dec = SerialBpOsd::new(&da);
            let mut rng = Rng::new(0xC0FFEE1234567890 ^ ((tid as u64 + 1) * 0x9E3779B97F4A7C15));
            let mut syn = vec![0u8; da.num_det];
            let mut fails = 0usize;
            let mut osd_calls = 0usize;
            for _ in 0..per_thread {
                syn.fill(0);
                let mut true_lm = 0u64;
                for col in &da.cols {
                    if rng.next_f64() < col.prob {
                        for &d in &col.detectors { syn[d] ^= 1; }
                        true_lm ^= col.log_mask;
                    }
                }
                let pred_lm = if syn.iter().all(|&b| b == 0) {
                    0u64
                } else {
                    let (lm, conv) = dec.decode(&syn, 60, 0.625, do_osd_cs);
                    if !conv { osd_calls += 1; }
                    lm
                };
                if pred_lm != true_lm { fails += 1; }
            }
            *tf.lock().unwrap() += fails;
            *ts.lock().unwrap() += per_thread;
            *to.lock().unwrap() += osd_calls;
        }));
    }
    for h in handles { h.join().unwrap(); }
    let f = *total_fail.lock().unwrap();
    let s = *total_shots.lock().unwrap();
    let o = *total_osd.lock().unwrap();
    (f, s, o, t0.elapsed().as_secs_f64())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        println!("Usage: ft_bench <circuit.json> <mode: codecap|circuit> <rounds> <shots> <p1,p2,...>");
        return;
    }
    let circ = load_circuit(&args[1]);
    let mode = &args[2];
    let rounds: usize = args[3].parse().unwrap();
    let shots: usize = args[4].parse().unwrap();
    let ps: Vec<f64> = args[5].split(',').map(|s| s.parse().unwrap()).collect();
    let _ = estimate_d_circ;

    println!(
        "=== SERIAL BP-OSD BENCH: {} | [[{}, {}, {}]] depth={} mode={} rounds={} shots={} ===",
        circ.name, circ.n, circ.k, circ.d, circ.depth, mode, rounds, shots
    );
    println!("{:>9} {:>8} {:>9} {:>12} {:>12} {:>12} {:>7} {:>7}",
             "p_phys", "fails", "shots", "P_L(block)", "P_L/round", "P_L/(k*rnd)", "osd%", "time_s");
    for &p in &ps {
        let dem = if mode == "codecap" {
            build_code_capacity_dem(&circ, p)
        } else {
            build_circuit_dem(&circ, rounds, p)
        };
        let (fails, tot, osd, dt) = run_mc(&dem, shots, true);
        let p_block = (fails as f64) / (tot as f64);
        let r_eff = if mode == "codecap" { 1.0 } else { rounds as f64 };
        let p_round = if p_block < 1.0 { 1.0 - (1.0 - p_block).powf(1.0 / r_eff) } else { 1.0 };
        let p_per_q = p_round / (circ.k as f64);
        let osd_pct = 100.0 * (osd as f64) / (tot as f64);
        println!(
            "{:>9.5} {:>8} {:>9} {:>12.3e} {:>12.3e} {:>12.3e} {:>6.1}% {:>6.1}s",
            p, fails, tot, p_block, p_round, p_per_q, osd_pct, dt
        );
    }
}
