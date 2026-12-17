//! Engine V3:
//!   1. Hecke-Algebra Coset Lifted Codes (HC-2BGA CSS, HC-SGA Non-CSS, HC-LP-2x2, HC-LP-3x3)
//!      over non-normal subgroups of rich Non-Abelian groups including PSL(2,F7), SL(2,F5),
//!      S5, A5, GL(2,F3), SL(2,F3), S4, AGL(1,F8), AGL(1,F16), and products!
//!   2. Exact Divisor-Driven High-k Hash Enumeration over F_2[x]/(x^l - 1) for n = 2l <= 384!
//!   3. Large-block (n <= 384) High-k Evolutionary Search for LP-2x2, LP-3x3, 3B-MB, 2B-MB-S, NA-2BGA!

use crate::bitset::{Bits256, StabilizerCode, XorShift64};
use crate::constructions::*;
use crate::groups::FiniteGroup;
use crate::v2_search::{build_2b_mb_shift, build_3b_mb};
use std::collections::{HashMap, HashSet};
use std::fs;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

/// A Hecke Coset Space X = G / H (index m = [G:H]) with left G-action and commuting
/// Hecke double-coset matrices T_O (indexed by H-orbits on G/H).
#[derive(Clone)]
pub struct HeckeCosetSpace {
    pub name: String,
    pub g: FiniteGroup,
    pub m: usize,
    /// pi_inv[g * m + row] = col such that P(g)_{row, col} = 1, i.e., g * C_col = C_row
    pub pi_inv: Vec<usize>,
    /// Double-coset Hecke matrices: each entry is (degree, is_symmetric, transpose_idx, adj_rows)
    /// where adj_rows[r] is the list of columns c with (T_O)_{r, c} = 1.
    pub hecke_ops: Vec<HeckeOp>,
}

#[derive(Clone)]
pub struct HeckeOp {
    pub deg: usize,
    pub is_sym: bool,
    pub trans_idx: usize,
    pub adj: Vec<Vec<usize>>,
}

fn gen_sub(g: &FiniteGroup, gens: &[usize]) -> Vec<usize> {
    let mut in_h = vec![false; g.order];
    let mut elems = vec![0usize];
    in_h[0] = true;
    let mut head = 0;
    for &x in gens {
        if !in_h[x] { in_h[x] = true; elems.push(x); }
    }
    while head < elems.len() {
        let u = elems[head];
        head += 1;
        let len = elems.len();
        for i in 0..len {
            let v = elems[i];
            let p1 = g.m(u, v);
            if !in_h[p1] { in_h[p1] = true; elems.push(p1); }
            let p2 = g.m(v, u);
            if !in_h[p2] { in_h[p2] = true; elems.push(p2); }
        }
    }
    elems.sort_unstable();
    elems
}

fn is_normal(g: &FiniteGroup, sub: &[usize]) -> bool {
    let mut in_h = vec![false; g.order];
    for &h in sub { in_h[h] = true; }
    for x in 0..g.order {
        let xi = g.inv[x];
        for &h in sub {
            if !in_h[g.m(g.m(x, h), xi)] { return false; }
        }
    }
    true
}

impl HeckeCosetSpace {
    pub fn build(g: &FiniteGroup, sub: &[usize], label: &str) -> Option<Self> {
        let ord = g.order;
        let h_ord = sub.len();
        if h_ord <= 1 || h_ord >= ord || ord % h_ord != 0 { return None; }
        let m = ord / h_ord;
        if m < 12 || m > 384 { return None; }

        // Partition G into left cosets r_i * H
        let mut elem_to_coset = vec![usize::MAX; ord];
        let mut reps = Vec::with_capacity(m);
        for x in 0..ord {
            if elem_to_coset[x] == usize::MAX {
                let cid = reps.len();
                reps.push(x);
                for &h in sub {
                    elem_to_coset[g.m(x, h)] = cid;
                }
            }
        }
        assert_eq!(reps.len(), m);

        // pi_inv[a * m + row] = coset of a^{-1} * reps[row]
        let mut pi_inv = vec![0usize; ord * m];
        for a in 0..ord {
            let ainv = g.inv[a];
            for row in 0..m {
                pi_inv[a * m + row] = elem_to_coset[g.m(ainv, reps[row])];
            }
        }

        // Partition cosets 0..m into H-orbits (double cosets H * r_j * H)
        let mut visited = vec![false; m];
        let mut orbits: Vec<Vec<usize>> = Vec::new();
        for c in 0..m {
            if !visited[c] {
                let mut orb = Vec::new();
                for &h in sub {
                    let hc = elem_to_coset[g.m(h, reps[c])];
                    if !visited[hc] {
                        visited[hc] = true;
                        orb.push(hc);
                    }
                }
                orb.sort_unstable();
                orbits.push(orb);
            }
        }

        // Keep only small-degree orbits (deg <= 3) — identity orbit has deg=1 (reps[0]=0)
        let mut small_orbs: Vec<(usize, Vec<bool>)> = Vec::new();
        for orb in orbits {
            if orb.len() <= 3 {
                let mut in_dc = vec![false; ord];
                for &cid in &orb {
                    for &h in sub {
                        in_dc[g.m(reps[cid], h)] = true;
                    }
                }
                small_orbs.push((orb.len(), in_dc));
            }
        }
        if small_orbs.len() < 2 { return None; }

        // Build adjacency matrix for each small double coset
        let mut raw_ops: Vec<(usize, Vec<Vec<usize>>, Vec<bool>)> = Vec::new();
        for (deg, in_dc) in small_orbs {
            let mut adj = vec![Vec::with_capacity(deg); m];
            for i in 0..m {
                let ri_inv = g.inv[reps[i]];
                for j in 0..m {
                    if in_dc[g.m(ri_inv, reps[j])] {
                        adj[i].push(j);
                    }
                }
            }
            raw_ops.push((deg, adj, in_dc));
        }

        // Determine transpose indices
        let n_ops = raw_ops.len();
        let mut hecke_ops = Vec::with_capacity(n_ops);
        for idx in 0..n_ops {
            let (deg, ref adj, ref in_dc) = raw_ops[idx];
            // Inverse double coset: g^{-1} for g in in_dc
            let mut inv_dc = vec![false; ord];
            for x in 0..ord {
                if in_dc[x] { inv_dc[g.inv[x]] = true; }
            }
            let trans_idx = raw_ops.iter().position(|(_, _, dc)| dc == &inv_dc).unwrap_or(idx);
            hecke_ops.push(HeckeOp {
                deg,
                is_sym: trans_idx == idx,
                trans_idx,
                adj: adj.clone(),
            });
        }

        Some(Self {
            name: format!("{}/{}", g.name, label),
            g: g.clone(),
            m,
            pi_inv,
            hecke_ops,
        })
    }

    /// Build CSS Hecke-Coset 2-Block Code (HC-2BGA, n = 2*m):
    /// H_X = [P(a) | T_B],  H_Z = [T_B^T | P(bar(a))]
    pub fn build_hc_2bga(&self, a: &[usize], b_ops: &[usize]) -> StabilizerCode {
        let m = self.m;
        let n = 2 * m;
        let mut hx = vec![Bits256::zero(); n];
        let mut hz = vec![Bits256::zero(); n];
        let ab = self.g.alg_bar(a);
        for r in 0..m {
            for &x in a {
                hx[r].toggle(self.pi_inv[x * m + r]);
            }
            for &oid in b_ops {
                for &c in &self.hecke_ops[oid].adj[r] {
                    hx[r].toggle(m + c);
                }
                let tid = self.hecke_ops[oid].trans_idx;
                for &c in &self.hecke_ops[tid].adj[r] {
                    hz[m + r].toggle(c);
                }
            }
            for &x in &ab {
                hz[m + r].toggle(m + self.pi_inv[x * m + r]);
            }
        }
        StabilizerCode::new(n, hx, hz)
    }

    /// Build Non-CSS Hecke-Coset Symplectic Code (HC-SGA, n = m):
    /// H_X = P(a), H_Z = T_B where a = bar(a) and T_B = T_B^T!
    pub fn build_hc_sga(&self, a: &[usize], b_ops: &[usize]) -> StabilizerCode {
        let m = self.m;
        let mut hx = vec![Bits256::zero(); m];
        let mut hz = vec![Bits256::zero(); m];
        for r in 0..m {
            for &x in a {
                hx[r].toggle(self.pi_inv[x * m + r]);
            }
            for &oid in b_ops {
                for &c in &self.hecke_ops[oid].adj[r] {
                    hz[r].toggle(c);
                }
            }
        }
        StabilizerCode::new(m, hx, hz)
    }

    /// Build CSS Hecke-Coset Lifted Product LP-2x2 (n = 4*m) or LP-3x3 (n = 6*m)
    pub fn build_hc_lp(
        &self,
        ma: usize,
        na: usize,
        a: &[Vec<usize>],
        b_ops: &[usize],
    ) -> StabilizerCode {
        let m = self.m;
        let blk1 = na * m;
        let n = (na + ma) * m;
        let num_x = ma * m;
        let num_z = na * m;
        let mut hx = vec![Bits256::zero(); num_x + num_z];
        let mut hz = vec![Bits256::zero(); num_x + num_z];

        for ia in 0..ma {
            let r_off = ia * m;
            for ja in 0..na {
                let c_off = ja * m;
                for &x in &a[ia * na + ja] {
                    for r in 0..m {
                        hx[r_off + r].toggle(c_off + self.pi_inv[x * m + r]);
                    }
                }
            }
            for &oid in b_ops {
                for r in 0..m {
                    for &c in &self.hecke_ops[oid].adj[r] {
                        hx[r_off + r].toggle(blk1 + ia * m + c);
                    }
                }
            }
        }
        for ja in 0..na {
            let r_off = num_x + ja * m;
            for &oid in b_ops {
                let tid = self.hecke_ops[oid].trans_idx;
                for r in 0..m {
                    for &c in &self.hecke_ops[tid].adj[r] {
                        hz[r_off + r].toggle(ja * m + c);
                    }
                }
            }
            for ia in 0..ma {
                let ab = self.g.alg_bar(&a[ia * na + ja]);
                for &x in &ab {
                    for r in 0..m {
                        hz[r_off + r].toggle(blk1 + ia * m + self.pi_inv[x * m + r]);
                    }
                }
            }
        }
        StabilizerCode::new(n, hx, hz)
    }
}

pub fn build_v3_elite_groups() -> Vec<FiniteGroup> {
    let mut gs = Vec::new();
    let psl27 = FiniteGroup::psl2_fp(7); // 168 (simple!)
    let sl25 = FiniteGroup::gl2_fp(5, true); // 120
    let s5 = FiniteGroup::symmetric(5, false); // 120
    let a5 = FiniteGroup::symmetric(5, true); // 60
    let s4 = FiniteGroup::symmetric(4, false); // 24
    let a4 = FiniteGroup::symmetric(4, true); // 12
    let gl23 = FiniteGroup::gl2_fp(3, false); // 48
    let sl23 = FiniteGroup::gl2_fp(3, true); // 24
    let f8_7 = FiniteGroup::agl_gf2k(3, 0b1011, 7); // 56
    let f16_5 = FiniteGroup::agl_gf2k(4, 0b10011, 5); // 80
    let f16_15 = FiniteGroup::agl_gf2k(4, 0b10011, 15); // 240
    let heis3 = FiniteGroup::heisenberg(3); // 27

    gs.push(psl27.clone());
    gs.push(sl25.clone());
    gs.push(s5.clone());
    gs.push(a5.clone());
    gs.push(gl23.clone());
    gs.push(sl23.clone());
    gs.push(s4.clone());
    gs.push(f8_7.clone());
    gs.push(f16_5.clone());
    gs.push(f16_15.clone());
    gs.push(heis3.clone());

    // Products with order up to 192 (for 2BGA n <= 384) and up to 384 (for Hecke cosets!)
    gs.push(FiniteGroup::direct_product(&a5, &FiniteGroup::cyclic(2))); // 120
    gs.push(FiniteGroup::direct_product(&a5, &FiniteGroup::cyclic(3))); // 180
    gs.push(FiniteGroup::direct_product(&psl27, &FiniteGroup::cyclic(2))); // 336
    gs.push(FiniteGroup::direct_product(&s5, &FiniteGroup::cyclic(2))); // 240
    gs.push(FiniteGroup::direct_product(&s5, &FiniteGroup::cyclic(3))); // 360
    gs.push(FiniteGroup::direct_product(&gl23, &FiniteGroup::cyclic(3))); // 144
    gs.push(FiniteGroup::direct_product(&gl23, &FiniteGroup::cyclic(4))); // 192
    gs.push(FiniteGroup::direct_product(&s4, &FiniteGroup::cyclic(6))); // 144
    gs.push(FiniteGroup::direct_product(&s4, &FiniteGroup::cyclic(7))); // 168
    gs.push(FiniteGroup::direct_product(&s4, &FiniteGroup::cyclic(8))); // 192
    gs.push(FiniteGroup::direct_product(&sl23, &FiniteGroup::cyclic(6))); // 144
    gs.push(FiniteGroup::direct_product(&sl23, &FiniteGroup::cyclic(7))); // 168
    gs.push(FiniteGroup::direct_product(&sl23, &FiniteGroup::cyclic(8))); // 192
    gs.push(FiniteGroup::direct_product(&a4, &FiniteGroup::cyclic(12))); // 144
    gs.push(FiniteGroup::direct_product(&a4, &FiniteGroup::cyclic(15))); // 180
    gs.push(FiniteGroup::direct_product(&heis3, &FiniteGroup::cyclic(6))); // 162
    gs.push(FiniteGroup::direct_product(&f8_7, &FiniteGroup::cyclic(3))); // 168
    gs.push(FiniteGroup::direct_product(&s4, &FiniteGroup::abelian2(2, 3))); // 144
    gs.push(FiniteGroup::direct_product(&FiniteGroup::symmetric(3, false), &FiniteGroup::cyclic(30))); // 180
    gs.push(FiniteGroup::direct_product(&FiniteGroup::dihedral(10), &FiniteGroup::cyclic(9))); // 180
    gs.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(3), &FiniteGroup::cyclic(15))); // 180
    gs.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(4), &FiniteGroup::cyclic(9))); // 144
    gs.push(FiniteGroup::dihedral(90)); // 180
    gs.push(FiniteGroup::dihedral(84)); // 168
    gs.push(FiniteGroup::dihedral(72)); // 144
    gs.push(FiniteGroup::dicyclic(45)); // 180
    gs.push(FiniteGroup::dicyclic(42)); // 168
    gs.push(FiniteGroup::dicyclic(36)); // 144
    for &(m, t, r) in &[
        (37, 3, 10), // 111
        (43, 3, 6),  // 129
        (49, 3, 18), // 147
        (61, 3, 13), // 183
        (63, 3, 4),  // 189
        (45, 4, 2),  // skip if invalid
        (39, 4, 5),  // 156
        (52, 3, 9),  // 156
        (56, 3, 9),  // 168
        (60, 3, 1),  // skip
        (48, 3, 1),
        (36, 4, 1),
        (28, 6, 9),  // 168
        (42, 4, 1),
        (35, 4, 6),  // 140
        (45, 4, 8),  // 180
        (35, 6, 4),  // 210
        (40, 4, 9),  // 160
        (45, 3, 16), // 135
        (63, 3, 22), // 189
        (57, 3, 7),  // 171
    ] {
        let mut p = 1usize;
        for _ in 0..t { p = (p * r) % m; }
        if p == 1 && r != 1 {
            let g = FiniteGroup::semidirect_cyclic(m, t, r);
            if !g.is_abelian { gs.push(g); }
        }
    }
    // Deduplicate
    let mut seen = HashSet::new();
    gs.retain(|g| {
        if g.name == "Z60x_11Z3" { return false; }
        seen.insert(g.name.clone())
    });
    gs
}

pub fn discover_hecke_spaces(groups: &[FiniteGroup]) -> Vec<HeckeCosetSpace> {
    let mut spaces = Vec::new();
    let mut seen = HashSet::new();
    for g in groups {
        if g.is_abelian { continue; }
        let mut found_subs: Vec<Vec<usize>> = Vec::new();
        // 1-gen subgroups
        for x in 1..g.order {
            let sub = gen_sub(g, &[x]);
            let m = g.order / sub.len();
            if sub.len() > 1 && m >= 16 && m <= 360 && !is_normal(g, &sub) {
                if !found_subs.contains(&sub) {
                    found_subs.push(sub);
                    if found_subs.len() >= 10 { break; }
                }
            }
        }
        // 2-gen subgroups (especially for order >= 48 where index becomes 20..180!)
        let step = if g.order <= 60 { 2 } else if g.order <= 180 { 7 } else { 15 };
        for x in (1..g.order).step_by(step) {
            for y in ((x + 1)..g.order).step_by(step) {
                let sub = gen_sub(g, &[x, y]);
                let m = g.order / sub.len();
                if sub.len() > 2 && m >= 16 && m <= 360 && !is_normal(g, &sub) {
                    if !found_subs.contains(&sub) {
                        found_subs.push(sub);
                        if found_subs.len() >= 16 { break; }
                    }
                }
            }
            if found_subs.len() >= 16 { break; }
        }
        // Keep distinct (g.name, sub.len())
        for sub in found_subs {
            let key = (g.name.clone(), sub.len());
            if seen.insert(key) {
                if let Some(sp) = HeckeCosetSpace::build(g, &sub, &format!("H{}", sub.len())) {
                    // Check if it has useful non-trivial Hecke ops (total weight >= 2)
                    let non_id = sp.hecke_ops.iter().skip(1).filter(|op| op.deg <= 3).count();
                    if non_id >= 1 {
                        spaces.push(sp);
                    }
                }
            }
        }
    }
    spaces
}

// ======================== EXACT POLYNOMIAL ARITHMETIC OVER F_2[x] ========================
// Polynomials of degree <= 63 represented as u64 bitmasks!

fn poly_deg(p: u64) -> i32 {
    if p == 0 { -1 } else { 63 - p.leading_zeros() as i32 }
}

fn poly_mul(a: u64, b: u64) -> u128 {
    let mut res = 0u128;
    let mut x = a as u128;
    let mut y = b;
    while y != 0 {
        if (y & 1) != 0 { res ^= x; }
        x <<= 1;
        y >>= 1;
    }
    res
}

fn poly_mod_u128(mut a: u128, b: u64) -> u64 {
    let db = poly_deg(b) as u32;
    while a != 0 {
        let da = 127 - a.leading_zeros();
        if da < db { break; }
        a ^= (b as u128) << (da - db);
    }
    a as u64
}

fn poly_gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = poly_mod_u128(a as u128, b);
        a = b;
        b = r;
    }
    a
}

fn poly_pow_mod(base: u64, mut exp: u64, modulus: u64) -> u64 {
    let mut res = 1u64;
    let mut b = poly_mod_u128(base as u128, modulus);
    while exp > 0 {
        if (exp & 1) != 0 {
            res = poly_mod_u128(poly_mul(res, b), modulus);
        }
        b = poly_mod_u128(poly_mul(b, b), modulus);
        exp >>= 1;
    }
    res
}

/// Find irreducible factors of x^l + 1 over F_2 (for odd l <= 192, where factors have deg <= 32,
/// or in general factors of degree <= 16!).
/// Returns all divisors of x^l + 1 of degree in [min_deg, max_deg] by finding irreducible factors
/// of degree <= max_deg (using x^{2^d} + x mod f)!
fn find_divisors_of_xl_minus_1(l: usize, min_deg: usize, max_deg: usize) -> Vec<(usize, u64)> {
    // Strip factors of 2 from l: l = l_odd * 2^e, x^l + 1 = (x^{l_odd} + 1)^{2^e}
    let mut l_odd = l;
    let mut mult = 1usize;
    while l_odd % 2 == 0 {
        l_odd /= 2;
        mult *= 2;
    }
    // Find all irreducible polynomials p(x) over F_2 of degree d in 1..=max_deg that divide x^{l_odd} + 1!
    // p(x) | x^{l_odd} + 1 iff x^{l_odd} == 1 (mod p(x))!
    // Enumerate all irreducible polys of degree d <= 12 (only ~700 total!) and test x^{l_odd} == 1 mod p!
    let mut irreds: Vec<(usize, u64)> = Vec::new();
    let max_irred_d = max_deg.min(13);
    // Sieve irreducibles up to degree max_irred_d
    let mut all_irreds_by_deg: Vec<Vec<u64>> = vec![Vec::new(); max_irred_d + 1];
    all_irreds_by_deg[1].push(0b11); // x + 1 (x does not divide x^l + 1)
    for d in 2..=max_irred_d {
        let start = 1u64 << d;
        let end = 1u64 << (d + 1);
        let mut p = start | 1; // must have constant term 1
        while p < end {
            // Quick popcount parity check: irreducible poly of deg >= 2 has odd weight!
            if p.count_ones() % 2 == 1 {
                // Check divisibility by smaller irreducibles of degree <= d/2
                let mut is_irr = true;
                'chk: for sd in 1..=(d / 2) {
                    for &q in &all_irreds_by_deg[sd] {
                        if poly_mod_u128(p as u128, q) == 0 {
                            is_irr = false;
                            break 'chk;
                        }
                    }
                }
                if is_irr {
                    all_irreds_by_deg[d].push(p);
                }
            }
            p += 2;
        }
    }
    for d in 1..=max_irred_d {
        for &p in &all_irreds_by_deg[d] {
            if poly_pow_mod(2, l_odd as u64, p) == 1 {
                irreds.push((d, p));
            }
        }
    }

    // Generate combinations of irreducible factors (with multiplicity up to `mult`) whose total degree in [min_deg, max_deg]
    let mut divs: Vec<(usize, u64)> = Vec::new();
    let mut seen = HashSet::new();
    fn dfs(
        idx: usize,
        cur_deg: usize,
        cur_poly: u64,
        irreds: &[(usize, u64)],
        mult: usize,
        min_deg: usize,
        max_deg: usize,
        seen: &mut HashSet<u64>,
        divs: &mut Vec<(usize, u64)>,
    ) {
        if divs.len() >= 120 { return; }
        if cur_deg >= min_deg && cur_deg <= max_deg {
            if seen.insert(cur_poly) {
                divs.push((cur_deg, cur_poly));
            }
        }
        if idx >= irreds.len() || cur_deg >= max_deg { return; }
        let (fd, fp) = irreds[idx];
        // Option 0: skip
        dfs(idx + 1, cur_deg, cur_poly, irreds, mult, min_deg, max_deg, seen, divs);
        // Options 1..=mult
        let mut p_pow = cur_poly;
        let mut d_sum = cur_deg;
        for _ in 1..=mult.min(4) {
            d_sum += fd;
            if d_sum > max_deg { break; }
            p_pow = poly_mul(p_pow, fp) as u64;
            dfs(idx + 1, d_sum, p_pow, irreds, mult, min_deg, max_deg, seen, divs);
        }
    }
    dfs(0, 0, 1u64, &irreds, mult, min_deg, max_deg, &mut seen, &mut divs);
    divs
}

#[derive(Clone)]
pub struct V3Hit {
    pub family: String,
    pub group_name: String,
    pub spec: String,
    pub n: usize,
    pub k: usize,
    pub d_ub: u32,
    pub min_w: u32,
    pub max_w: u32,
    pub max_deg: u32,
    pub all3_qubits: usize,
    pub is_css: bool,
    pub q_metric: f64,
    pub code: StabilizerCode,
}

fn export_v3_json(dc: &V3Hit, path: &str) {
    let n = dc.n;
    let m = dc.code.hx.len();
    let mut s = String::with_capacity(m * 32 + 512);
    s.push_str("{\n");
    s.push_str(&format!("  \"family\": \"{}\",\n", dc.family));
    s.push_str(&format!("  \"group\": \"{}\",\n", dc.group_name));
    s.push_str(&format!("  \"spec\": \"{}\",\n", dc.spec.replace('"', "\\\"")));
    s.push_str(&format!("  \"n\": {},\n", dc.n));
    s.push_str(&format!("  \"k\": {},\n", dc.k));
    s.push_str(&format!("  \"d_isd_ub\": {},\n", dc.d_ub));
    s.push_str(&format!("  \"min_weight\": {},\n", dc.min_w));
    s.push_str(&format!("  \"max_weight\": {},\n", dc.max_w));
    s.push_str(&format!("  \"max_qubit_deg\": {},\n", dc.max_deg));
    s.push_str(&format!("  \"qubits_seeing_XYZ\": {},\n", dc.all3_qubits));
    s.push_str(&format!("  \"is_manifestly_css\": {},\n", dc.is_css));
    s.push_str(&format!("  \"kd2_over_n\": {:.6},\n", dc.q_metric));
    s.push_str("  \"hx_rows\": [\n");
    for i in 0..m {
        s.push_str("    [");
        let mut first = true;
        for q in 0..n {
            if dc.code.hx[i].get(q) {
                if !first { s.push(','); }
                s.push_str(&q.to_string());
                first = false;
            }
        }
        if i + 1 < m { s.push_str("],\n"); } else { s.push_str("]\n"); }
    }
    s.push_str("  ],\n  \"hz_rows\": [\n");
    for i in 0..m {
        s.push_str("    [");
        let mut first = true;
        for q in 0..n {
            if dc.code.hz[i].get(q) {
                if !first { s.push(','); }
                s.push_str(&q.to_string());
                first = false;
            }
        }
        if i + 1 < m { s.push_str("],\n"); } else { s.push_str("]\n"); }
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s).expect("Failed to write JSON");
}

fn rand_d(rng: &mut XorShift64, order: usize, count: usize, inc0: bool) -> Vec<usize> {
    let mut v = Vec::with_capacity(count);
    if inc0 && count > 0 { v.push(0); }
    while v.len() < count {
        let x = rng.gen_range(order);
        if !v.contains(&x) { v.push(x); }
    }
    v.sort_unstable();
    v
}

fn eval_v3(
    code: StabilizerCode,
    family: &str,
    group_name: &str,
    spec: String,
    target_w: u32,
    min_k: usize,
    min_q: f64,
    rng: &mut XorShift64,
) -> Option<V3Hit> {
    let (min_w, max_w, max_deg, _) = code.weight_stats();
    if max_w > target_w || max_w == 0 { return None; }
    if !code.verify_commuting() { return None; }
    let k = code.compute_k();
    if k < min_k { return None; }
    if !code.is_connected() { return None; }
    let is_css = code.is_manifestly_css();

    let d1 = if is_css {
        let (_, dx, dz) = code.estimate_distance_css(12, rng);
        dx.min(dz)
    } else {
        let (_, d, _) = code.estimate_distance_symplectic(10, rng);
        d
    };
    if d1 <= 4 { return None; }
    let q1 = (k as f64) * (d1 as f64) * (d1 as f64) / (code.n as f64);
    if q1 < min_q * 0.88 { return None; }

    let d2 = if is_css {
        let (_, dx, dz) = code.estimate_distance_css(120, rng);
        dx.min(dz).min(d1)
    } else {
        let (_, d, _) = code.estimate_distance_symplectic(80, rng);
        d.min(d1)
    };
    let q2 = (k as f64) * (d2 as f64) * (d2 as f64) / (code.n as f64);
    if q2 < min_q { return None; }

    let d3 = if is_css {
        let (_, dx, dz) = code.estimate_distance_css(500, rng);
        dx.min(dz).min(d2)
    } else {
        let (_, d, _) = code.estimate_distance_symplectic(350, rng);
        d.min(d2)
    };
    let q3 = (k as f64) * (d3 as f64) * (d3 as f64) / (code.n as f64);
    if q3 < min_q { return None; }

    let all3 = code.qubits_seeing_all_3_paulis();
    Some(V3Hit {
        family: family.to_string(),
        group_name: group_name.to_string(),
        spec,
        n: code.n,
        k,
        d_ub: d3,
        min_w,
        max_w,
        max_deg,
        all3_qubits: all3,
        is_css,
        q_metric: q3,
        code,
    })
}

/// Exact Divisor-Driven Search over Z_l for n = 2l <= 384 (weight 5 or 6, k >= 8!)
fn search_divisor_cyclic(l: usize, target_w: u32, min_q: f64, rng: &mut XorShift64) -> Vec<V3Hit> {
    let min_deg = if target_w == 5 { 3 } else { 4 }; // k = 2*deg >= 6 (w5) or >= 8 (w6)
    let max_deg = 12;
    let divs = find_divisors_of_xl_minus_1(l, min_deg, max_deg);
    if divs.is_empty() { return Vec::new(); }
    let g = FiniteGroup::cyclic(l);
    let mut hits = Vec::new();

    for (_deg, poly) in divs {
        // Precompute r[i] = x^i mod poly for i in 0..l
        let mut rem = vec![0u64; l];
        let mut cur = 1u64;
        for i in 0..l {
            rem[i] = cur;
            cur = poly_mod_u128((cur as u128) << 1, poly);
        }
        // Build hash map rem -> indices
        let mut by_rem: HashMap<u64, Vec<usize>> = HashMap::new();
        for i in 1..l {
            by_rem.entry(rem[i]).or_default().push(i);
        }
        // Find ALL weight-2 multiples 1 + x^i == 0 mod poly  <=>  rem[i] == 1
        let mut wt2: Vec<Vec<usize>> = Vec::new();
        if let Some(list) = by_rem.get(&1u64) {
            for &i in list {
                wt2.push(vec![0, i]);
            }
        }
        // Find ALL weight-3 multiples 1 + x^i + x^j == 0 mod poly <=> rem[i] ^ rem[j] == 1
        let mut wt3: Vec<Vec<usize>> = Vec::new();
        for i in 1..l {
            let need = rem[i] ^ 1u64;
            if let Some(list) = by_rem.get(&need) {
                for &j in list {
                    if j > i {
                        wt3.push(vec![0, i, j]);
                    }
                }
            }
        }
        if target_w == 5 {
            if wt3.is_empty() || wt2.is_empty() { continue; }
            // Sample / enumerate pairs (a in wt3, b in wt2)
            let max_a = wt3.len().min(60);
            let max_b = wt2.len().min(20);
            for ia in 0..max_a {
                let a = &wt3[(ia * 7919) % wt3.len()];
                for ib in 0..max_b {
                    let b = &wt2[(ib * 101) % wt2.len()];
                    let code = build_2bga_css(&g, a, b);
                    let spec = format!("div={:#x},a={:?},b={:?}", poly, a, b);
                    if let Some(h) = eval_v3(code, "Div-2BGA", &g.name, spec, 5, 6, min_q, rng) {
                        hits.push(h);
                    }
                }
            }
        } else {
            // Weight 6: (wt3, wt3)
            if wt3.len() < 2 { continue; }
            let n3 = wt3.len();
            let trials = (n3 * (n3 - 1) / 2).min(450);
            for t in 0..trials {
                let (ia, ib) = if trials == n3 * (n3 - 1) / 2 {
                    // exact pair enumeration for small n3
                    let mut rem_t = t;
                    let mut p = 0;
                    while rem_t >= (n3 - 1 - p) {
                        rem_t -= n3 - 1 - p;
                        p += 1;
                    }
                    (p, p + 1 + rem_t)
                } else {
                    let p = rng.gen_range(n3);
                    let mut q = rng.gen_range(n3);
                    if q == p { q = (p + 1) % n3; }
                    (p, q)
                };
                let a = &wt3[ia];
                let b = &wt3[ib];
                let code = build_2bga_css(&g, a, b);
                let spec = format!("div={:#x},a={:?},b={:?}", poly, a, b);
                if let Some(h) = eval_v3(code, "Div-2BGA", &g.name, spec, 6, 8, min_q, rng) {
                    hits.push(h);
                }
            }
        }
    }
    hits
}

/// Enumerate all subsets of Hecke ops with exact total weight `target_wb` (2 or 3)
fn hecke_combos(ops: &[HeckeOp], target_wb: usize, sym_only: bool, force_id: bool) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let n = ops.len();
    // Single op of weight target_wb
    if !force_id {
        for i in 0..n {
            if ops[i].deg == target_wb && (!sym_only || ops[i].is_sym) {
                out.push(vec![i]);
            }
        }
    }
    // Pair of ops summing to target_wb
    for i in 0..n {
        if force_id && i != 0 { continue; }
        for j in (i + 1)..n {
            if ops[i].deg + ops[j].deg == target_wb {
                let ok_sym = !sym_only
                    || (ops[i].is_sym && ops[j].is_sym)
                    || (ops[i].trans_idx == j);
                if ok_sym {
                    out.push(vec![i, j]);
                }
            }
        }
    }
    // Triple of weight-1 ops summing to 3
    if target_wb == 3 {
        let deg1: Vec<usize> = (0..n).filter(|&i| ops[i].deg == 1).collect();
        for a in 0..deg1.len().min(20) {
            if force_id && deg1[a] != 0 { continue; }
            for b in (a + 1)..deg1.len().min(20) {
                for c in (b + 1)..deg1.len().min(20) {
                    let (i, j, k) = (deg1[a], deg1[b], deg1[c]);
                    let ok_sym = !sym_only || {
                        let s = [i, j, k];
                        s.iter().all(|&x| s.contains(&ops[x].trans_idx))
                    };
                    if ok_sym {
                        out.push(vec![i, j, k]);
                        if out.len() >= 120 { return out; }
                    }
                }
            }
        }
    }
    out
}

fn search_hecke_space(
    sp: &HeckeCosetSpace,
    target_w: u32,
    min_q: f64,
    samples: usize,
    rng: &mut XorShift64,
) -> Vec<V3Hit> {
    let mut hits = Vec::new();
    let g = &sp.g;
    let wb = if target_w == 5 { 2 } else { 3 };
    let min_k = if target_w == 5 { 4 } else { 8 };

    // 1. HC-2BGA (CSS, n = 2*m <= 384)
    if 2 * sp.m <= 384 {
        let combos = hecke_combos(&sp.hecke_ops, wb, false, false);
        if !combos.is_empty() {
            for _ in 0..samples {
                let a = rand_d(rng, g.order, 3, true);
                let b_ops = &combos[rng.gen_range(combos.len())];
                let code = sp.build_hc_2bga(&a, b_ops);
                let spec = format!("a={:?},hecke={:?}", a, b_ops);
                if let Some(h) = eval_v3(code, "HC-2BGA", &sp.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        // Also weight-2 a + weight-3 Hecke (for w=5!) or weight-4 a + weight-2 Hecke (for w=6!)
        let alt_wa = if target_w == 5 { 2 } else { 4 };
        let alt_wb = if target_w == 5 { 3 } else { 2 };
        let alt_combos = hecke_combos(&sp.hecke_ops, alt_wb, false, false);
        if !alt_combos.is_empty() {
            for _ in 0..(samples / 2) {
                let a = rand_d(rng, g.order, alt_wa, true);
                let b_ops = &alt_combos[rng.gen_range(alt_combos.len())];
                let code = sp.build_hc_2bga(&a, b_ops);
                let spec = format!("a={:?},hecke={:?}", a, b_ops);
                if let Some(h) = eval_v3(code, "HC-2BGA", &sp.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
    }

    // 2. HC-SGA (Non-CSS Symplectic with Y-compression, n = m <= 384)
    let sym_combos = hecke_combos(&sp.hecke_ops, if target_w == 5 { 3 } else { 3 }, true, true);
    if !sym_combos.is_empty() && sp.m >= 30 {
        let mut invols = Vec::new();
        let mut pairs = Vec::new();
        for x in 1..g.order {
            if g.inv[x] == x { invols.push(x); }
            else if x < g.inv[x] { pairs.push((x, g.inv[x])); }
        }
        let wa_s = if target_w == 5 { 3 } else { 4 };
        for _ in 0..(samples / 2) {
            let mut inv_c = invols.clone();
            let mut pr_c = pairs.clone();
            let mut a = vec![0usize];
            let mut rem = wa_s - 1;
            let mut ok = true;
            while rem > 0 {
                if rem == 1 {
                    if inv_c.is_empty() { ok = false; break; }
                    let i = rng.gen_range(inv_c.len()); a.push(inv_c.swap_remove(i)); rem -= 1;
                } else {
                    let cp = !pr_c.is_empty();
                    let ci = inv_c.len() >= 2;
                    if !cp && !ci { ok = false; break; }
                    if cp && (!ci || rng.gen_range(4) != 0) {
                        let i = rng.gen_range(pr_c.len());
                        let (u, v) = pr_c.swap_remove(i);
                        a.push(u); a.push(v); rem -= 2;
                    } else {
                        let i1 = rng.gen_range(inv_c.len()); a.push(inv_c.swap_remove(i1));
                        let i2 = rng.gen_range(inv_c.len()); a.push(inv_c.swap_remove(i2));
                        rem -= 2;
                    }
                }
            }
            if !ok { continue; }
            a.sort_unstable();
            let b_ops = &sym_combos[rng.gen_range(sym_combos.len())];
            let code = sp.build_hc_sga(&a, b_ops);
            let spec = format!("a={:?},hecke={:?}", a, b_ops);
            if let Some(h) = eval_v3(code, "HC-SGA", &sp.name, spec, target_w, min_k, min_q, rng) {
                hits.push(h);
            }
        }
    }

    // 3. HC-LP-2x2 (n = 4*m <= 384) and HC-LP-3x3 (n = 6*m <= 384)
    let lp_combos = hecke_combos(&sp.hecke_ops, wb, false, false);
    if !lp_combos.is_empty() {
        if 4 * sp.m <= 384 {
            for _ in 0..(samples / 2) {
                let a00 = rand_d(rng, g.order, 2, true);
                let a01 = vec![rng.gen_range(g.order)];
                let a10 = vec![rng.gen_range(g.order)];
                let a11 = rand_d(rng, g.order, 2, false);
                let b_ops = &lp_combos[rng.gen_range(lp_combos.len())];
                let code = sp.build_hc_lp(2, 2, &[a00.clone(), a01.clone(), a10.clone(), a11.clone()], b_ops);
                let spec = format!("A=[{:?},{:?};{:?},{:?}],H={:?}", a00, a01, a10, a11, b_ops);
                if let Some(h) = eval_v3(code, "HC-LP2", &sp.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        if 6 * sp.m <= 384 {
            for _ in 0..(samples / 2) {
                let av = [rng.gen_range(g.order), rng.gen_range(g.order), rng.gen_range(g.order), rng.gen_range(g.order)];
                let a = vec![
                    vec![0], vec![0], vec![0],
                    vec![0], vec![av[0]], vec![av[1]],
                    vec![0], vec![av[2]], vec![av[3]],
                ];
                let b_ops = &lp_combos[rng.gen_range(lp_combos.len())];
                let code = sp.build_hc_lp(3, 3, &a, b_ops);
                let spec = format!("A={:?},H={:?}", av, b_ops);
                if let Some(h) = eval_v3(code, "HC-LP3", &sp.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
    }

    hits
}

/// Large-block (n in 180..384) search on elite Non-Abelian & Abelian groups
fn search_large_group(g: &FiniteGroup, mode: &str, target_w: u32, min_q: f64, samples: usize, rng: &mut XorShift64) -> Vec<V3Hit> {
    let mut hits = Vec::new();
    let wb = if target_w == 5 { 2 } else { 3 };
    let min_k = if target_w == 5 { 6 } else { 10 };
    match mode {
        "NA-2BGA-Lg" => {
            if 2 * g.order > 384 { return hits; }
            for _ in 0..samples {
                let a = rand_d(rng, g.order, 3, true);
                let b = rand_d(rng, g.order, wb, true);
                let code = build_2bga_css(g, &a, &b);
                let spec = format!("a={:?},b={:?}", a, b);
                if let Some(h) = eval_v3(code, "NA-2BGA", &g.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        "LP2-Lg" => {
            if 4 * g.order > 384 { return hits; }
            for _ in 0..samples {
                let a00 = rand_d(rng, g.order, 2, true);
                let a01 = vec![rng.gen_range(g.order)];
                let a10 = vec![rng.gen_range(g.order)];
                let a11 = rand_d(rng, g.order, 2, false);
                let b00 = rand_d(rng, g.order, wb, true);
                let code = build_lifted_product(
                    g, 2, 2, &[a00.clone(), a01.clone(), a10.clone(), a11.clone()], 1, 1, &[b00.clone()]
                );
                let spec = format!("A=[{:?},{:?};{:?},{:?}],B={:?}", a00, a01, a10, a11, b00);
                if let Some(h) = eval_v3(code, "LP-2x2", &g.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        "LP3-Lg" => {
            if 6 * g.order > 384 { return hits; }
            for _ in 0..samples {
                let av = [rng.gen_range(g.order), rng.gen_range(g.order), rng.gen_range(g.order), rng.gen_range(g.order)];
                let a = vec![
                    vec![0], vec![0], vec![0],
                    vec![0], vec![av[0]], vec![av[1]],
                    vec![0], vec![av[2]], vec![av[3]],
                ];
                let b00 = rand_d(rng, g.order, wb, true);
                let code = build_lifted_product(g, 3, 3, &a, 1, 1, &[b00.clone()]);
                let spec = format!("A={:?},B={:?}", av, b00);
                if let Some(h) = eval_v3(code, "LP-3x3", &g.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        "3B-MB-Lg" => {
            if 3 * g.order > 384 || !g.is_abelian { return hits; }
            for _ in 0..samples {
                let u = [vec![0], vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)]];
                let v = if target_w == 5 {
                    [vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)], vec![]]
                } else {
                    [vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)]]
                };
                let code = build_3b_mb(g, &u, &v);
                let spec = format!("u={:?},v={:?}", u, v);
                if let Some(h) = eval_v3(code, "3B-MB", &g.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        "2B-MB-Lg" => {
            if 2 * g.order > 384 || !g.is_abelian { return hits; }
            let splits: Vec<(usize, usize, usize, usize)> = if target_w == 5 {
                vec![(2, 1, 1, 1), (2, 2, 1, 0), (3, 1, 1, 0)]
            } else {
                vec![(2, 2, 1, 1), (3, 1, 1, 1), (3, 2, 1, 0)]
            };
            for _ in 0..samples {
                let (wa, wb_, wc, wd) = splits[rng.gen_range(splits.len())];
                let a = rand_d(rng, g.order, wa, true);
                let b = rand_d(rng, g.order, wb_, false);
                let c = rand_d(rng, g.order, wc, false);
                let d = rand_d(rng, g.order, wd, false);
                let s = rng.gen_range(g.order);
                let code = build_2b_mb_shift(g, &a, &b, &c, &d, s);
                let spec = format!("a={:?},b={:?},c={:?},d={:?},s={}", a, b, c, d, s);
                if let Some(h) = eval_v3(code, "2B-MB-S", &g.name, spec, target_w, min_k, min_q, rng) {
                    hits.push(h);
                }
            }
        }
        _ => {}
    }
    hits
}

enum V3Job {
    DivCyclic(usize),
    Hecke(usize),
    LargeG(usize, String),
}

pub fn run_v3_discovery(target_w: u32, scale: usize, out_dir: &str) {
    fs::create_dir_all(out_dir).expect("mkdir");
    let mut elite_na = build_v3_elite_groups();
    // Also add large Abelian groups for n in [240..384]
    for &(l, m) in &[
        (6, 12), (6, 15), (6, 16), (6, 18), (6, 20), (6, 24), (6, 30),
        (8, 12), (8, 15), (8, 16), (8, 18), (9, 12), (9, 15), (9, 16), (9, 20),
        (10, 12), (10, 15), (10, 18), (12, 12), (12, 14), (12, 15), (12, 16),
        (14, 14), (15, 12), (7, 14), (7, 18), (7, 21), (7, 24),
    ] {
        elite_na.push(FiniteGroup::abelian2(l, m));
    }
    for &c in &[63, 70, 72, 75, 78, 84, 90, 96, 105, 108, 112, 120, 126, 128, 140, 144, 150, 160, 162, 168, 180, 192] {
        elite_na.push(FiniteGroup::cyclic(c));
    }
    for &(a, b, c) in &[
        (2, 6, 12), (3, 4, 12), (3, 6, 8), (3, 6, 10), (4, 4, 9), (4, 6, 6), (2, 4, 18), (3, 3, 16), (3, 3, 20),
    ] {
        elite_na.push(FiniteGroup::abelian3(a, b, c));
    }

    let hecke_spaces = discover_hecke_spaces(&elite_na);
    println!(
        "=== ENGINE V3 HECKE-COSET + DIVISOR-DRIVEN + 384-QUBIT DISCOVERY (Weight {}, scale={}) ===",
        target_w, scale
    );
    println!(
        "Elite groups: {} | Non-Normal Hecke-Algebra Coset Spaces: {}",
        elite_na.len(), hecke_spaces.len()
    );
    for sp in hecke_spaces.iter().take(15) {
        let degs: Vec<usize> = sp.hecke_ops.iter().map(|o| o.deg).collect();
        println!("   HeckeSpace: {:<24} index m={:3} ops_degs={:?}", sp.name, sp.m, degs);
    }

    let min_q = if target_w == 5 { 4.8 } else { 11.5 };
    let mut jobs: Vec<(V3Job, u64)> = Vec::new();
    let mut seed = 888_000u64 + (target_w as u64) * 50_000_000;

    // 1. Exact Divisor-Driven Cyclic Enumeration for ALL l in 21..=192 (n = 42..384!)
    for l in 21..=192 {
        seed += 1;
        jobs.push((V3Job::DivCyclic(l), seed));
    }
    // 2. All Hecke-Algebra Coset Spaces!
    for idx in 0..hecke_spaces.len() {
        seed += 1;
        jobs.push((V3Job::Hecke(idx), seed));
    }
    // 3. Large-block (n <= 384) search on all elite groups!
    for (idx, g) in elite_na.iter().enumerate() {
        if !g.is_abelian && 2 * g.order >= 120 && 2 * g.order <= 384 {
            seed += 1;
            jobs.push((V3Job::LargeG(idx, "NA-2BGA-Lg".into()), seed));
        }
        if 4 * g.order >= 144 && 4 * g.order <= 384 {
            seed += 1;
            jobs.push((V3Job::LargeG(idx, "LP2-Lg".into()), seed));
        }
        if 6 * g.order >= 144 && 6 * g.order <= 384 {
            seed += 1;
            jobs.push((V3Job::LargeG(idx, "LP3-Lg".into()), seed));
        }
        if g.is_abelian && 3 * g.order >= 144 && 3 * g.order <= 384 {
            seed += 1;
            jobs.push((V3Job::LargeG(idx, "3B-MB-Lg".into()), seed));
        }
        if g.is_abelian && 2 * g.order >= 144 && 2 * g.order <= 384 {
            seed += 1;
            jobs.push((V3Job::LargeG(idx, "2B-MB-Lg".into()), seed));
        }
    }

    let total_jobs = jobs.len();
    let num_threads = thread::available_parallelism().map(|n| n.get()).unwrap_or(16);
    println!("Dispatching {} V3 jobs across {} threads...", total_jobs, num_threads);

    let g_arc = Arc::new(elite_na);
    let h_arc = Arc::new(hecke_spaces);
    let q_arc = Arc::new(Mutex::new(jobs));
    let best_map: Arc<Mutex<HashMap<(String, usize, usize), V3Hit>>> = Arc::new(Mutex::new(HashMap::new()));
    let done = Arc::new(Mutex::new(0usize));
    let start = Instant::now();
    let samples = 2000 * scale;

    let mut handles = Vec::new();
    for _ in 0..num_threads {
        let ga = Arc::clone(&g_arc);
        let ha = Arc::clone(&h_arc);
        let qa = Arc::clone(&q_arc);
        let bm = Arc::clone(&best_map);
        let dn = Arc::clone(&done);
        handles.push(thread::spawn(move || {
            loop {
                let item = { qa.lock().unwrap().pop() };
                let (job, sd) = match item { Some(x) => x, None => break };
                let mut rng = XorShift64::new(sd);
                let hits = match job {
                    V3Job::DivCyclic(l) => search_divisor_cyclic(l, target_w, min_q, &mut rng),
                    V3Job::Hecke(idx) => search_hecke_space(&ha[idx], target_w, min_q, samples, &mut rng),
                    V3Job::LargeG(idx, mode) => search_large_group(&ga[idx], &mode, target_w, min_q, samples, &mut rng),
                };
                if !hits.is_empty() {
                    let mut m = bm.lock().unwrap();
                    for h in hits {
                        let key = (h.family.clone(), h.n, h.k);
                        let rep = match m.get(&key) {
                            None => true,
                            Some(prev) => h.d_ub > prev.d_ub,
                        };
                        if rep { m.insert(key, h); }
                    }
                }
                let mut d = dn.lock().unwrap();
                *d += 1;
                if *d % 50 == 0 || *d == total_jobs {
                    let m = bm.lock().unwrap();
                    let top_q = m.values().map(|v| v.q_metric).fold(0.0f64, f64::max);
                    println!(
                        "  [V3 {:4}/{}] elapsed {:.1}s | hits: {} | best Q=kd^2/n: {:.2}",
                        *d, total_jobs, start.elapsed().as_secs_f64(), m.len(), top_q
                    );
                }
            }
        }));
    }
    for h in handles { h.join().unwrap(); }

    let bm = best_map.lock().unwrap();
    let mut all: Vec<V3Hit> = bm.values().cloned().collect();
    drop(bm);
    all.sort_by(|a, b| b.q_metric.partial_cmp(&a.q_metric).unwrap());

    let finalists: Vec<V3Hit> = all.into_iter().take(60).collect();
    println!("\nStress-testing top {} V3 finalists with 3000-trial ISD...", finalists.len());
    let fin_arc = Arc::new(Mutex::new(finalists));
    let verified = Arc::new(Mutex::new(Vec::<V3Hit>::new()));
    let mut vh = Vec::new();
    for tid in 0..num_threads.min(16) {
        let fa = Arc::clone(&fin_arc);
        let vr = Arc::clone(&verified);
        vh.push(thread::spawn(move || {
            let mut rng = XorShift64::new(333333 + tid as u64);
            loop {
                let mut it = match fa.lock().unwrap().pop() { Some(x) => x, None => break };
                let d_deep = if it.is_css {
                    let (_, dx, dz) = it.code.estimate_distance_css(3000, &mut rng);
                    dx.min(dz).min(it.d_ub)
                } else {
                    let (_, d, _) = it.code.estimate_distance_symplectic(2000, &mut rng);
                    d.min(it.d_ub)
                };
                it.d_ub = d_deep;
                it.q_metric = (it.k as f64) * (d_deep as f64) * (d_deep as f64) / (it.n as f64);
                vr.lock().unwrap().push(it);
            }
        }));
    }
    for h in vh { h.join().unwrap(); }

    let mut results = verified.lock().unwrap().clone();
    results.sort_by(|a, b| b.q_metric.partial_cmp(&a.q_metric).unwrap());

    println!("\n===========================================================================================");
    println!("ENGINE V3 TOP WEIGHT-{} DISCOVERIES (3000-trial ISD stress-tested!)", target_w);
    println!("===========================================================================================");
    println!("{:<10} {:<24} {:>4} {:>3} {:>4} {:>6} {:>3} {:>4} {:>5} {:>4}",
             "Family", "Group/Space", "n", "k", "d_ub", "kd2/n", "w", "deg", "XYZq", "CSS");
    for (idx, r) in results.iter().take(45).enumerate() {
        println!(
            "{:<10} {:<24} {:>4} {:>3} {:>4} {:>6.2} {:>3} {:>4} {:>5} {:>4}  {}",
            r.family, r.group_name, r.n, r.k, r.d_ub, r.q_metric,
            r.max_w, r.max_deg, r.all3_qubits, if r.is_css { "CSS" } else { "NON" },
            r.spec
        );
        let safe_grp = r.group_name.replace('/', "_");
        let fname = format!("{}/v3w{}_rank{:02}_{}_{}_n{}_k{}_d{}.json",
                            out_dir, target_w, idx + 1, r.family, safe_grp, r.n, r.k, r.d_ub);
        export_v3_json(r, &fname);
    }
    println!("Exported top {} V3 champions to {}/", results.len().min(45), out_dir);
}

/// Surgical Deep Blitz:
/// 1. Exhaustive high-degree Cyclotomic Div-2BGA (Weight 6) on prime/Mersenne/composite lengths
///    targeting Q > 12 at n <= 186 AND Q > 16-24 at n <= 384!
/// 2. Targeted Weight-5 LP-2x2 & NA-2BGA on our newly discovered [[20L, 8, L]] / [[16L, 6, L]] / [[24L, 10, L]]
///    analytic families targeting Q = 6.0 - 10.0+ at check weight 5!
pub fn run_surgical_blitz(out_dir: &str) {
    fs::create_dir_all(out_dir).expect("mkdir");
    let start = Instant::now();
    let num_threads = thread::available_parallelism().map(|n| n.get()).unwrap_or(16);

    // Part A: Deep Cyclotomic Div-2BGA Weight-6 on elite lengths!
    let elite_ls: Vec<usize> = vec![
        31, 45, 51, 63, 65, 72, 73, 75, 84, 85, 90, 93, 96,
        105, 117, 120, 124, 126, 127, 135, 140, 144, 147, 150,
        155, 165, 168, 170, 175, 180, 186, 189, 190, 192,
    ];

    // Precompute irreducibles up to degree 13 ONCE
    let mut all_irreds_by_deg: Vec<Vec<u64>> = vec![Vec::new(); 14];
    all_irreds_by_deg[1].push(0b11);
    for d in 2..=13 {
        let s = 1u64 << d;
        let e = 1u64 << (d + 1);
        let mut p = s | 1;
        while p < e {
            if p.count_ones() % 2 == 1 {
                let mut ok = true;
                'c: for sd in 1..=(d / 2) {
                    for &q in &all_irreds_by_deg[sd] {
                        if poly_mod_u128(p as u128, q) == 0 { ok = false; break 'c; }
                    }
                }
                if ok { all_irreds_by_deg[d].push(p); }
            }
            p += 2;
        }
    }
    let irreds_arc = Arc::new(all_irreds_by_deg);

    // Build jobs: (kind, param, sub_param, seed)
    // kind 0 = Cyclotomic Div-2BGA W6 on l (param=l, sub_param=poly as usize? pass via enum)
    enum BJob {
        DivW6(usize, usize, u64), // l, deg, poly
        LpW5(usize, usize),       // m (group Z_m), c (divisor of m for B=[0, c])
        LpW5Ab2(usize, usize, usize), // l1, l2, step
        NaW5(usize),              // index in extra non-abelian groups
    }

    let mut extra_na = Vec::new();
    for &(m, t, r) in &[
        (35, 4, 6), (45, 4, 8), (39, 4, 5), (52, 3, 9), (56, 3, 9),
        (63, 3, 4), (49, 3, 18), (45, 3, 16), (36, 3, 13), (28, 6, 9),
        (27, 3, 10), (31, 5, 2), (25, 5, 6), (25, 4, 7), (40, 4, 9),
    ] {
        let mut p = 1usize;
        for _ in 0..t { p = (p * r) % m; }
        if p == 1 && r != 1 && 2 * m * t <= 384 {
            let g = FiniteGroup::semidirect_cyclic(m, t, r);
            if !g.is_abelian { extra_na.push(g); }
        }
    }
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(3), &FiniteGroup::cyclic(15)));
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(3), &FiniteGroup::cyclic(12)));
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(4), &FiniteGroup::cyclic(9)));
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(4), &FiniteGroup::cyclic(12)));
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::symmetric(4, false), &FiniteGroup::cyclic(7)));
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::symmetric(4, false), &FiniteGroup::cyclic(8)));
    extra_na.push(FiniteGroup::direct_product(&FiniteGroup::gl2_fp(3, false), &FiniteGroup::cyclic(4)));
    extra_na.push(FiniteGroup::psl2_fp(7));

    let mut jobs: Vec<(BJob, u64)> = Vec::new();
    let mut seed = 42_000_000u64;

    // Generate high-degree irreducible & product divisors for every elite l!
    for &l in &elite_ls {
        let mut l_odd = l;
        let mut mult = 1usize;
        while l_odd % 2 == 0 { l_odd /= 2; mult *= 2; }
        let mut irrs: Vec<(usize, u64)> = Vec::new();
        for d in 2..=13 {
            for &p in &irreds_arc[d] {
                if poly_pow_mod(2, l_odd as u64, p) == 1 {
                    irrs.push((d, p));
                }
            }
        }
        // Single high-degree irreducibles (deg >= 5 -> k >= 10!)
        for &(d, p) in &irrs {
            if d >= 5 {
                seed += 1;
                jobs.push((BJob::DivW6(l, d, p), seed));
            }
        }
        // Pairs of irreducibles giving deg in [6..12] (k in 12..24!)
        let mut pair_cnt = 0;
        for i in 0..irrs.len() {
            for j in i..irrs.len() {
                if i == j && mult == 1 { continue; }
                let td = irrs[i].0 + irrs[j].0;
                if td >= 6 && td <= 12 {
                    let prod = poly_mul(irrs[i].1, irrs[j].1) as u64;
                    seed += 1;
                    jobs.push((BJob::DivW6(l, td, prod), seed));
                    pair_cnt += 1;
                    if pair_cnt >= 35 { break; }
                }
            }
            if pair_cnt >= 35 { break; }
        }
    }

    // Part B: Targeted Weight-5 LP-2x2 Analytic Family [[4*c*L, 2*(c-1), L]]!
    for &m in &[36, 40, 42, 45, 48, 50, 54, 56, 60, 63, 64, 66, 70, 72, 75, 78, 80, 84, 90, 96] {
        for &c in &[3usize, 4, 5, 6, 7, 8] {
            if m % c == 0 && m / c >= 10 {
                seed += 1;
                jobs.push((BJob::LpW5(m, c), seed));
            }
        }
    }
    for &(l1, l2) in &[(6, 12), (6, 15), (6, 16), (8, 12), (9, 10), (5, 18), (4, 24), (3, 30), (5, 15), (7, 12)] {
        if 4 * l1 * l2 <= 384 {
            for &step in &[1usize, l2, l2 + 1] {
                if step < l1 * l2 {
                    seed += 1;
                    jobs.push((BJob::LpW5Ab2(l1, l2, step), seed));
                }
            }
        }
    }
    for idx in 0..extra_na.len() {
        seed += 1;
        jobs.push((BJob::NaW5(idx), seed));
    }

    let total = jobs.len();
    println!("=== SURGICAL BLITZ: {} jobs across {} threads (Cyclotomic W6 + Analytic LP-W5!) ===", total, num_threads);

    let na_arc = Arc::new(extra_na);
    let q_arc = Arc::new(Mutex::new(jobs));
    let best_w5: Arc<Mutex<HashMap<(String, usize, usize), V3Hit>>> = Arc::new(Mutex::new(HashMap::new()));
    let best_w6: Arc<Mutex<HashMap<(String, usize, usize), V3Hit>>> = Arc::new(Mutex::new(HashMap::new()));
    let done = Arc::new(Mutex::new(0usize));

    let mut handles = Vec::new();
    for _ in 0..num_threads {
        let qa = Arc::clone(&q_arc);
        let naa = Arc::clone(&na_arc);
        let bw5 = Arc::clone(&best_w5);
        let bw6 = Arc::clone(&best_w6);
        let dn = Arc::clone(&done);
        handles.push(thread::spawn(move || {
            loop {
                let item = { qa.lock().unwrap().pop() };
                let (job, sd) = match item { Some(x) => x, None => break };
                let mut rng = XorShift64::new(sd);
                match job {
                    BJob::DivW6(l, deg, poly) => {
                        let mut rem = vec![0u64; l];
                        let mut cur = 1u64;
                        for i in 0..l {
                            rem[i] = cur;
                            cur = poly_mod_u128((cur as u128) << 1, poly);
                        }
                        let mut by_rem: HashMap<u64, Vec<usize>> = HashMap::new();
                        for i in 1..l { by_rem.entry(rem[i]).or_default().push(i); }
                        let mut wt3: Vec<Vec<usize>> = Vec::new();
                        for i in 1..l {
                            let need = rem[i] ^ 1u64;
                            if let Some(list) = by_rem.get(&need) {
                                for &j in list {
                                    if j > i { wt3.push(vec![0, i, j]); }
                                }
                            }
                        }
                        if wt3.len() >= 2 {
                            let g = FiniteGroup::cyclic(l);
                            let n3 = wt3.len();
                            let min_q = if 2 * l <= 186 { 10.5 } else { 13.5 };
                            let trials = (n3 * (n3 - 1) / 2).min(1800);
                            let mut local = Vec::new();
                            for t in 0..trials {
                                let (ia, ib) = if trials == n3 * (n3 - 1) / 2 {
                                    let mut rt = t; let mut p = 0;
                                    while rt >= (n3 - 1 - p) { rt -= n3 - 1 - p; p += 1; }
                                    (p, p + 1 + rt)
                                } else {
                                    let p = rng.gen_range(n3);
                                    let mut q = rng.gen_range(n3);
                                    if q == p { q = (p + 1) % n3; }
                                    (p, q)
                                };
                                let code = build_2bga_css(&g, &wt3[ia], &wt3[ib]);
                                let spec = format!("div={:#x}(d{}),a={:?},b={:?}", poly, deg, wt3[ia], wt3[ib]);
                                if let Some(h) = eval_v3(code, "Cyc-2BGA", &g.name, spec, 6, 10, min_q, &mut rng) {
                                    local.push(h);
                                }
                            }
                            if !local.is_empty() {
                                let mut m = bw6.lock().unwrap();
                                for h in local {
                                    let key = (h.family.clone(), h.n, h.k);
                                    if m.get(&key).map_or(true, |p| h.d_ub > p.d_ub) { m.insert(key, h); }
                                }
                            }
                        }
                    }
                    BJob::LpW5(m_ord, c) => {
                        let g = FiniteGroup::cyclic(m_ord);
                        let b00 = vec![0, c];
                        let min_q = if 4 * m_ord <= 200 { 4.5 } else { 5.5 };
                        let mut local = Vec::new();
                        for _ in 0..4500 {
                            let a00 = rand_d(&mut rng, m_ord, 2, true);
                            let a01 = vec![rng.gen_range(m_ord)];
                            let a10 = vec![rng.gen_range(m_ord)];
                            let a11 = rand_d(&mut rng, m_ord, 2, false);
                            let code = build_lifted_product(
                                &g, 2, 2, &[a00.clone(), a01.clone(), a10.clone(), a11.clone()],
                                1, 1, &[b00.clone()]
                            );
                            let spec = format!("A=[{:?},{:?};{:?},{:?}],B={:?}", a00, a01, a10, a11, b00);
                            if let Some(h) = eval_v3(code, "LP2-W5", &g.name, spec, 5, 4, min_q, &mut rng) {
                                local.push(h);
                            }
                        }
                        if !local.is_empty() {
                            let mut mp = bw5.lock().unwrap();
                            for h in local {
                                let key = (h.family.clone(), h.n, h.k);
                                if mp.get(&key).map_or(true, |p| h.d_ub > p.d_ub) { mp.insert(key, h); }
                            }
                        }
                    }
                    BJob::LpW5Ab2(l1, l2, step) => {
                        let g = FiniteGroup::abelian2(l1, l2);
                        let b00 = vec![0, step];
                        let min_q = 5.0;
                        let mut local = Vec::new();
                        for _ in 0..3000 {
                            let a00 = rand_d(&mut rng, g.order, 2, true);
                            let a01 = vec![rng.gen_range(g.order)];
                            let a10 = vec![rng.gen_range(g.order)];
                            let a11 = rand_d(&mut rng, g.order, 2, false);
                            let code = build_lifted_product(
                                &g, 2, 2, &[a00.clone(), a01.clone(), a10.clone(), a11.clone()],
                                1, 1, &[b00.clone()]
                            );
                            let spec = format!("A=[{:?},{:?};{:?},{:?}],B={:?}", a00, a01, a10, a11, b00);
                            if let Some(h) = eval_v3(code, "LP2-W5", &g.name, spec, 5, 4, min_q, &mut rng) {
                                local.push(h);
                            }
                        }
                        if !local.is_empty() {
                            let mut mp = bw5.lock().unwrap();
                            for h in local {
                                let key = (h.family.clone(), h.n, h.k);
                                if mp.get(&key).map_or(true, |p| h.d_ub > p.d_ub) { mp.insert(key, h); }
                            }
                        }
                    }
                    BJob::NaW5(idx) => {
                        let g = &naa[idx];
                        let mut local = Vec::new();
                        for _ in 0..6000 {
                            let a = rand_d(&mut rng, g.order, 3, true);
                            let b = rand_d(&mut rng, g.order, 2, true);
                            let code = build_2bga_css(g, &a, &b);
                            let spec = format!("a={:?},b={:?}", a, b);
                            if let Some(h) = eval_v3(code, "NA-W5", &g.name, spec, 5, 4, 5.2, &mut rng) {
                                local.push(h);
                            }
                        }
                        if !local.is_empty() {
                            let mut mp = bw5.lock().unwrap();
                            for h in local {
                                let key = (h.family.clone(), h.n, h.k);
                                if mp.get(&key).map_or(true, |p| h.d_ub > p.d_ub) { mp.insert(key, h); }
                            }
                        }
                    }
                }
                let mut d = dn.lock().unwrap();
                *d += 1;
                if *d % 100 == 0 || *d == total {
                    let q5 = bw5.lock().unwrap().values().map(|v| v.q_metric).fold(0.0f64, f64::max);
                    let q6 = bw6.lock().unwrap().values().map(|v| v.q_metric).fold(0.0f64, f64::max);
                    println!("  [Blitz {:4}/{}] {:.1}s | best W5 Q={:.2} | best W6 Q={:.2}",
                             *d, total, start.elapsed().as_secs_f64(), q5, q6);
                }
            }
        }));
    }
    for h in handles { h.join().unwrap(); }

    for (label, map_arc, w_tag) in [("WEIGHT-5 BLITZ", best_w5, 5u32), ("WEIGHT-6 CYCLOTOMIC BLITZ", best_w6, 6u32)] {
        let mut items: Vec<V3Hit> = map_arc.lock().unwrap().values().cloned().collect();
        items.sort_by(|a, b| b.q_metric.partial_cmp(&a.q_metric).unwrap());
        let top: Vec<V3Hit> = items.into_iter().take(40).collect();
        // 3000-trial ISD stress-test!
        let fa = Arc::new(Mutex::new(top));
        let vr = Arc::new(Mutex::new(Vec::<V3Hit>::new()));
        let mut vh = Vec::new();
        for tid in 0..num_threads.min(16) {
            let fa = Arc::clone(&fa); let vr = Arc::clone(&vr);
            vh.push(thread::spawn(move || {
                let mut rng = XorShift64::new(11111 + tid as u64 + w_tag as u64 * 999);
                loop {
                    let mut it = match fa.lock().unwrap().pop() { Some(x) => x, None => break };
                    let (_, dx, dz) = it.code.estimate_distance_css(3000, &mut rng);
                    let dd = dx.min(dz).min(it.d_ub);
                    it.d_ub = dd;
                    it.q_metric = (it.k as f64) * (dd as f64) * (dd as f64) / (it.n as f64);
                    vr.lock().unwrap().push(it);
                }
            }));
        }
        for h in vh { h.join().unwrap(); }
        let mut res = vr.lock().unwrap().clone();
        res.sort_by(|a, b| b.q_metric.partial_cmp(&a.q_metric).unwrap());

        println!("\n===========================================================================================");
        println!("{} TOP CHAMPIONS (3000-trial ISD!)", label);
        println!("===========================================================================================");
        println!("{:<10} {:<18} {:>4} {:>3} {:>4} {:>6} {:>3} {:>4}",
                 "Family", "Group", "n", "k", "d_ub", "kd2/n", "w", "deg");
        for (i, r) in res.iter().take(25).enumerate() {
            println!("{:<10} {:<18} {:>4} {:>3} {:>4} {:>6.2} {:>3} {:>4}  {}",
                     r.family, r.group_name, r.n, r.k, r.d_ub, r.q_metric, r.max_w, r.max_deg, r.spec);
            let fname = format!("{}/blitz_w{}_rank{:02}_{}_{}_n{}_k{}_d{}.json",
                                out_dir, w_tag, i + 1, r.family, r.group_name, r.n, r.k, r.d_ub);
            export_v3_json(r, &fname);
        }
    }
}
