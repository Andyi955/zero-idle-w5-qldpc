mod bitset;
mod constructions;
mod groups;
mod v2_search;
mod v3_hecke_div;

use bitset::{StabilizerCode, XorShift64};
use constructions::*;
use groups::FiniteGroup;
use std::collections::HashMap;
use std::fs;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

#[derive(Clone)]
struct DiscoveredCode {
    family: String,
    group_name: String,
    spec: String,
    n: usize,
    k: usize,
    d_ub: u32,
    min_w: u32,
    max_w: u32,
    max_deg: u32,
    y_count: usize,
    all3_qubits: usize,
    is_css: bool,
    q_metric: f64,
    code: StabilizerCode,
}

fn export_code_json(dc: &DiscoveredCode, path: &str) {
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
    s.push_str(&format!("  \"y_count\": {},\n", dc.y_count));
    s.push_str(&format!("  \"qubits_seeing_XYZ\": {},\n", dc.all3_qubits));
    s.push_str(&format!("  \"is_manifestly_css\": {},\n", dc.is_css));
    s.push_str(&format!("  \"kd2_over_n\": {:.6},\n", dc.q_metric));

    // Export sparse rows for H_X and H_Z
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

fn run_selftest() {
    println!("=== Running Self-Test Suite ===");
    let mut rng = XorShift64::new(42);

    // 1. [[5, 1, 3]] Laflamme perfect non-CSS code via SGA-1-LL on Z_5
    let z5 = FiniteGroup::cyclic(5);
    let c5 = build_sga1_ll(&z5, &[0, 3], &[1, 2]);
    assert!(c5.verify_commuting(), "[[5,1,3]] failed commuting");
    assert!(c5.is_connected(), "[[5,1,3]] not connected");
    let (k5, d5, _) = c5.estimate_distance_symplectic(50, &mut rng);
    println!("  Laflamme [[5, 1, 3]]: got [[{}, {}, {}]], w_max={}, css={}",
             c5.n, k5, d5, c5.max_check_weight(), c5.is_manifestly_css());
    assert_eq!((c5.n, k5, d5, c5.max_check_weight()), (5, 1, 3, 4));

    // 2. IBM Half-Gross [[72, 12, 6]] on Z_6 x Z_6: A = x^3 + y + y^2, B = y^3 + x + x^2
    let z6x6 = FiniteGroup::abelian2(6, 6);
    let idx6 = |x: usize, y: usize| x * 6 + y;
    let a72 = vec![idx6(3, 0), idx6(0, 1), idx6(0, 2)];
    let b72 = vec![idx6(0, 3), idx6(1, 0), idx6(2, 0)];
    let c72 = build_2bga_css(&z6x6, &a72, &b72);
    assert!(c72.verify_commuting());
    assert!(c72.is_connected());
    let (k72, dx72, dz72) = c72.estimate_distance_css(200, &mut rng);
    let (k72s, d72s, _) = c72.estimate_distance_symplectic(50, &mut rng);
    println!("  IBM Half-Gross [[72, 12, 6]]: CSS=[[{}, {}, {}]], Symp=[[{}, {}, {}]], w_max={}",
             c72.n, k72, dx72.min(dz72), c72.n, k72s, d72s, c72.max_check_weight());
    assert_eq!((k72, dx72.min(dz72), k72s, d72s, c72.max_check_weight()), (12, 6, 12, 6, 6));

    // 3. IBM Gross [[144, 12, 12]] on Z_12 x Z_6: A = x^3 + y + y^2, B = y^3 + x + x^2
    let z12x6 = FiniteGroup::abelian2(12, 6);
    let idx12 = |x: usize, y: usize| x * 6 + y;
    let a144 = vec![idx12(3, 0), idx12(0, 1), idx12(0, 2)];
    let b144 = vec![idx12(0, 3), idx12(1, 0), idx12(2, 0)];
    let c144 = build_2bga_css(&z12x6, &a144, &b144);
    assert!(c144.verify_commuting());
    let (k144, dx144, dz144) = c144.estimate_distance_css(300, &mut rng);
    println!("  IBM Gross [[144, 12, 12]]: CSS=[[{}, {}, {}]], w_max={}",
             c144.n, k144, dx144.min(dz144), c144.max_check_weight());
    assert_eq!((k144, dx144.min(dz144), c144.max_check_weight()), (12, 12, 6));

    // 4. Verify 2B-MB unconditional commutativity on Abelian group
    let c_2bmb = build_2b_mb(&z6x6, &[0, 1], &[0, 6], &[2], &[7]);
    assert!(c_2bmb.verify_commuting(), "2B-MB failed commuting!");
    println!("  2B-MB commutativity check: OK (n={}, w_max={}, all3={})",
             c_2bmb.n, c_2bmb.max_check_weight(), c_2bmb.qubits_seeing_all_3_paulis());

    // 5. Verify Non-Abelian 2BGA and LP-5 on S_4 (order 24) and D_12 (order 12)
    let s4 = FiniteGroup::symmetric(4, false);
    let c_na = build_2bga_css(&s4, &[0, 1, 5], &[0, 2, 7]);
    assert!(c_na.verify_commuting(), "Non-Abelian 2BGA failed commuting!");
    let d12 = FiniteGroup::dihedral(6);
    let a_lp = vec![vec![0], vec![1], vec![2], vec![3], vec![6], vec![7]];
    let b_lp = vec![vec![0], vec![1], vec![2], vec![6], vec![4], vec![8]];
    let c_lp5 = build_lifted_product(&d12, 2, 3, &a_lp, 3, 2, &b_lp);
    assert!(c_lp5.verify_commuting(), "LP-5 failed commuting!");
    let (klp, dxlp, dzlp) = c_lp5.estimate_distance_css(50, &mut rng);
    println!("  LP-5 on D12 (n={}): [[{}, {}, {}]], w_max={}",
             c_lp5.n, c_lp5.n, klp, dxlp.min(dzlp), c_lp5.max_check_weight());
    assert_eq!(c_lp5.max_check_weight(), 5);
    assert!(klp >= d12.order);

    // 6. Verify SGA-1-LR on S_4 with symmetric elements
    let mut a_sym = vec![0usize];
    let g1 = 1; // check inv
    if s4.inv[g1] == g1 { a_sym.push(g1); } else { a_sym.push(g1); a_sym.push(s4.inv[g1]); }
    let mut b_sym = vec![0usize];
    let g2 = 2;
    if s4.inv[g2] == g2 { b_sym.push(g2); } else { b_sym.push(g2); b_sym.push(s4.inv[g2]); }
    let c_sga_lr = build_sga1_lr(&s4, &a_sym, &b_sym);
    assert!(c_sga_lr.verify_commuting(), "SGA-1-LR failed commuting!");
    println!("  SGA-1-LR on S4: OK (n={}, w_max={})", c_sga_lr.n, c_sga_lr.max_check_weight());

    // 7. Verify V2 constructions: 2B-MB-Shift, 3B-MB, and CosetOrbitSpace (CO-2BGA & CO-SGA)
    let c_2bmbs = v2_search::build_2b_mb_shift(&z6x6, &[0, 1], &[2, 7], &[3], &[8], 5);
    assert!(c_2bmbs.verify_commuting(), "2B-MB-Shift failed commuting!");
    let c_3bmb = v2_search::build_3b_mb(&z6x6, &[vec![0], vec![1], vec![6]], &[vec![2], vec![7], vec![]]);
    assert!(c_3bmb.verify_commuting(), "3B-MB failed commuting!");
    let cs = v2_search::discover_coset_spaces(&[s4.clone()]);
    let cs_small = cs.iter().find(|s| 2 * s.omega_size <= 256).expect("Expected small non-normal subgroup of S4!");
    let c_co = cs_small.build_co_2bga(&[0, 1, 5], &[0, 2, 7]);
    assert!(c_co.verify_commuting(), "CO-2BGA failed commuting!");
    let c_cos = cs_small.build_co_sga(&a_sym, &b_sym);
    assert!(c_cos.verify_commuting(), "CO-SGA failed commuting!");
    println!("  V2 (2B-MB-Shift, 3B-MB, CO-2BGA n={}, CO-SGA n={}): ALL COMMUTING!", c_co.n, c_cos.n);

    // 8. Verify V3 Hecke-Coset codes on PSL(2, F7) (order 168!)
    let psl27 = FiniteGroup::psl2_fp(7);
    assert_eq!(psl27.order, 168);
    let hsp = v3_hecke_div::discover_hecke_spaces(&[psl27]);
    assert!(!hsp.is_empty(), "Expected Hecke coset spaces of PSL(2,F7)!");
    let sp0 = &hsp[0];
    let c_hc = sp0.build_hc_2bga(&[0, 1, 2], &[0, 1]);
    assert!(c_hc.verify_commuting(), "HC-2BGA on PSL(2,F7) failed commuting!");
    println!("  V3 Hecke-Coset on {} (m={}, ops={}): HC-2BGA n={} COMMUTING!", sp0.name, sp0.m, sp0.hecke_ops.len(), c_hc.n);

    println!("=== ALL SELF-TESTS PASSED 100%! ===");
}

fn rand_distinct(rng: &mut XorShift64, order: usize, count: usize, include_zero: bool) -> Vec<usize> {
    let mut v = Vec::with_capacity(count);
    if include_zero && count > 0 {
        v.push(0);
    }
    while v.len() < count {
        let x = rng.gen_range(order);
        if !v.contains(&x) {
            v.push(x);
        }
    }
    v.sort_unstable();
    v
}

/// Generate a random symmetric element of F_2[G] with exact target weight `wt`.
fn rand_symmetric(rng: &mut XorShift64, g: &FiniteGroup, wt: usize, force_zero: bool) -> Option<Vec<usize>> {
    // Collect involutions (order 2, != 0) and inverse pairs {x, x^{-1}}
    let mut invols = Vec::new();
    let mut pairs = Vec::new();
    for x in 1..g.order {
        if g.inv[x] == x {
            invols.push(x);
        } else if x < g.inv[x] {
            pairs.push((x, g.inv[x]));
        }
    }
    let mut res = Vec::new();
    let mut rem = wt;
    if force_zero {
        if rem == 0 { return None; }
        res.push(0);
        rem -= 1;
    } else if rem % 2 == 1 {
        // Must include either 0 or an involution
        if invols.is_empty() || rng.gen_range(2) == 0 {
            res.push(0);
            rem -= 1;
        } else {
            let idx = rng.gen_range(invols.len());
            res.push(invols.swap_remove(idx));
            rem -= 1;
        }
    }
    while rem > 0 {
        if rem == 1 {
            if invols.is_empty() { return None; }
            let idx = rng.gen_range(invols.len());
            res.push(invols.swap_remove(idx));
            rem -= 1;
        } else {
            // Either pick a pair or two involutions
            let can_pair = !pairs.is_empty();
            let can_2inv = invols.len() >= 2;
            if !can_pair && !can_2inv { return None; }
            let use_pair = if can_pair && can_2inv {
                rng.gen_range(4) != 0
            } else {
                can_pair
            };
            if use_pair {
                let idx = rng.gen_range(pairs.len());
                let (a, b) = pairs.swap_remove(idx);
                res.push(a);
                res.push(b);
                rem -= 2;
            } else {
                let i1 = rng.gen_range(invols.len());
                res.push(invols.swap_remove(i1));
                let i2 = rng.gen_range(invols.len());
                res.push(invols.swap_remove(i2));
                rem -= 2;
            }
        }
    }
    res.sort_unstable();
    Some(res)
}

/// Evaluate candidate code with progressive ISD tournament pruning.
fn evaluate_candidate(
    code: StabilizerCode,
    family: &str,
    group_name: &str,
    spec: String,
    target_w: u32,
    min_k: usize,
    min_q: f64,
    rng: &mut XorShift64,
) -> Option<DiscoveredCode> {
    let (min_w, max_w, max_deg, y_count) = code.weight_stats();
    if max_w > target_w || max_w == 0 {
        return None;
    }
    if !code.verify_commuting() {
        return None;
    }
    let is_css = code.is_manifestly_css();

    // Stage 1: Fast rank check
    let k = code.compute_k();
    if k < min_k {
        return None;
    }
    // Check connectedness ONLY if k >= min_k (saves lots of work!)
    if !code.is_connected() {
        return None;
    }

    let n = code.n;
    // Stage 2: Quick ISD (6 trials)
    let d1 = if is_css {
        let (_, dx, dz) = code.estimate_distance_css(8, rng);
        dx.min(dz)
    } else {
        let (_, d, _) = code.estimate_distance_symplectic(6, rng);
        d
    };
    let q1 = (k as f64) * (d1 as f64) * (d1 as f64) / (n as f64);
    // Keep if Q is competitive OR high d for weight 5/6
    let keep1 = q1 >= min_q * 0.85 || (target_w == 5 && d1 >= 8) || (target_w == 6 && d1 >= 12);
    if !keep1 || d1 <= 3 {
        return None;
    }

    // Stage 3: Medium ISD (45 trials)
    let d2 = if is_css {
        let (_, dx, dz) = code.estimate_distance_css(60, rng);
        dx.min(dz).min(d1)
    } else {
        let (_, d, _) = code.estimate_distance_symplectic(40, rng);
        d.min(d1)
    };
    let q2 = (k as f64) * (d2 as f64) * (d2 as f64) / (n as f64);
    let keep2 = q2 >= min_q || (target_w == 5 && d2 >= 8) || (target_w == 6 && d2 >= 12 && q2 >= 8.0);
    if !keep2 || d2 <= 3 {
        return None;
    }

    // Stage 4: Deep ISD (350 trials)
    let d3 = if is_css {
        let (_, dx, dz) = code.estimate_distance_css(400, rng);
        dx.min(dz).min(d2)
    } else {
        let (_, d, _) = code.estimate_distance_symplectic(250, rng);
        d.min(d2)
    };
    let q3 = (k as f64) * (d3 as f64) * (d3 as f64) / (n as f64);
    if !(q3 >= min_q || (target_w == 5 && d3 >= 8 && q3 >= 3.5) || (target_w == 6 && d3 >= 12 && q3 >= 9.0)) {
        return None;
    }

    let all3 = code.qubits_seeing_all_3_paulis();
    Some(DiscoveredCode {
        family: family.to_string(),
        group_name: group_name.to_string(),
        spec,
        n,
        k,
        d_ub: d3,
        min_w,
        max_w,
        max_deg,
        y_count,
        all3_qubits: all3,
        is_css,
        q_metric: q3,
        code,
    })
}

fn build_group_catalog() -> (Vec<FiniteGroup>, Vec<FiniteGroup>) {
    let mut abelian = Vec::new();
    let mut non_abelian = Vec::new();

    // Rich Abelian groups (orders 15..160)
    // Cyclic
    for &ord in &[15, 17, 18, 20, 21, 24, 25, 27, 28, 30, 31, 32, 35, 36, 39, 40, 42, 45, 48, 50, 51, 52, 54, 55, 56, 60, 63, 64, 65, 66, 70, 72, 75, 78, 80, 81, 84, 85, 90, 96, 100, 102, 105, 108, 112, 120, 126, 128, 132, 140, 144] {
        abelian.push(FiniteGroup::cyclic(ord));
    }
    // 2D Abelian Z_l x Z_m
    for &(l, m) in &[
        (3, 6), (4, 4), (4, 6), (4, 8), (4, 9), (4, 12),
        (5, 5), (5, 6), (5, 10), (5, 12), (5, 15),
        (6, 6), (6, 8), (6, 9), (6, 10), (6, 12), (6, 14), (6, 15), (6, 16), (6, 18), (6, 20),
        (7, 7), (7, 14),
        (8, 8), (8, 9), (8, 10), (8, 12), (8, 15), (8, 16),
        (9, 9), (9, 10), (9, 12), (9, 15),
        (10, 10), (10, 12), (10, 14),
        (12, 12),
    ] {
        abelian.push(FiniteGroup::abelian2(l, m));
    }
    // 3D Abelian
    for &(a, b, c) in &[
        (2, 2, 6), (2, 2, 8), (2, 2, 9), (2, 2, 12), (2, 2, 15),
        (2, 3, 6), (2, 4, 4), (2, 4, 6), (2, 4, 8), (2, 6, 6),
        (3, 3, 3), (3, 3, 4), (3, 3, 5), (3, 3, 6), (3, 3, 8), (3, 3, 9), (3, 3, 12),
        (2, 2, 18), (2, 4, 9), (2, 4, 12), (2, 6, 8), (2, 6, 9), (2, 6, 10),
        (4, 4, 4), (4, 4, 6), (4, 4, 8), (3, 4, 6), (3, 4, 8), (3, 6, 6),
    ] {
        abelian.push(FiniteGroup::abelian3(a, b, c));
    }

    // Rich Non-Abelian groups (orders 12..144)
    for &m in &[6, 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 24, 27, 28, 30, 32, 36, 40, 42, 45, 48, 54, 60, 72] {
        non_abelian.push(FiniteGroup::dihedral(m));
    }
    for &m in &[3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 20, 24, 27, 30, 36] {
        non_abelian.push(FiniteGroup::dicyclic(m));
    }
    let a4 = FiniteGroup::symmetric(4, true); // 12
    let s4 = FiniteGroup::symmetric(4, false); // 24
    let a5 = FiniteGroup::symmetric(5, true); // 60
    let s5 = FiniteGroup::symmetric(5, false); // 120
    let s3 = FiniteGroup::symmetric(3, false); // 6
    let sl23 = FiniteGroup::gl2_fp(3, true); // 24
    let gl23 = FiniteGroup::gl2_fp(3, false); // 48
    let heis3 = FiniteGroup::heisenberg(3); // 27
    let f8_7 = FiniteGroup::agl_gf2k(3, 0b1011, 7); // 56 = F_2^3 \rtimes Z_7
    let f16_3 = FiniteGroup::agl_gf2k(4, 0b10011, 3); // 48 = F_2^4 \rtimes Z_3
    let f16_5 = FiniteGroup::agl_gf2k(4, 0b10011, 5); // 80 = F_2^4 \rtimes Z_5

    non_abelian.push(a4.clone());
    non_abelian.push(s4.clone());
    non_abelian.push(a5.clone());
    non_abelian.push(s5.clone());
    non_abelian.push(sl23.clone());
    non_abelian.push(gl23.clone());
    non_abelian.push(heis3.clone());
    non_abelian.push(f8_7.clone());
    non_abelian.push(f16_3.clone());
    non_abelian.push(f16_5.clone());

    // Direct products of non-abelian with cyclic & other non-abelian!
    for &c in &[2, 3, 4, 5, 6, 7, 8, 9, 10] {
        if 12 * c <= 144 { non_abelian.push(FiniteGroup::direct_product(&a4, &FiniteGroup::cyclic(c))); }
        if 24 * c <= 144 { non_abelian.push(FiniteGroup::direct_product(&s4, &FiniteGroup::cyclic(c))); }
        if 24 * c <= 144 { non_abelian.push(FiniteGroup::direct_product(&sl23, &FiniteGroup::cyclic(c))); }
        if 27 * c <= 144 { non_abelian.push(FiniteGroup::direct_product(&heis3, &FiniteGroup::cyclic(c))); }
    }
    non_abelian.push(FiniteGroup::direct_product(&a5, &FiniteGroup::cyclic(2))); // 120
    non_abelian.push(FiniteGroup::direct_product(&gl23, &FiniteGroup::cyclic(2))); // 96
    non_abelian.push(FiniteGroup::direct_product(&gl23, &FiniteGroup::cyclic(3))); // 144
    non_abelian.push(FiniteGroup::direct_product(&s3, &s3)); // 36
    non_abelian.push(FiniteGroup::direct_product(&s3, &a4)); // 72
    non_abelian.push(FiniteGroup::direct_product(&s3, &s4)); // 144
    non_abelian.push(FiniteGroup::direct_product(&a4, &a4)); // 144
    non_abelian.push(FiniteGroup::direct_product(&FiniteGroup::dihedral(4), &FiniteGroup::dihedral(4))); // 64
    non_abelian.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(2), &FiniteGroup::cyclic(9))); // 72
    non_abelian.push(FiniteGroup::direct_product(&FiniteGroup::dicyclic(2), &FiniteGroup::abelian2(3, 3))); // 72

    // Frobenius & Metacyclic semidirect products Z_m \rtimes_r Z_t
    for &(m, t, r) in &[
        (7, 3, 2),   // 21
        (7, 6, 3),   // 42
        (9, 3, 4),   // 27
        (9, 6, 2),   // 54
        (11, 5, 3),  // 55
        (11, 10, 2), // 110
        (13, 3, 3),  // 39
        (13, 4, 5),  // 52
        (13, 6, 4),  // 78
        (15, 4, 2),  // 60
        (16, 4, 5),  // 64
        (17, 4, 4),  // 68
        (17, 8, 2),  // 136
        (19, 3, 7),  // 57
        (19, 6, 8),  // 114
        (21, 3, 4),  // 63
        (21, 6, 5),  // 126
        (25, 4, 7),  // 100
        (25, 5, 6),  // 125
        (27, 3, 10), // 81
        (31, 3, 5),  // 93
        (31, 5, 2),  // 155
        (5, 4, 2),   // 20
        (5, 4, 2),   // dup avoided below
        (15, 4, 7),  // 60
        (20, 4, 3),  // 80
        (24, 3, 1),  // skip abelian
        (28, 3, 9),  // 84
        (36, 3, 13), // 108
        (39, 3, 16), // 117
        (45, 4, 2),  // skip: check 2^4=16!=1
    ] {
        let mut p = 1usize;
        for _ in 0..t { p = (p * r) % m; }
        if p == 1 && r != 1 && m * t <= 160 {
            let g = FiniteGroup::semidirect_cyclic(m, t, r);
            if !g.is_abelian {
                non_abelian.push(g);
            }
        }
    }

    // Deduplicate by name
    let mut seen = std::collections::HashSet::new();
    abelian.retain(|g| seen.insert(g.name.clone()));
    non_abelian.retain(|g| seen.insert(g.name.clone()));

    (abelian, non_abelian)
}

#[derive(Clone)]
struct Job {
    family: String,
    group_idx: usize,
    is_abelian: bool,
    target_w: u32,
    samples: usize,
    seed: u64,
}

fn run_sweep(target_w: u32, samples_scale: usize, out_dir: &str) {
    fs::create_dir_all(out_dir).expect("create out_dir");
    let (abelian, non_abelian) = build_group_catalog();
    println!(
        "Loaded {} Abelian groups + {} Non-Abelian groups. Starting Weight-{} sweep (scale={})...",
        abelian.len(), non_abelian.len(), target_w, samples_scale
    );

    let abelian = Arc::new(abelian);
    let non_abelian = Arc::new(non_abelian);

    let mut jobs: Vec<Job> = Vec::new();
    let mut seed_ctr = 1000u64 + (target_w as u64) * 1_000_000;

    // 1. 2B-MB (Our NEW Two-Block Mirror Bicycle, Non-CSS, n = 2|G|) over Abelian groups with 2|G| <= 200
    for (idx, g) in abelian.iter().enumerate() {
        if 2 * g.order >= 28 && 2 * g.order <= 200 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "2B-MB".into(),
                group_idx: idx,
                is_abelian: true,
                target_w,
                samples: 2500 * samples_scale,
                seed: seed_ctr,
            });
        }
    }

    // 2. SGA-1-LL (Lockstep Symplectic with Y-compression, n = |G|) over Abelian AND Non-Abelian groups |G| in [24..160]
    for (idx, g) in abelian.iter().enumerate() {
        if g.order >= 24 && g.order <= 160 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "SGA-1-LL".into(),
                group_idx: idx,
                is_abelian: true,
                target_w,
                samples: 2000 * samples_scale,
                seed: seed_ctr,
            });
        }
    }
    for (idx, g) in non_abelian.iter().enumerate() {
        if g.order >= 24 && g.order <= 160 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "SGA-1-LL".into(),
                group_idx: idx,
                is_abelian: false,
                target_w,
                samples: 1800 * samples_scale,
                seed: seed_ctr,
            });
            seed_ctr += 1;
            jobs.push(Job {
                family: "SGA-1-LR".into(),
                group_idx: idx,
                is_abelian: false,
                target_w,
                samples: 2500 * samples_scale,
                seed: seed_ctr,
            });
        }
    }

    // 3. SGA-2 (Two-Block Lockstep Symplectic with Y-compression, n = 2|G|) over Abelian groups 2|G| in [30..180]
    for (idx, g) in abelian.iter().enumerate() {
        if 2 * g.order >= 30 && 2 * g.order <= 180 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "SGA-2".into(),
                group_idx: idx,
                is_abelian: true,
                target_w,
                samples: 2000 * samples_scale,
                seed: seed_ctr,
            });
        }
    }

    // 4. Mirror & AT-Mirror (Single-Block Mirror, n = |G|) over Abelian & Non-Abelian groups |G| in [30..160]
    for (idx, g) in abelian.iter().enumerate() {
        if g.order >= 30 && g.order <= 160 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "Mirror".into(),
                group_idx: idx,
                is_abelian: true,
                target_w,
                samples: 3000 * samples_scale,
                seed: seed_ctr,
            });
            if !g.aut2.is_empty() {
                seed_ctr += 1;
                jobs.push(Job {
                    family: "AT-Mirror".into(),
                    group_idx: idx,
                    is_abelian: true,
                    target_w,
                    samples: 1800 * samples_scale,
                    seed: seed_ctr,
                });
            }
        }
    }
    for (idx, g) in non_abelian.iter().enumerate() {
        if g.order >= 24 && g.order <= 160 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "Mirror-NA".into(),
                group_idx: idx,
                is_abelian: false,
                target_w,
                samples: 1500 * samples_scale,
                seed: seed_ctr,
            });
        }
    }

    // 5. NA-2BGA (Non-Abelian & Abelian 2BGA CSS, n = 2|G|) over Non-Abelian & Abelian groups 2|G| in [24..240]
    for (idx, g) in non_abelian.iter().enumerate() {
        if 2 * g.order >= 24 && 2 * g.order <= 240 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "NA-2BGA".into(),
                group_idx: idx,
                is_abelian: false,
                target_w,
                samples: 3500 * samples_scale,
                seed: seed_ctr,
            });
        }
    }

    // 6. LP (Lifted Products over Abelian & Non-Abelian groups)
    //   6a. LP-2x3 (n = 13|G|, constant rate k >= |G|, w = 5 ONLY!)
    if target_w == 5 {
        for (idx, g) in abelian.iter().enumerate() {
            if 13 * g.order <= 240 {
                seed_ctr += 1;
                jobs.push(Job {
                    family: "LP-2x3".into(),
                    group_idx: idx,
                    is_abelian: true,
                    target_w: 5,
                    samples: 1200 * samples_scale,
                    seed: seed_ctr,
                });
            }
        }
        for (idx, g) in non_abelian.iter().enumerate() {
            if 13 * g.order <= 240 {
                seed_ctr += 1;
                jobs.push(Job {
                    family: "LP-2x3".into(),
                    group_idx: idx,
                    is_abelian: false,
                    target_w: 5,
                    samples: 1500 * samples_scale,
                    seed: seed_ctr,
                });
            }
        }
    }
    //   6b. LP-2x2 (n = 4|G|, w=5 or 6) & LP-3x3 (n = 6|G|, w=5 or 6)
    for (idx, g) in non_abelian.iter().enumerate() {
        if 4 * g.order >= 32 && 4 * g.order <= 240 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "LP-2x2".into(),
                group_idx: idx,
                is_abelian: false,
                target_w,
                samples: 1500 * samples_scale,
                seed: seed_ctr,
            });
        }
        if 6 * g.order >= 48 && 6 * g.order <= 240 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "LP-3x3".into(),
                group_idx: idx,
                is_abelian: false,
                target_w,
                samples: 1500 * samples_scale,
                seed: seed_ctr,
            });
        }
    }
    for (idx, g) in abelian.iter().enumerate() {
        if 4 * g.order >= 36 && 4 * g.order <= 200 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "LP-2x2".into(),
                group_idx: idx,
                is_abelian: true,
                target_w,
                samples: 1000 * samples_scale,
                seed: seed_ctr,
            });
        }
        if 6 * g.order >= 54 && 6 * g.order <= 216 {
            seed_ctr += 1;
            jobs.push(Job {
                family: "LP-3x3".into(),
                group_idx: idx,
                is_abelian: true,
                target_w,
                samples: 1000 * samples_scale,
                seed: seed_ctr,
            });
        }
    }

    let total_jobs = jobs.len();
    let num_threads = thread::available_parallelism().map(|n| n.get()).unwrap_or(16);
    println!("Dispatching {} jobs across {} threads...", total_jobs, num_threads);

    let queue = Arc::new(Mutex::new(jobs));
    // Track best code per (family, n, k) and overall top list
    let best_map: Arc<Mutex<HashMap<(String, usize, usize), DiscoveredCode>>> =
        Arc::new(Mutex::new(HashMap::new()));
    let done_count = Arc::new(Mutex::new(0usize));
    let start = Instant::now();

    let min_q = if target_w == 5 { 4.1 } else { 8.5 };
    let min_k = 4usize;

    let mut handles = Vec::new();
    for _tid in 0..num_threads {
        let queue = Arc::clone(&queue);
        let abelian = Arc::clone(&abelian);
        let non_abelian = Arc::clone(&non_abelian);
        let best_map = Arc::clone(&best_map);
        let done_count = Arc::clone(&done_count);

        handles.push(thread::spawn(move || {
            loop {
                let job = {
                    let mut q = queue.lock().unwrap();
                    q.pop()
                };
                let job = match job {
                    Some(j) => j,
                    None => break,
                };
                let g = if job.is_abelian {
                    &abelian[job.group_idx]
                } else {
                    &non_abelian[job.group_idx]
                };
                let mut rng = XorShift64::new(job.seed);
                let mut local_hits: Vec<DiscoveredCode> = Vec::new();

                match job.family.as_str() {
                    "2B-MB" => {
                        let splits: Vec<(usize, usize, usize, usize)> = if job.target_w == 5 {
                            vec![(2, 1, 1, 1), (2, 2, 1, 0), (3, 1, 1, 0)]
                        } else {
                            vec![(2, 2, 1, 1), (3, 1, 1, 1), (3, 2, 1, 0), (2, 2, 2, 0)]
                        };
                        for _ in 0..job.samples {
                            let (wa, wb, wc, wd) = splits[rng.gen_range(splits.len())];
                            let a = rand_distinct(&mut rng, g.order, wa, true);
                            let b = rand_distinct(&mut rng, g.order, wb, false);
                            let c = rand_distinct(&mut rng, g.order, wc, false);
                            let d = rand_distinct(&mut rng, g.order, wd, false);
                            let code = build_2b_mb(g, &a, &b, &c, &d);
                            let spec = format!("a={:?},b={:?},c={:?},d={:?}", a, b, c, d);
                            if let Some(hit) = evaluate_candidate(
                                code, "2B-MB", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "SGA-1-LL" => {
                        // Lockstep H_X=L(a), H_Z=L(b) with a*bar(b) == b*bar(a) AND Y-compression!
                        // Two modes: (1) symmetric a, b overlapping at 0; (2) random small support S of size target_w, test Pauli colorings!
                        for s_idx in 0..job.samples {
                            if (s_idx & 1) == 0 {
                                // Mode 1: symmetric a, symmetric b overlapping at 0!
                                // If target_w == 5: |a|=3, |b|=3, overlap>=1 -> w<=5! Or |a|=4, |b|=3, overlap>=2 -> w<=5!
                                // If target_w == 6: |a|=3,|b|=4 (ov>=1) or |a|=4,|b|=4 (ov>=2) or |a|=3,|b|=3 (ov=0)
                                let (wa, wb) = if job.target_w == 5 {
                                    if rng.gen_range(3) != 0 { (3, 3) } else { (4, 3) }
                                } else {
                                    match rng.gen_range(3) {
                                        0 => (4, 3),
                                        1 => (4, 4),
                                        _ => (3, 3),
                                    }
                                };
                                let a = match rand_symmetric(&mut rng, g, wa, true) {
                                    Some(v) => v,
                                    None => continue,
                                };
                                let b = match rand_symmetric(&mut rng, g, wb, true) {
                                    Some(v) => v,
                                    None => continue,
                                };
                                if a == b { continue; }
                                // Check union size <= target_w
                                let mut union = a.clone();
                                for &x in &b { if !union.contains(&x) { union.push(x); } }
                                if union.len() > job.target_w as usize { continue; }
                                // For non-abelian, must check a*bar(b) == b*bar(a), i.e., a*b == b*a
                                if !g.is_abelian {
                                    let ab = g.alg_mul(&a, &b);
                                    let ba = g.alg_mul(&b, &a);
                                    if ab != ba { continue; }
                                }
                                let code = build_sga1_ll(g, &a, &b);
                                let spec = format!("a={:?},b={:?}", a, b);
                                if let Some(hit) = evaluate_candidate(
                                    code, "SGA-1-LL", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                                ) {
                                    local_hits.push(hit);
                                }
                            } else {
                                // Mode 2: Pick support S of size target_w containing 0, check non-symmetric (a,b) with a*bar(b)=b*bar(a)!
                                let sup = rand_distinct(&mut rng, g.order, job.target_w as usize, true);
                                // Try 12 random Pauli colorings of sup (0 -> X or Y, rest -> X, Z, Y)
                                for _ in 0..12 {
                                    let mut a = Vec::new();
                                    let mut b = Vec::new();
                                    for (i, &el) in sup.iter().enumerate() {
                                        let p = if i == 0 {
                                            if rng.gen_range(2) == 0 { 1 } else { 3 }
                                        } else {
                                            1 + rng.gen_range(3)
                                        };
                                        if (p & 1) != 0 { a.push(el); }
                                        if (p & 2) != 0 { b.push(el); }
                                    }
                                    if a.is_empty() || b.is_empty() || a == b { continue; }
                                    let ab_bar = g.alg_mul(&a, &g.alg_bar(&b));
                                    let ba_bar = g.alg_mul(&b, &g.alg_bar(&a));
                                    if ab_bar != ba_bar { continue; }
                                    let code = build_sga1_ll(g, &a, &b);
                                    let spec = format!("a={:?},b={:?}", a, b);
                                    if let Some(hit) = evaluate_candidate(
                                        code, "SGA-1-LL", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                                    ) {
                                        local_hits.push(hit);
                                    }
                                    break;
                                }
                            }
                        }
                    }
                    "SGA-1-LR" => {
                        // Non-Abelian H_X = L(a), H_Z = R(b) with a = bar(a), b = bar(b), 0 in a & b -> guaranteed Y at x=g!
                        for _ in 0..job.samples {
                            let (wa, wb) = if job.target_w == 5 {
                                (3, 3)
                            } else {
                                if rng.gen_range(2) == 0 { (4, 3) } else { (3, 4) }
                            };
                            let a = match rand_symmetric(&mut rng, g, wa, true) {
                                Some(v) => v,
                                None => continue,
                            };
                            let b = match rand_symmetric(&mut rng, g, wb, true) {
                                Some(v) => v,
                                None => continue,
                            };
                            let code = build_sga1_lr(g, &a, &b);
                            let spec = format!("a={:?},b={:?}", a, b);
                            if let Some(hit) = evaluate_candidate(
                                code, "SGA-1-LR", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "SGA-2" => {
                        // Two-Block Lockstep Symplectic: H_X=[[a,b],[c,d]], H_Z=[[bar(d),bar(c)],[bar(b),bar(a)]]
                        // Commutes iff a*d + b*c is symmetric!
                        // Construct pairs with a = u1*s1, d = bar(u1)*s2 (so a*d is automatically symmetric!)
                        // and b = u2*s3, c = bar(u2)*s4 (so b*c is automatically symmetric!)
                        for _ in 0..job.samples {
                            // Choose weights so |a U bar(d)| + |b U bar(c)| <= target_w
                            let (wa, wd, wb, wc) = if job.target_w == 5 {
                                match rng.gen_range(3) {
                                    0 => (2, 2, 2, 1),
                                    1 => (3, 2, 2, 1),
                                    _ => (2, 2, 1, 1),
                                }
                            } else {
                                match rng.gen_range(3) {
                                    0 => (3, 2, 2, 2),
                                    1 => (3, 3, 2, 1),
                                    _ => (2, 2, 2, 2),
                                }
                            };
                            let s1 = match rand_symmetric(&mut rng, g, wa, wa % 2 == 1) { Some(v) => v, None => continue };
                            let s2 = match rand_symmetric(&mut rng, g, wd, wd % 2 == 1) { Some(v) => v, None => continue };
                            let s3 = match rand_symmetric(&mut rng, g, wb, wb % 2 == 1) { Some(v) => v, None => continue };
                            let s4 = match rand_symmetric(&mut rng, g, wc, wc % 2 == 1) { Some(v) => v, None => continue };
                            let u1 = rng.gen_range(g.order);
                            let u2 = rng.gen_range(g.order);
                            let a = g.alg_mul(&[u1], &s1);
                            let d = g.alg_mul(&[g.inv[u1]], &s2);
                            let b = g.alg_mul(&[u2], &s3);
                            let c = g.alg_mul(&[g.inv[u2]], &s4);
                            // Check union weight
                            let dbar = g.alg_bar(&d);
                            let cbar = g.alg_bar(&c);
                            let mut u_ad = a.clone();
                            for &x in &dbar { if !u_ad.contains(&x) { u_ad.push(x); } }
                            let mut u_bc = b.clone();
                            for &x in &cbar { if !u_bc.contains(&x) { u_bc.push(x); } }
                            if u_ad.len() + u_bc.len() > job.target_w as usize { continue; }
                            // Avoid trivial degenerate pure-Y (a == dbar && b == cbar)
                            if a == dbar && b == cbar { continue; }
                            let code = build_sga2(g, &a, &b, &c, &d);
                            let spec = format!("a={:?},b={:?},c={:?},d={:?}", a, b, c, d);
                            if let Some(hit) = evaluate_candidate(
                                code, "SGA-2", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "Mirror" => {
                        for _ in 0..job.samples {
                            let (wa, wb) = if job.target_w == 5 {
                                (3, 2)
                            } else {
                                if rng.gen_range(3) != 0 { (3, 3) } else { (4, 2) }
                            };
                            let a = rand_distinct(&mut rng, g.order, wa, true);
                            let b = rand_distinct(&mut rng, g.order, wb, false);
                            let code = build_mirror(g, &a, &b, true);
                            let spec = format!("A={:?},B={:?}", a, b);
                            if let Some(hit) = evaluate_candidate(
                                code, "Mirror", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "AT-Mirror" => {
                        // Automorphism-Twisted Mirror: S(g) = Z(Ag) X(B * aut(g)^{-1})
                        // Build aut-invariant subsets A and B (so commutation holds automatically!)
                        for _ in 0..job.samples {
                            let aut_idx = rng.gen_range(g.aut2.len());
                            let aut = &g.aut2[aut_idx];
                            // Partition G into fixed points and 2-orbits under aut
                            let mut fixed = Vec::new();
                            let mut orbits = Vec::new();
                            for x in 0..g.order {
                                if aut[x] == x { fixed.push(x); }
                                else if x < aut[x] { orbits.push((x, aut[x])); }
                            }
                            let sample_inv = |rng: &mut XorShift64, wt: usize| -> Option<Vec<usize>> {
                                let mut fx = fixed.clone();
                                let mut orb = orbits.clone();
                                let mut out = Vec::new();
                                let mut rem = wt;
                                while rem > 0 {
                                    if rem == 1 {
                                        if fx.is_empty() { return None; }
                                        let i = rng.gen_range(fx.len());
                                        out.push(fx.swap_remove(i));
                                        rem -= 1;
                                    } else {
                                        let can_orb = !orb.is_empty();
                                        let can_2fx = fx.len() >= 2;
                                        if !can_orb && !can_2fx { return None; }
                                        let use_orb = if can_orb && can_2fx { rng.gen_range(3) != 0 } else { can_orb };
                                        if use_orb {
                                            let i = rng.gen_range(orb.len());
                                            let (u, v) = orb.swap_remove(i);
                                            out.push(u); out.push(v);
                                            rem -= 2;
                                        } else {
                                            let i1 = rng.gen_range(fx.len());
                                            out.push(fx.swap_remove(i1));
                                            let i2 = rng.gen_range(fx.len());
                                            out.push(fx.swap_remove(i2));
                                            rem -= 2;
                                        }
                                    }
                                }
                                out.sort_unstable();
                                Some(out)
                            };
                            let (wa, wb) = if job.target_w == 5 { (3, 2) } else { (3, 3) };
                            let a = match sample_inv(&mut rng, wa) { Some(v) => v, None => continue };
                            let b = match sample_inv(&mut rng, wb) { Some(v) => v, None => continue };
                            let code = build_at_mirror(g, &a, &b, aut);
                            let spec = format!("aut={},A={:?},B={:?}", aut_idx, a, b);
                            if let Some(hit) = evaluate_candidate(
                                code, "AT-Mirror", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "Mirror-NA" => {
                        // Non-Abelian Asymmetric Mirror: S(g) = Z(Ag) X(g^{-1}B), commutes iff |Agh \cap B| == |Ahg \cap B| mod 2
                        // Or Symmetric Mirror: S(g) = Z(Ag) X(Bg^{-1})
                        // Quick check: A or B union of conjugacy classes or small subsets
                        for s_idx in 0..job.samples {
                            let (wa, wb) = if job.target_w == 5 { (3, 2) } else { (3, 3) };
                            let a = rand_distinct(&mut rng, g.order, wa, true);
                            let b = rand_distinct(&mut rng, g.order, wb, false);
                            let sym = (s_idx & 1) == 0;
                            let code = build_mirror(g, &a, &b, sym);
                            // Quick commutativity check before anything else
                            if !code.verify_commuting() { continue; }
                            let spec = format!("sym={},A={:?},B={:?}", sym, a, b);
                            if let Some(hit) = evaluate_candidate(
                                code, "Mirror-NA", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "NA-2BGA" => {
                        for _ in 0..job.samples {
                            let (wa, wb) = if job.target_w == 5 {
                                (3, 2)
                            } else {
                                if rng.gen_range(4) != 0 { (3, 3) } else { (4, 2) }
                            };
                            let a = rand_distinct(&mut rng, g.order, wa, true);
                            let b = rand_distinct(&mut rng, g.order, wb, true);
                            let code = build_2bga_css(g, &a, &b);
                            let spec = format!("a={:?},b={:?}", a, b);
                            if let Some(hit) = evaluate_candidate(
                                code, "NA-2BGA", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "LP-2x3" => {
                        // Constant-rate Weight-5 Lifted Product: A is 2x3 (monomials), B is 3x2 (monomials), n = 13|G|
                        for _ in 0..job.samples {
                            // Gauge-fix first row/col of A and B to 0
                            let a = vec![
                                vec![0], vec![0], vec![0],
                                vec![0], vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)],
                            ];
                            let b = vec![
                                vec![0], vec![0],
                                vec![0], vec![rng.gen_range(g.order)],
                                vec![0], vec![rng.gen_range(g.order)],
                            ];
                            let code = build_lifted_product(g, 2, 3, &a, 3, 2, &b);
                            let spec = format!("A=[{},{};{},{}],B=[{},{}]",
                                a[4][0], a[5][0], b[3][0], b[5][0], 0, 0);
                            if let Some(hit) = evaluate_candidate(
                                code, "LP-2x3", &g.name, spec, 5, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "LP-2x2" => {
                        // A is 2x2 with row/col weight 3 (diag wt 2, off-diag wt 1), B is 1x1 wt 2 (w=5) or 3 (w=6)
                        let wb = if job.target_w == 5 { 2 } else { 3 };
                        for _ in 0..job.samples {
                            let a00 = rand_distinct(&mut rng, g.order, 2, true);
                            let a01 = vec![rng.gen_range(g.order)];
                            let a10 = vec![rng.gen_range(g.order)];
                            let a11 = rand_distinct(&mut rng, g.order, 2, false);
                            let b00 = rand_distinct(&mut rng, g.order, wb, true);
                            let code = build_lifted_product(
                                g, 2, 2, &[a00.clone(), a01.clone(), a10.clone(), a11.clone()],
                                1, 1, &[b00.clone()]
                            );
                            let spec = format!("A=[{:?},{:?};{:?},{:?}],B={:?}", a00, a01, a10, a11, b00);
                            if let Some(hit) = evaluate_candidate(
                                code, "LP-2x2", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    "LP-3x3" => {
                        // A is 3x3 monomials (row/col wt 3), B is 1x1 wt 2 (w=5) or 3 (w=6)
                        let wb = if job.target_w == 5 { 2 } else { 3 };
                        for _ in 0..job.samples {
                            let a = vec![
                                vec![0], vec![0], vec![0],
                                vec![0], vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)],
                                vec![0], vec![rng.gen_range(g.order)], vec![rng.gen_range(g.order)],
                            ];
                            let b00 = rand_distinct(&mut rng, g.order, wb, true);
                            let code = build_lifted_product(g, 3, 3, &a, 1, 1, &[b00.clone()]);
                            let spec = format!("A=[{},{},{},{}],B={:?}",
                                a[4][0], a[5][0], a[7][0], a[8][0], b00);
                            if let Some(hit) = evaluate_candidate(
                                code, "LP-3x3", &g.name, spec, job.target_w, min_k, min_q, &mut rng
                            ) {
                                local_hits.push(hit);
                            }
                        }
                    }
                    _ => {}
                }

                if !local_hits.is_empty() {
                    let mut bm = best_map.lock().unwrap();
                    for hit in local_hits {
                        let key = (hit.family.clone(), hit.n, hit.k);
                        let replace = match bm.get(&key) {
                            None => true,
                            Some(prev) => hit.d_ub > prev.d_ub || (hit.d_ub == prev.d_ub && hit.max_w < prev.max_w),
                        };
                        if replace {
                            bm.insert(key, hit);
                        }
                    }
                }
                let mut dc = done_count.lock().unwrap();
                *dc += 1;
                if *dc % 100 == 0 || *dc == total_jobs {
                    let bm = best_map.lock().unwrap();
                    let top_q = bm.values().map(|v| v.q_metric).fold(0.0f64, f64::max);
                    println!(
                        "  [{:4}/{}] elapsed {:.1}s | distinct (fam,n,k) hits: {} | best Q=kd^2/n: {:.2}",
                        *dc, total_jobs, start.elapsed().as_secs_f64(), bm.len(), top_q
                    );
                }
            }
        }));
    }

    for h in handles {
        h.join().unwrap();
    }

    // Re-verify top candidates with VERY DEEP ISD (2000 trials) to eliminate any optimistic UB!
    let bm = best_map.lock().unwrap();
    let mut all_hits: Vec<DiscoveredCode> = bm.values().cloned().collect();
    drop(bm);

    all_hits.sort_by(|a, b| b.q_metric.partial_cmp(&a.q_metric).unwrap());
    // Take top 80 by Q + top 40 by d_ub (dedup)
    let mut finalists: Vec<DiscoveredCode> = Vec::new();
    let mut seen_keys = std::collections::HashSet::new();
    for h in all_hits.iter().take(80) {
        let key = (h.family.clone(), h.n, h.k, h.spec.clone());
        if seen_keys.insert(key) { finalists.push(h.clone()); }
    }
    all_hits.sort_by(|a, b| b.d_ub.cmp(&a.d_ub).then(b.q_metric.partial_cmp(&a.q_metric).unwrap()));
    for h in all_hits.iter().take(40) {
        let key = (h.family.clone(), h.n, h.k, h.spec.clone());
        if seen_keys.insert(key) { finalists.push(h.clone()); }
    }

    println!("\nRunning deep 2000-trial ISD stress-test on {} finalists...", finalists.len());
    let fin_arc = Arc::new(Mutex::new(finalists));
    let verified = Arc::new(Mutex::new(Vec::<DiscoveredCode>::new()));
    let mut vhandles = Vec::new();
    for tid in 0..num_threads.min(16) {
        let fin_arc = Arc::clone(&fin_arc);
        let verified = Arc::clone(&verified);
        vhandles.push(thread::spawn(move || {
            let mut rng = XorShift64::new(999999 + tid as u64);
            loop {
                let mut item = {
                    let mut f = fin_arc.lock().unwrap();
                    match f.pop() {
                        Some(x) => x,
                        None => break,
                    }
                };
                let d_deep = if item.is_css {
                    let (_, dx, dz) = item.code.estimate_distance_css(2500, &mut rng);
                    dx.min(dz).min(item.d_ub)
                } else {
                    let (_, d, _) = item.code.estimate_distance_symplectic(1500, &mut rng);
                    d.min(item.d_ub)
                };
                item.d_ub = d_deep;
                item.q_metric = (item.k as f64) * (d_deep as f64) * (d_deep as f64) / (item.n as f64);
                verified.lock().unwrap().push(item);
            }
        }));
    }
    for h in vhandles { h.join().unwrap(); }

    let mut results = verified.lock().unwrap().clone();
    results.sort_by(|a, b| b.q_metric.partial_cmp(&a.q_metric).unwrap());

    println!("\n=======================================================================================");
    println!("TOP WEIGHT-{} DISCOVERIES (after 2000-trial ISD stress-test — ready for EXACT SAT/MILP!)", target_w);
    println!("=======================================================================================");
    println!("{:<10} {:<16} {:>4} {:>3} {:>4} {:>6} {:>3} {:>4} {:>5} {:>4}",
             "Family", "Group", "n", "k", "d_ub", "kd2/n", "w", "deg", "XYZq", "CSS");
    for (idx, r) in results.iter().take(40).enumerate() {
        println!(
            "{:<10} {:<16} {:>4} {:>3} {:>4} {:>6.2} {:>3} {:>4} {:>5} {:>4}  {}",
            r.family, r.group_name, r.n, r.k, r.d_ub, r.q_metric,
            r.max_w, r.max_deg, r.all3_qubits, if r.is_css { "CSS" } else { "NON" },
            r.spec
        );
        let fname = format!("{}/w{}_rank{:02}_{}_{}_n{}_k{}_d{}.json",
                            out_dir, target_w, idx + 1, r.family, r.group_name, r.n, r.k, r.d_ub);
        export_code_json(r, &fname);
    }
    println!("Exported top {} candidates to {}/", results.len().min(40), out_dir);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        run_selftest();
        return;
    }
    match args[1].as_str() {
        "--selftest" => run_selftest(),
        "--sweep-w5" => {
            let scale = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            run_sweep(5, scale, "results/w5_sweep1");
        }
        "--sweep-w6" => {
            let scale = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            run_sweep(6, scale, "results/w6_sweep1");
        }
        "--evolve-w5" => {
            let scale = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            let (ab, na) = build_group_catalog();
            v2_search::run_v2_evolution(ab, na, 5, scale, "results/w5_v2");
        }
        "--evolve-w6" => {
            let scale = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            let (ab, na) = build_group_catalog();
            v2_search::run_v2_evolution(ab, na, 6, scale, "results/w6_v2");
        }
        "--v3-w5" => {
            let scale = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            v3_hecke_div::run_v3_discovery(5, scale, "results/w5_v3");
        }
        "--v3-w6" => {
            let scale = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            v3_hecke_div::run_v3_discovery(6, scale, "results/w6_v3");
        }
        "--blitz" => {
            v3_hecke_div::run_surgical_blitz("results/blitz");
        }
        _ => {
            println!("Usage: qldpc_discover [--selftest | --sweep-w5 | --sweep-w6 | --evolve-w5 | --evolve-w6 | --v3-w5 | --v3-w6 | --blitz] [scale]");
        }
    }
}
